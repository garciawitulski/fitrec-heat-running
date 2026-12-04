"""Safe parsing and project-contained storage for the empirical feasibility audit."""
from __future__ import annotations
from robust_io import robust_replace
import ast
import functools
import gzip
import hashlib
import hmac
import json
import os
from pathlib import Path
import re
import shutil
import sys
import pyarrow as pa
import pyarrow.parquet as pq
from project_io import PROJECT, output_path, write_json, write_text, sha256

sys.dont_write_bytecode = True
TOKENS = re.compile(r"'(?:[^'\\]|\\.)*'|\"(?:[^\"\\]|\\.)*\"|\b(?:None|True|False)\b")


@functools.lru_cache(maxsize=4096)
def json_token(token):
    if token in ('None', 'True', 'False'):
        return {'None': 'null', 'True': 'true', 'False': 'false'}[token]
    if '\\' not in token and '"' not in token:
        return '"' + token[1:-1] + '"'
    return json.dumps(ast.literal_eval(token), ensure_ascii=True)


def parse_record(line):
    """Parse JSON or Python-literal dictionaries without executing expressions."""
    try:
        if '"' not in line and '\\' not in line and not any(word in line for word in ('None', 'True', 'False')):
            record = json.loads(line.replace("'", '"'))
        else:
            record = json.loads(line)
    except (ValueError, TypeError):
        try:
            record = json.loads(TOKENS.sub(lambda m: json_token(m.group()), line))
        except (ValueError, SyntaxError):
            record = ast.literal_eval(line)
    if not isinstance(record, dict):
        raise ValueError('Expected a dictionary record')
    return record


def pseudonym(value, kind):
    key = os.environ.get('FITREC_HASH_SECRET')
    if not key:
        raise RuntimeError('FITREC_HASH_SECRET must be supplied in the process environment')
    if value is None:
        return None
    return hmac.new(key.encode(), (kind + ':' + str(value)).encode(), hashlib.sha256).hexdigest()


def write_parquet(relative_project_path, rows_or_dataframe):
    """Parquet artifacts must remain in ignored data directories."""
    if not str(relative_project_path).replace('\\', '/').startswith(('data/interim/', 'data/processed/')):
        raise ValueError('Participant-level Parquet must remain in private data directories')
    target = output_path(relative_project_path)
    target.parent.mkdir(parents=True, exist_ok=True)
    if target.exists():
        digest = sha256(target)[:16]
        backup = output_path('data/metadata/versions/' + relative_project_path + '.' + digest + '.bak')
        backup.parent.mkdir(parents=True, exist_ok=True)
        if not backup.exists():
            shutil.copyfile(target, backup)
    table = rows_or_dataframe if isinstance(rows_or_dataframe, pa.Table) else (pa.Table.from_pandas(rows_or_dataframe, preserve_index=False) if hasattr(rows_or_dataframe, 'columns') else pa.Table.from_pylist(rows_or_dataframe))
    partial = target.with_suffix(target.suffix + '.partial')
    pq.write_table(table, partial, compression='zstd')
    robust_replace(partial, target)


def records(path, limit=None):
    with gzip.open(path, 'rt', encoding='utf-8') as stream:
        for index, line in enumerate(stream):
            if limit is not None and index >= limit:
                break
            yield index, parse_record(line)
