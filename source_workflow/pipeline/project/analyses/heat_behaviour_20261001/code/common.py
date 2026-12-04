"""Shared helpers for the behavioural-adaptation analysis (analyses/heat_behaviour_20261001).

Public writes pass through the project privacy checker; private writes go under private/.
"""
from __future__ import annotations

import hashlib
import json
import pickle
import sys
from pathlib import Path

import numpy as np
import pandas as pd

BASE = Path(__file__).resolve().parents[1]
PROJECT = BASE.parents[1]
UNIFIED = PROJECT / "analyses/unified_cohort_20261001/code"
for path in (PROJECT / "src/python", UNIFIED, BASE / "code"):
    if str(path) not in sys.path:
        sys.path.insert(0, str(path))
from public_privacy import assert_public, MIN_PUBLIC_RUNNERS, SUPPRESSED_RUNNERS  # noqa: E402
from project_io import utc_now  # noqa: E402

CONFIG = BASE / "spec/config.json"


def _json_default(value):
    if isinstance(value, (np.integer,)):
        return int(value)
    if isinstance(value, (np.floating,)):
        return float(value)
    if isinstance(value, (np.bool_,)):
        return bool(value)
    if isinstance(value, (np.ndarray, pd.Series)):
        return value.tolist()
    raise TypeError(f"Not serializable: {type(value)}")


def write_public(relative, obj):
    path = BASE / relative
    path.parent.mkdir(parents=True, exist_ok=True)
    text = obj if isinstance(obj, str) else json.dumps(obj, indent=1, default=_json_default)
    assert_public(path.relative_to(PROJECT).as_posix(), text)  # raises before writing
    path.write_text(text, encoding="utf-8", newline="\n")
    return path


def write_private(relative, obj):
    path = BASE / "private" / relative
    path.parent.mkdir(parents=True, exist_ok=True)
    if path.suffix == ".pkl":
        path.write_bytes(pickle.dumps(obj))
    elif isinstance(obj, pd.DataFrame):
        obj.to_parquet(path, index=False)
    elif isinstance(obj, (dict, list)):
        path.write_text(json.dumps(obj, indent=1, default=_json_default), encoding="utf-8")
    elif isinstance(obj, str):
        path.write_text(obj, encoding="utf-8")
    else:
        path.write_bytes(pickle.dumps(obj))
    return path


def read_config():
    return json.loads(CONFIG.read_text(encoding="utf-8"))


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def floor10(n):
    return int(n) // 10 * 10


def public_count(n):
    """Runner counts are published as floors (multiples of 10) or suppressed below the threshold."""
    n = int(n)
    if n == 0:
        return "0"
    if n < MIN_PUBLIC_RUNNERS:
        return SUPPRESSED_RUNNERS
    return f">={floor10(n)}"


def pairwise_guard(samples, totals):
    """No two published exact totals of the same call may differ by 1-9 runners.

    Samples are compared in the order given; the earlier sample (the main sample first) keeps its
    exact total and the later one is floored, so that the difference between them cannot be
    recovered while the main sample is still described exactly.
    """
    small = lambda k: 0 < k < MIN_PUBLIC_RUNNERS
    names = list(samples)
    for i, a in enumerate(names):
        if isinstance(totals[a]["runners"], str) and isinstance(totals[a]["sessions"], str):
            continue  # already floored: nothing exact to protect
        for b in names[i + 1:]:
            ra, rb = set(samples[a].user_hash), set(samples[b].user_hash)
            if not isinstance(totals[a]["runners"], str) and small(len(ra ^ rb)):
                totals[b]["runners"] = f">={floor10(len(rb))}"
            sa, sb = set(samples[a].session_hash), set(samples[b].session_hash)
            users = {**dict(zip(samples[a].session_hash, samples[a].user_hash)), **dict(zip(samples[b].session_hash, samples[b].user_hash))}
            if not isinstance(totals[a]["sessions"], str) and small(len({users[h] for h in sa ^ sb})):
                totals[b]["sessions"] = f">={floor10(len(sb))}"
    return totals


def published_references():
    """Populations already published exactly: the Stage 1C populations and the single-cohort main-model cohort."""
    import run_unified as ru
    import cohort
    references = ru.population_references(None)
    _, _, unified_main = cohort.build()
    references.append(("unified_main_cohort", set(unified_main.session_hash),
                       dict(zip(unified_main.session_hash, unified_main.user_hash)), set(unified_main.user_hash)))
    return references


def guard_totals(samples, references=None):
    """Exact session and runner totals only when no difference from an already published total pools 1-9 runners.

    References default to the populations already published; the samples of the same call are
    also compared pairwise, so that no two published exact totals differ by 1-9 runners.
    """
    import run_unified as ru
    references = published_references() if references is None else references
    return pairwise_guard(samples, ru.guard_totals(samples, references))
