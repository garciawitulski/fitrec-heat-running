"""Constrain writes and preserve older generated artifacts inside the project."""
from __future__ import annotations

import hashlib
import json
import os
from pathlib import Path, PureWindowsPath
import shutil
import sys
from datetime import datetime, timezone

PROJECT = Path(__file__).resolve().parents[2]
WORKSPACE = PROJECT.parents[1]
sys.dont_write_bytecode = True


def output_path(relative: str) -> Path:
    """Reject absolute paths, traversal, and symlinks leaving the project."""
    raw = Path(relative)
    if raw.is_absolute() or PureWindowsPath(relative).is_absolute() or '..' in raw.parts or '..' in PureWindowsPath(relative).parts:
        raise ValueError('Output must be a project-relative path without traversal')
    resolved = (PROJECT / raw).resolve()
    if not resolved.is_relative_to(PROJECT):
        raise ValueError('Output escapes project boundary')
    return resolved


def write_text(relative: str, content: str) -> None:
    destination = output_path(relative)
    # Public destinations must pass the L030 privacy policy before any byte is written.
    from public_privacy import PUBLIC_SUFFIXES, assert_public
    if destination.suffix.lower() in PUBLIC_SUFFIXES:
        assert_public(destination.relative_to(PROJECT).as_posix(), content)
    destination.parent.mkdir(parents=True, exist_ok=True)
    encoded = content.encode('utf-8')
    if destination.exists():
        old = destination.read_bytes()
        if old == encoded:
            return
        digest = hashlib.sha256(old).hexdigest()[:16]
        backup = output_path('data/metadata/versions/' + relative + '.' + digest + '.bak')
        backup.parent.mkdir(parents=True, exist_ok=True)
        if not backup.exists():
            shutil.copyfile(destination, backup)
    destination.write_bytes(encoded)


def write_json(relative: str, content: dict) -> None:
    write_text(relative, json.dumps(content, indent=2, ensure_ascii=True) + '\n')


def validate_paths(config: dict) -> None:
    if (PROJECT / config['workspace_root']).resolve() != WORKSPACE:
        raise ValueError('Incorrect workspace root')
    if (WORKSPACE / config['project_root']).resolve() != PROJECT:
        raise ValueError('Incorrect project root')
    for value in config['outputs'].values():
        output_path(value)
    for source in config['fitrec_sources']:
        if Path(source).is_absolute() or PureWindowsPath(source).is_absolute():
            raise ValueError('Source paths must be workspace-relative')
        normalized_source = source.replace('\\', '/')
        if not (WORKSPACE / normalized_source).resolve().is_relative_to(WORKSPACE):
            raise ValueError('Source outside workspace')


def install_write_guard() -> None:
    """Python audit hook; native external tools require their own containment review."""
    write_events = {'os.remove', 'os.rmdir', 'os.mkdir', 'os.chmod', 'os.utime', 'os.truncate'}

    # The only exception is an explicitly configured, non-synchronised scratch directory (robust_io).
    scratch = os.environ.get('FITREC_SCRATCH_DIR')
    allowed = [PROJECT] + ([Path(scratch).resolve()] if scratch else [])

    def check(path):
        if isinstance(path, (str, bytes, os.PathLike)):
            candidate = Path(os.fsdecode(path)).resolve()
            if not any(candidate.is_relative_to(root) for root in allowed):
                raise PermissionError('Write outside the FitRec project is prohibited')

    def audit(event, args):
        if event == 'open':
            path, mode, flags = args
            if (mode and any(m in mode for m in 'wax+')) or (flags and flags & (os.O_WRONLY | os.O_RDWR | os.O_CREAT | os.O_TRUNC | os.O_APPEND)):
                check(path)
        elif event in write_events:
            check(args[0])
        elif event in {'os.rename', 'os.link', 'os.symlink'}:
            check(args[0]); check(args[1])
    sys.addaudithook(audit)


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open('rb') as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b''):
            digest.update(block)
    return digest.hexdigest()


def utc_now() -> str:
    return datetime.now(timezone.utc).isoformat()
