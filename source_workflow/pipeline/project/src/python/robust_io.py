"""Temporary-tree and rename helpers that tolerate transient Windows/OneDrive locks.

Sync clients and virus scanners briefly lock newly written files, and cached NetCDF
handles keep files open; either makes a directory rename fail with "access denied".
Temporary trees therefore live in a non-synchronised scratch directory, cached
handles are released before a move, transient lock errors are retried with
backoff, and every move is verified by SHA-256 of the moved content.
"""
from __future__ import annotations

import gc
import hashlib
import os
from pathlib import Path
import time

TRANSIENT_WINERRORS = {5, 32, 33}  # access denied, sharing violation, lock violation
DEFAULT_ATTEMPTS = 8


def scratch_root():
    """Non-synchronised scratch directory: FITREC_SCRATCH_DIR, else the OS-local cache."""
    configured = os.environ.get("FITREC_SCRATCH_DIR")
    if configured:
        root = Path(configured)
    elif os.name == "nt":
        root = Path(os.environ.get("LOCALAPPDATA", str(Path.home() / "AppData" / "Local"))) / "fitrec_scratch"
    else:
        root = Path(os.environ.get("XDG_CACHE_HOME", str(Path.home() / ".cache"))) / "fitrec_scratch"
    root = root.resolve()
    if any(part.lower().startswith("onedrive") for part in root.parts):
        raise ValueError("FITREC_SCRATCH_DIR must not be inside a OneDrive-synchronised folder")
    root.mkdir(parents=True, exist_ok=True)
    return root


def require_explicit_scratch():
    """Massive downloads need FITREC_SCRATCH_DIR set explicitly to local, non-synchronised storage."""
    if not os.environ.get("FITREC_SCRATCH_DIR"):
        raise RuntimeError("Set FITREC_SCRATCH_DIR to local, non-synchronised temporary storage before downloading")
    return scratch_root()


def release_handles():
    """Close NetCDF files cached by xarray and collect unreferenced file objects."""
    try:
        from xarray.backends.file_manager import FILE_CACHE
    except ImportError:
        FILE_CACHE = None
    if FILE_CACHE is not None:
        for key in list(FILE_CACHE.keys()):
            handle = FILE_CACHE.pop(key, None)
            try:
                if handle is not None:
                    handle.close()
            except Exception:
                pass
    gc.collect()


def content_digest(path):
    """{relative file path: sha256} for a file or every file under a directory."""
    path = Path(path)
    files = [path] if path.is_file() else sorted(p for p in path.rglob("*") if p.is_file())
    digests = {}
    for item in files:
        digest = hashlib.sha256()
        with item.open("rb") as handle:
            for block in iter(lambda: handle.read(1024 * 1024), b""):
                digest.update(block)
        digests["." if item == path else item.relative_to(path).as_posix()] = digest.hexdigest()
    return digests


def _transient(error):
    return isinstance(error, PermissionError) or getattr(error, "winerror", None) in TRANSIENT_WINERRORS


def _move(operation, source, destination, attempts, first_delay):
    before = content_digest(source)
    delay = first_delay
    for attempt in range(1, attempts + 1):
        release_handles()
        try:
            operation(source, destination)
            break
        except OSError as error:
            if not _transient(error) or attempt == attempts:
                raise
            time.sleep(delay)
            delay = min(delay * 2, 4.0)
    if content_digest(destination) != before:
        raise RuntimeError("Moved content failed its SHA-256 verification")
    return attempt


def robust_rename(source, destination, attempts=DEFAULT_ATTEMPTS, first_delay=0.25):
    """Rename a file or directory to a new, non-existing destination with retries and checksum."""
    source, destination = Path(source), Path(destination)
    if destination.exists():
        raise FileExistsError("Rename destination already exists")
    return _move(lambda a, b: a.rename(b), source, destination, attempts, first_delay)


def robust_replace(source, destination, attempts=DEFAULT_ATTEMPTS, first_delay=0.25):
    """os.replace a file (destination may exist) with retries and checksum."""
    source, destination = Path(source), Path(destination)
    if not source.is_file():
        raise FileNotFoundError("Replace source must be a file")
    return _move(os.replace, source, destination, attempts, first_delay)
