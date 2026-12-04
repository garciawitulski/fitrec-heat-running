"""Discover possible FitRec inputs without inspecting unrelated research data.

This initial audit performs filename discovery, source checksums, and bounded
schema previews. It does not calculate eligibility, participant statistics,
quality metrics, geographic summaries, or any statistical model. All writes,
including backups, are constrained to this project.
"""

from __future__ import annotations
from robust_io import robust_replace

import argparse
import ast
import bz2
from collections import Counter
import csv
from datetime import datetime, timezone
import gzip
import hashlib
import io
import json
import lzma
import os
from pathlib import Path, PureWindowsPath
import re
import shutil
import subprocess
import sys
import uuid
import zlib


DATA_EXTENSIONS = {".json", ".jsonl", ".txt", ".csv", ".gz", ".zip", ".bz2", ".xz", ".7z", ".tar", ".npy", ".npz"}
EXCLUDED_DIRECTORIES = {".git", ".venv", "venv", "node_modules", "__pycache__", ".Rproj.user", ".pytest_cache", ".backups"}
RELATED_DIRECTORY = re.compile(r"(?:^|[^a-z])(?:wearables?|gps|fitness)(?:$|[^a-z])", re.IGNORECASE)
FITREC_NAME = re.compile(r"fitrec|endomondo", re.IGNORECASE)
MAX_PREVIEW_BYTES = 2 * 1024 * 1024
MAX_PREVIEW_RECORDS = 3
UNKNOWN = "UNKNOWN_NOT_AUDITED"
CANONICAL_PROJECT_ROOT = Path(__file__).resolve().parents[2]

# Unknown/dynamic mapping keys could themselves identify a person. These names
# are only a disclosure allowlist, not an assertion that any field exists.
SAFE_FIELD_NAMES = {
    "id", "userid", "user_id", "workoutid", "workout_id", "sessionid", "session_id",
    "sport", "timestamp", "timestamps", "latitude", "longitude", "altitude",
    "heartrate", "heart_rate", "heart_rate_bpm", "speed", "distance", "cadence",
    "temperature", "humidity", "gender", "sex", "age", "duration", "timezone",
    "time_zone", "local_time", "localtime", "device", "sensor", "time", "lng", "lat",
    "tar_derived_speed", "derived_speed", "weather", "wind", "wind_speed", "pressure",
    "solar_radiation", "precipitation", "elapsed_time", "longitude_mean", "latitude_mean",
}


def utc_now() -> str:
    return datetime.now(timezone.utc).isoformat(timespec="seconds")


def is_within(path: Path, root: Path) -> bool:
    try:
        path.resolve().relative_to(root.resolve())
        return True
    except (ValueError, OSError):
        return False


def write_versioned_bytes(project_root: Path, relative_path: str, payload: bytes) -> str | None:
    """Write only within project_root; preserve an existing different version.

    Returns the project-relative backup path when an old version was preserved.
    No absolute or parent-traversal destinations are accepted, even if they
    would happen to resolve inside the project.
    """
    project_root = Path(project_root).resolve()
    if not is_within(project_root, CANONICAL_PROJECT_ROOT):
        raise ValueError("Output root must remain inside the canonical project")
    rel = Path(relative_path)
    if rel.is_absolute() or PureWindowsPath(relative_path).is_absolute() or ".." in rel.parts or ".." in PureWindowsPath(relative_path).parts:
        raise ValueError("Output path must be project-relative without parent traversal")
    target = project_root / rel
    if not is_within(target, project_root):
        raise ValueError("Output path escapes the project")
    target.parent.mkdir(parents=True, exist_ok=True)
    backup_relative = None
    if target.exists():
        if target.read_bytes() == payload:
            return None
        stamp = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S%fZ")
        backup_relative = (Path(".backups") / (stamp + "_" + uuid.uuid4().hex[:8]) / rel).as_posix()
        backup = project_root / backup_relative
        if not is_within(backup, project_root):
            raise ValueError("Backup path escapes the project")
        backup.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(target, backup)
    temporary = target.with_name("." + target.name + "." + uuid.uuid4().hex + ".tmp")
    try:
        with temporary.open("xb") as stream:
            stream.write(payload)
        robust_replace(temporary, target)
    finally:
        if temporary.exists():
            temporary.unlink()
    return backup_relative


def write_versioned_text(project_root: Path, relative_path: str, text: str) -> str | None:
    return write_versioned_bytes(project_root, relative_path, text.encode("utf-8"))


def parse_sources(config: Path, workspace: Path, errors: Counter) -> list[Path]:
    """Read only the optional list of relative sources from paths.yaml.

    The accepted YAML subset is a simple block list or a JSON/Python string
    list. No YAML tags, interpolation, aliases, or object constructors execute.
    """
    if not config.is_file():
        return []
    sources: list[str] = []
    in_sources = False
    try:
        config_text = config.read_text(encoding="utf-8-sig")
        try:
            config_object = json.loads(config_text)
        except json.JSONDecodeError:
            config_object = None
        if config_object is not None:
            if not isinstance(config_object, dict):
                raise ValueError("Paths configuration must be a mapping")
            sources = config_object.get("fitrec_sources", [])
            if not isinstance(sources, list) or any(not isinstance(item, str) for item in sources):
                raise ValueError("Sources must be a list of strings")
        for line in ([] if config_object is not None else config_text.splitlines()):
            stripped = line.strip()
            if not stripped or stripped.startswith("#"):
                continue
            if line.startswith("fitrec_sources:"):
                value = line.partition(":")[2].strip()
                in_sources = True
                if value and not value.startswith("#"):
                    values = ast.literal_eval(value)
                    if not isinstance(values, list) or any(not isinstance(item, str) for item in values):
                        raise ValueError("Sources must be strings")
                    sources.extend(values)
                    in_sources = False
            elif in_sources and stripped.startswith("- "):
                value = stripped[2:].strip()
                if value.startswith(("'", '"')):
                    value = ast.literal_eval(value)
                else:
                    value = value.split(" #", 1)[0].rstrip()
                if not isinstance(value, str):
                    raise ValueError("Source must be a string")
                sources.append(value)
            elif in_sources and not line[0].isspace():
                in_sources = False
    except (OSError, ValueError, SyntaxError):
        errors["configuration_read_or_format"] += 1
        return []
    resolved = []
    for source in sources:
        rel = Path(source.replace("\\", "/"))
        if rel.is_absolute() or PureWindowsPath(source).is_absolute() or not is_within(workspace / rel, workspace):
            errors["configured_source_outside_workspace"] += 1
            continue
        path = workspace / rel
        if not path.exists():
            errors["configured_source_missing"] += 1
            continue
        resolved.append(path.resolve())
    return resolved


def enumerate_files(workspace: Path, errors: Counter) -> tuple[list[Path], str]:
    """Enumerate names without opening file contents or following directory links."""
    executable = shutil.which("rg")
    if executable:
        command = [executable, "--files", "--hidden", "--no-ignore", "--null"]
        for name in sorted(EXCLUDED_DIRECTORIES):
            command.extend(["-g", "!**/" + name + "/**"])
        command.extend(["-g", "!**/renv/library/**"])
        try:
            completed = subprocess.run(command, cwd=workspace, stdout=subprocess.PIPE, stderr=subprocess.PIPE, check=False)
            if completed.returncode in (0, 1):
                if completed.stderr:
                    errors["filename_enumeration_stderr_lines"] += len(completed.stderr.splitlines())
                names = completed.stdout.decode("utf-8", errors="surrogateescape").split("\0")
                return [workspace / name for name in names if name], "ripgrep_filename_only"
            errors["ripgrep_nonzero_exit"] += 1
        except OSError:
            errors["ripgrep_execution"] += 1
    paths = []
    def onerror(_: OSError) -> None:
        errors["filename_enumeration_directory"] += 1
    for root, dirs, files in os.walk(workspace, followlinks=False, onerror=onerror):
        dirs[:] = [name for name in dirs if name not in EXCLUDED_DIRECTORIES and not Path(root, name).is_symlink()
                   and not (Path(root).name == "renv" and name == "library")]
        paths.extend(Path(root, name) for name in files)
    return paths, "os_walk_filename_only"


def checksum(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(8 * 1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def type_name(value: object) -> str:
    if value is None:
        return "null"
    return type(value).__name__


def decode_records(text: str) -> tuple[list[dict], str]:
    """Decode at most three records from a bounded prefix; never evaluate code."""
    stripped = text.lstrip("\ufeff \r\n\t")
    decoder = json.JSONDecoder()
    records = []
    if stripped.startswith("["):
        offset = 1
        while len(records) < MAX_PREVIEW_RECORDS:
            while offset < len(stripped) and stripped[offset] in " \t\r\n,":
                offset += 1
            if offset == len(stripped) or stripped[offset] == "]":
                break
            try:
                value, offset = decoder.raw_decode(stripped, offset)
            except (ValueError, RecursionError):
                break
            if not isinstance(value, dict):
                break
            records.append(value)
        return records, "json_array_prefix"
    for line in stripped.splitlines():
        if not line.strip():
            continue
        try:
            value = json.loads(line)
            parser = "json_lines_prefix"
        except (ValueError, RecursionError):
            try:
                value = ast.literal_eval(line)
                parser = "python_literal_lines_prefix"
            except (ValueError, SyntaxError, RecursionError, MemoryError):
                break
        if not isinstance(value, dict):
            break
        records.append(value)
        if len(records) == MAX_PREVIEW_RECORDS:
            break
    if records:
        return records, parser
    # A small conventional, multiline JSON object may be a single record.
    try:
        value = json.loads(stripped)
        if isinstance(value, dict):
            return [value], "json_object_bounded"
    except (ValueError, RecursionError, MemoryError):
        pass
    return [], "unparsed_bounded_prefix"


def preview_schema(path: Path, errors: Counter) -> dict:
    result = {"status": "not_previewed", "records_sampled": 0, "preview_byte_limit": MAX_PREVIEW_BYTES,
              "preview_record_limit": MAX_PREVIEW_RECORDS, "fields": [], "unrecognized_key_occurrences_redacted": 0,
              "limitation": "Sampled keys and types only; no values, completeness estimates, full schema, or row counts."}
    suffix = path.suffix.lower()
    if suffix not in {".json", ".jsonl", ".txt", ".gz", ".bz2", ".xz"}:
        result["status"] = "not_previewed_archive_or_unsupported_format"
        return result
    opener = {".gz": gzip.open, ".bz2": bz2.open, ".xz": lzma.open}.get(suffix, open)
    try:
        with opener(path, "rb") as stream:
            prefix = stream.read(MAX_PREVIEW_BYTES)
        records, parser = decode_records(prefix.decode("utf-8-sig", errors="strict"))
    except (OSError, EOFError, UnicodeError, lzma.LZMAError, zlib.error, ValueError):
        errors["candidate_preview_read_or_decode"] += 1
        result["status"] = "preview_read_or_decode_error"
        return result
    fields: dict[str, set[str]] = {}
    redacted = 0
    for record in records:
        for key, value in record.items():
            if isinstance(key, str) and key.casefold() in SAFE_FIELD_NAMES:
                fields.setdefault(key, set()).add(type_name(value))
            else:
                redacted += 1
    result.update(status="sampled" if records else "unparsed_bounded_prefix", records_sampled=len(records), parser=parser,
                  bytes_read=len(prefix), prefix_may_be_truncated=len(prefix) == MAX_PREVIEW_BYTES,
                  fields=[{"field": key, "sampled_types": sorted(types)} for key, types in sorted(fields.items())],
                  unrecognized_key_occurrences_redacted=redacted)
    return result


def run_audit(project: Path) -> dict:
    project = project.resolve()
    if project != CANONICAL_PROJECT_ROOT:
        raise ValueError("Audit output root must be the canonical project inferred from this script")
    if project.name != "fitrec_heat_adaptation" or project.parent.name.casefold() != "papers":
        raise ValueError("The project must be located at papers/fitrec_heat_adaptation")
    workspace = project.parents[1]
    errors: Counter = Counter()
    configured = parse_sources(project / "config" / "paths.yaml", workspace, errors)
    paths, method = enumerate_files(workspace, errors)
    # Configured files are included even if dependency-directory exclusions hide
    # them from the generic enumeration. Configured directories still respect
    # filename-enumeration exclusions and do not follow links.
    paths.extend(path for path in configured if path.is_file())
    generic_counts: Counter = Counter()
    candidates = []
    previews = []
    seen = set()
    project_excluded = 0
    project_parts = project.relative_to(workspace).parts
    raw_parts = (*project_parts, "data", "raw")
    for path in sorted(paths, key=lambda item: str(item).casefold()):
        key = str(path).casefold() if os.name == "nt" else str(path)
        if key in seen:
            continue
        seen.add(key)
        extension = path.suffix.lower()
        relative = path.relative_to(workspace)
        # Unrelated paths are classified lexically only. Do not trigger access
        # to their content or filesystem metadata merely to count extensions.
        is_configured = any(path == source or source in path.parents for source in configured)
        if extension not in DATA_EXTENSIONS and not is_configured:
            continue
        in_raw = relative.parts[:len(raw_parts)] == raw_parts
        in_project = relative.parts[:len(project_parts)] == project_parts
        if in_project and not (in_raw or is_configured):
            project_excluded += 1
            continue
        if extension in DATA_EXTENSIONS:
            generic_counts[extension] += 1
        # Match only paths relative to the workspace, avoiding accidental
        # matches from a machine-specific home or workspace parent directory.
        if in_raw:
            reason = "project_raw_source_candidate"
        elif is_configured:
            reason = "configured_source_candidate"
        elif FITREC_NAME.search(relative.as_posix()):
            reason = "fitrec_or_endomondo_named_candidate"
        elif any(RELATED_DIRECTORY.search(part) for part in relative.parts[:-1]):
            reason = "wearable_gps_or_fitness_directory_candidate"
        else:
            continue
        if not is_within(path, workspace) or path.is_symlink():
            errors["candidate_symlink_or_external_target_skipped"] += 1
            continue
        record = {"path_workspace_relative": relative.as_posix(), "file_extension": extension,
                  "bytes": UNKNOWN, "sha256": UNKNOWN, "source_candidate_status": reason,
                  "fitrec_verification_status": "UNVERIFIED_CANDIDATE", "observation_unit": UNKNOWN,
                  "rows": UNKNOWN, "columns": UNKNOWN, "missing_percent": UNKNOWN,
                  "minimum": UNKNOWN, "maximum": UNKNOWN, "percentiles": UNKNOWN,
                  "schema_preview_status": "not_previewed", "warnings": "Source identity and full schema require verification."}
        try:
            record["bytes"] = path.stat().st_size
            record["sha256"] = checksum(path)
        except OSError:
            errors["candidate_metadata_or_checksum_read"] += 1
            record["warnings"] = "Source could not be fully read; identity and schema remain unverified."
        preview = preview_schema(path, errors)
        preview["path_workspace_relative"] = relative.as_posix()
        record["schema_preview_status"] = preview["status"]
        candidates.append(record)
        previews.append(preview)

    generated = ["data/metadata/preliminary_file_dictionary.csv", "data/metadata/preliminary_file_dictionary.json",
                 "data/metadata/schema_previews.json", "data/metadata/discovery_summary.json"]
    summary = {
        "audit_stage": "Feasibility and data-quality audit", "audit_scope": "INITIAL_DISCOVERY_AND_BOUNDED_SCHEMA_PREVIEW_ONLY",
        "created_at_utc": utc_now(), "workspace_root": "../..", "project_root_workspace_relative": "papers/fitrec_heat_adaptation",
        "enumeration_method": method, "filename_entries_enumerated": len(seen),
        "extension_coverage": sorted(DATA_EXTENSIONS), "generic_extension_counts": {ext: generic_counts[ext] for ext in sorted(DATA_EXTENSIONS)},
        "generic_extension_files_count": sum(generic_counts.values()), "candidate_count": len(candidates),
        "verified_fitrec_sources_count": 0, "configured_sources_count": len(configured),
        "configured_candidates_outside_extension_coverage": sum(row["file_extension"] not in DATA_EXTENSIONS for row in candidates),
        "candidate_reason_counts": dict(Counter(row["source_candidate_status"] for row in candidates)),
        "schema_sampled_candidate_count": sum(row["schema_preview_status"] == "sampled" for row in candidates),
        "read_errors_count": sum(errors.values()), "read_error_counts_redacted": dict(errors),
        "exclusions": {"directory_names": sorted(EXCLUDED_DIRECTORIES), "directory_patterns": ["**/renv/library/**"],
                       "project_generated_files": "Excluded except data/raw and explicit configured sources",
                       "project_extension_files_excluded_count": project_excluded, "follow_directory_symlinks": False},
        "privacy": "No record values, identifiers, coordinates, ranges, or trajectories are emitted. Unknown mapping keys are redacted.",
        "limitations": ["Filename search is not proof that an unnamed dataset is absent.",
                        "Generic-extension files outside relevant names/directories are counted but not opened.",
                        "Archives are not extracted. ZIP, TAR, and 7Z content is not inspected.",
                        "NumPy NPY/NPZ files are discovered and checksummed but never deserialized; object arrays and pickle are not loaded.",
                        "Explicit configured sources are recorded regardless of extension, with unsupported schema previews left uninspected.",
                        "Schema previews cover at most three records and two MiB; they are not a full data dictionary.",
                        "No source is declared verified FitRec without a separate identity/schema audit.",
                        "No eligibility, weather coverage, quality, or feasibility criterion is evaluated in this discovery module."],
        "generated_files": generated,
    }
    columns = ["path_workspace_relative", "file_extension", "bytes", "sha256", "source_candidate_status",
               "fitrec_verification_status", "observation_unit", "rows", "columns", "missing_percent", "minimum",
               "maximum", "percentiles", "schema_preview_status", "warnings"]
    output = io.StringIO(newline="")
    writer = csv.DictWriter(output, fieldnames=columns)
    writer.writeheader()
    writer.writerows(candidates)
    write_versioned_text(project, generated[0], output.getvalue())
    write_versioned_text(project, generated[1], json.dumps(candidates, indent=2, ensure_ascii=True) + "\n")
    write_versioned_text(project, generated[2], json.dumps(previews, indent=2, ensure_ascii=True) + "\n")
    write_versioned_text(project, generated[3], json.dumps(summary, indent=2, ensure_ascii=True) + "\n")
    return summary


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--project-root", type=Path, default=CANONICAL_PROJECT_ROOT)
    args = parser.parse_args()
    try:
        summary = run_audit(args.project_root)
    except (OSError, ValueError):
        print("Initial discovery failed; no raw values or exception paths are disclosed.", file=sys.stderr)
        return 1
    print(json.dumps({key: summary[key] for key in ["audit_scope", "candidate_count", "verified_fitrec_sources_count",
                                                  "generic_extension_files_count", "read_errors_count", "generated_files"]}, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
