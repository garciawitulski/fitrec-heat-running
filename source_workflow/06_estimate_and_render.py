#!/usr/bin/env python3
"""Fit the existing record-level models and render their results in an isolated workspace.

Estimation contract: outcomes, samples, weights, fixed effects, seasonal and weekday
controls, finite-value filters, clustering and sensitivity specifications are defined
by the unchanged record_level/R/00_setup.R and 01_models.R. The main exposure is the
daily maximum in 5-degree bins, with 15--20 C as reference. Units are runs,
runner-days and complete runner-weeks; the main specifications use runner and year
effects and runner-clustered uncertainty. Within-runner temperature variation and
the registered clock-change contrasts identify the reported quantities. This file
orchestrates those specifications and never chooses or changes a model.

The regression tables and model-derived figures/numbers use newly fitted records.
Table S1, Figure S1 (the map), Figure 1's descriptive series and descriptive text
tokens marked N in scripts/spec/text_numbers.csv remain published reference inputs.
They are copied, not newly estimated or reconstructed by this stage.
"""
from __future__ import annotations

import argparse
import contextlib
import csv
import hashlib
import importlib.util
import json
import os
import platform
import shutil
import subprocess
import sys
from datetime import datetime, timezone
from pathlib import Path


REPO = Path(__file__).resolve().parents[1]
PARTS = ("sessions", "daily", "windows", "lags", "weekly", "clock", "selection")
INPUT_NAMES = ("sessions", "runner_days", "runner_weeks", "recorded_runs", "clock_zones", "clock_changes")
MODEL_CODE = ("record_level/R/00_setup.R", "record_level/R/01_models.R")
REFERENCE_SCOPE = {
    "newly_fitted": "All registered record-level models; their regression tables, model-derived figures and text values.",
    "copied_reference_inputs": ["Table S1", "Figure S1 map", "Figure 1 descriptive series",
                                "Descriptive text tokens of type N in scripts/spec/text_numbers.csv"],
}


def utc_now():
    return datetime.now(timezone.utc).isoformat(timespec="seconds")


def sha256(path):
    digest = hashlib.sha256()
    with Path(path).open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def signature(value):
    return hashlib.sha256(json.dumps(value, sort_keys=True, separators=(",", ":")).encode()).hexdigest()


def write_json(path, value):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_name(path.name + ".tmp")
    temporary.write_text(json.dumps(value, indent=2, ensure_ascii=False) + "\n", encoding="utf-8", newline="\n")
    os.replace(temporary, path)


def validate_work_dir(repo, work):
    repo, work = Path(repo).resolve(), Path(work).expanduser().resolve()
    if work == repo or work in repo.parents:
        raise RuntimeError("The work directory cannot be the repository or one of its parents.")
    if work.is_relative_to(repo) and not work.is_relative_to(repo / "data/processed"):
        raise RuntimeError("Inside the repository, use a work directory under the ignored data/processed/ tree.")
    if work.exists() and not work.is_dir():
        raise RuntimeError(f"Work path is not a directory: {work}")
    return work


def find_rscript(explicit=None):
    if explicit:
        candidate = Path(explicit).expanduser()
        found = str(candidate.resolve()) if candidate.is_file() else shutil.which(explicit)
        if not found:
            raise RuntimeError(f"Rscript executable not found: {explicit}")
        return found
    found = shutil.which("Rscript")
    if found:
        return found
    if os.name == "nt":
        candidates = []
        for name in ("ProgramFiles", "ProgramW6432", "LOCALAPPDATA"):
            if os.environ.get(name):
                base = Path(os.environ[name])
                candidates += list((base / "R").glob("R-*/bin/Rscript.exe"))
                candidates += list((base / "Programs/R").glob("R-*/bin/Rscript.exe"))
        if candidates:
            def version(path):
                import re
                return tuple(int(x) for x in re.findall(r"\d+", path.parents[1].name))
            return str(sorted(set(candidates), key=version)[-1].resolve())
    raise RuntimeError("Rscript was not found. Install R and the documented packages, or supply --rscript.")


def run_logged(command, cwd, log_path, env=None):
    log_path = Path(log_path)
    log_path.parent.mkdir(parents=True, exist_ok=True)
    print(f"Running {Path(command[0]).name}: {log_path.name}", flush=True)
    with log_path.open("w", encoding="utf-8", newline="\n") as log:
        log.write(json.dumps({"started": utc_now(), "command": list(map(str, command))}) + "\n")
        log.flush()
        result = subprocess.run(list(map(str, command)), cwd=cwd, env=env,
                                stdout=log, stderr=subprocess.STDOUT, check=False)
        log.write(f"\nExit code: {result.returncode}\n")
    if result.returncode:
        raise RuntimeError(f"Command failed with exit code {result.returncode}; see {log_path}")


def checked_inputs(input_dir):
    paths = {name: Path(input_dir) / f"{name}.parquet" for name in INPUT_NAMES}
    missing = [str(path) for path in paths.values() if not path.is_file()]
    if missing:
        raise RuntimeError("Prepared inputs are missing: " + ", ".join(missing) +
                           ". Run preparation first, or supply --input-dir.")
    try:
        import pyarrow.parquet as pq
    except ImportError as exc:
        raise RuntimeError("Python package pyarrow is required to validate the prepared input files.") from exc
    return {name: {"file": str(path.resolve()), "sha256": sha256(path),
                   "rows": pq.ParquetFile(path).metadata.num_rows}
            for name, path in paths.items()}


def file_hashes(directory):
    directory = Path(directory)
    return {p.relative_to(directory).as_posix(): sha256(p)
            for p in sorted(directory.rglob("*")) if p.is_file()}


def receipt_matches(path, expected_signature, base_dir):
    try:
        value = json.loads(Path(path).read_text(encoding="utf-8"))
        return receipt_value_matches(value, expected_signature, base_dir)
    except (OSError, ValueError, TypeError):
        return False


def receipt_value_matches(value, expected_signature, base_dir):
    try:
        if value.get("status") != "completed" or value.get("signature") != expected_signature:
            return False
        outputs = value.get("outputs", {})
        if not outputs:
            return False
        for relative, digest in outputs.items():
            target = (Path(base_dir) / relative).resolve()
            if not target.is_relative_to(Path(base_dir).resolve()) or not target.is_file() or sha256(target) != digest:
                return False
        return True
    except (OSError, ValueError, TypeError):
        return False


def clean_environment(input_dir=None, output_dir=None, repo=None):
    env = os.environ.copy()
    # A restriction left by an interactive sensitivity run must not silently narrow this reproduction.
    env.pop("FITREC_SPECS", None)
    if input_dir is not None:
        env["FITREC_HEAT_INPUT_DIR"] = str(input_dir)
    if output_dir is not None:
        env["FITREC_HEAT_OUTPUT"] = str(output_dir)
    if repo is not None and (Path(repo) / ".R-library").is_dir():
        library = str(Path(repo) / ".R-library")
        env["R_LIBS"] = library + (os.pathsep + env["R_LIBS"] if env.get("R_LIBS") else "")
    return env


def r_runtime(rscript, packages, repo, log_path):
    names = ",".join(json.dumps(name) for name in packages)
    command = [rscript, "--vanilla", "-e",
               "cat(R.version.string, '\\n'); for(p in c(" + names +
               ")) cat(p, as.character(packageVersion(p)), '\\n')"]
    result = subprocess.run(command, cwd=repo, env=clean_environment(repo=repo),
                            capture_output=True, text=True, encoding="utf-8", errors="replace", check=False)
    log_path.parent.mkdir(parents=True, exist_ok=True)
    log_path.write_text(result.stdout + result.stderr, encoding="utf-8")
    if result.returncode:
        raise RuntimeError(f"R or a required package is unavailable; see {log_path}. No packages were installed.")
    return {"executable": str(Path(rscript).resolve()), "versions": result.stdout.strip()}


def estimation_identity(repo, inputs, runtime):
    code = {name: sha256(repo / name) for name in MODEL_CODE}
    code["source_workflow/06_estimate_and_render.py"] = sha256(repo / "source_workflow/06_estimate_and_render.py")
    return {"inputs": {k: v["sha256"] for k, v in inputs.items()}, "code": code,
            "parts": PARTS, "R_runtime": runtime}


def validate_claimed_outputs(receipts, model_dir):
    claimed = {}
    for part in PARTS:
        receipt = json.loads((receipts / f"{part}.json").read_text(encoding="utf-8"))
        if receipt.get("status") != "completed":
            raise RuntimeError(f"Estimation part {part} has not completed.")
        for path, digest in receipt["outputs"].items():
            if path in claimed and claimed[path] != digest:
                raise RuntimeError(f"Conflicting output receipts for {path}")
            claimed[path] = digest
    actual = file_hashes(model_dir)
    if claimed != actual:
        raise RuntimeError("Model outputs do not exactly match the completed stage receipts. "
                           "Use a new work directory if external files were added.")
    return actual


def estimate(repo, work, input_dir, rscript, resume):
    inputs = checked_inputs(input_dir)
    runtime = r_runtime(rscript, ("data.table", "fixest", "arrow"), repo, work / "logs/R_versions.log")
    identity = estimation_identity(repo, inputs, runtime)
    fingerprint = signature(identity)
    model_dir = work / "models" / fingerprint[:16]
    model_dir.mkdir(parents=True, exist_ok=True)
    receipts = work / "receipts" / fingerprint[:16]
    env = clean_environment(input_dir, model_dir, repo)
    print("Prepared panels: " + ", ".join(f"{name}={item['rows']:,}" for name, item in inputs.items()), flush=True)
    for part in PARTS:
        receipt_path = receipts / f"{part}.json"
        part_signature = signature({"estimation": fingerprint, "part": part})
        if resume and receipt_matches(receipt_path, part_signature, model_dir):
            print(f"Reusing verified estimation part: {part}", flush=True)
            continue
        before = {p.relative_to(model_dir).as_posix(): (p.stat().st_mtime_ns, p.stat().st_size)
                  for p in model_dir.rglob("*") if p.is_file()}
        receipt = {"stage": part, "signature": part_signature, "started": utc_now(), "status": "running"}
        write_json(receipt_path, receipt)
        try:
            run_logged([rscript, "--vanilla", str(repo / "record_level/R/01_models.R"), part], repo,
                       work / "logs" / f"estimate_{part}.log", env)
            changed = [p for p in model_dir.rglob("*") if p.is_file() and
                       before.get(p.relative_to(model_dir).as_posix()) != (p.stat().st_mtime_ns, p.stat().st_size)]
            outputs = {p.relative_to(model_dir).as_posix(): sha256(p) for p in changed}
            if not any(p.startswith("aggregate/models_") for p in outputs):
                raise RuntimeError(f"Estimation part {part} produced no model metadata.")
            receipt.update(status="completed", completed=utc_now(), outputs=outputs)
        except BaseException:
            receipt.update(status="failed", finished=utc_now())
            write_json(receipt_path, receipt)
            raise
        write_json(receipt_path, receipt)
    result = {"status": "completed", "signature": fingerprint, "completed": utc_now(),
              "input_dir": str(input_dir), "inputs": inputs, "model_dir": str(model_dir),
              "code": identity["code"], "parts": list(PARTS), "outputs": validate_claimed_outputs(receipts, model_dir),
              "runtime": {"python": sys.version, "platform": platform.platform(), "R": runtime}}
    write_json(work / "receipts/estimation.json", result)
    return result


def load_completed_estimation(repo, work, input_dir, rscript):
    path = work / "receipts/estimation.json"
    if not path.is_file():
        raise RuntimeError("No completed estimation receipt exists. Run --stage estimate first.")
    result = json.loads(path.read_text(encoding="utf-8"))
    inputs = checked_inputs(input_dir)
    runtime = r_runtime(rscript, ("data.table", "fixest", "arrow"), repo, work / "logs/R_versions.log")
    current = estimation_identity(repo, inputs, runtime)
    model_dir = Path(result["model_dir"]).resolve()
    if not model_dir.is_relative_to(work / "models"):
        raise RuntimeError("Estimation receipt refers outside this work directory.")
    if not receipt_matches(path, signature(current), model_dir):
        raise RuntimeError("Estimation inputs, code or outputs changed. Run --stage estimate before rendering.")
    if file_hashes(model_dir) != result["outputs"]:
        raise RuntimeError("Unrecorded files were added to the completed model outputs.")
    return result


def rendering_sources(repo):
    paths = [repo / "run.R", repo / "maintainer/assemble_aggregate.py"]
    for directory in ("scripts/R", "scripts/spec", "data/published"):
        paths += [p for p in (repo / directory).rglob("*") if p.is_file()]
    return {p.relative_to(repo).as_posix(): sha256(p) for p in sorted(paths)}


def assemble_fresh_aggregates(repo, model_dir, target, log_path):
    spec = importlib.util.spec_from_file_location("fitrec_assemble_fresh", repo / "maintainer/assemble_aggregate.py")
    if spec is None or spec.loader is None:
        raise RuntimeError("Cannot load the aggregate assembler.")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    module.AGG = target
    log_path.parent.mkdir(parents=True, exist_ok=True)
    with log_path.open("w", encoding="utf-8") as stream, contextlib.redirect_stdout(stream):
        module.aggregate(model_dir)
    # Model coverage must match the public specification, without substituting its estimates.
    def model_ids(path):
        with path.open(encoding="utf-8", newline="") as source:
            return {row["model_id"] for row in csv.DictReader(source)}
    expected = model_ids(repo / "data/aggregate/models.csv")
    actual = model_ids(target / "models.csv")
    if actual != expected:
        raise RuntimeError(f"Fitted model coverage differs: {len(actual)} actual, {len(expected)} expected; "
                           f"missing={sorted(expected-actual)}, extra={sorted(actual-expected)}")
    return len(actual)


def render(repo, work, estimation, rscript, resume):
    receipt_path = work / "receipts/rendering.json"
    previous = None
    if receipt_path.is_file():
        try:
            previous = json.loads(receipt_path.read_text(encoding="utf-8"))
        except (ValueError, OSError):
            pass
    receipt = {"status": "running", "started": utc_now(), "scope": REFERENCE_SCOPE}
    write_json(receipt_path, receipt)
    out = checkout = None
    try:
        import numpy
        import pandas
        sources = rendering_sources(repo)
        runtime = r_runtime(rscript, ("data.table", "ggplot2", "patchwork"), repo, work / "logs/R_render_versions.log")
        identity = {"estimation": estimation["signature"], "fit_outputs": estimation["outputs"], "sources": sources,
                    "runtime": {"R": runtime, "numpy": numpy.__version__, "pandas": pandas.__version__}}
        fingerprint = signature(identity)
        checkout = work / "render_checkout" / fingerprint[:16]
        out = work / "results" / fingerprint[:16]
        receipt.update(signature=fingerprint, source_hashes=sources, output_dir=str(out))
        if resume and previous and receipt_value_matches(previous, fingerprint, out):
            write_json(receipt_path, previous)
            print(f"Reusing verified rendered outputs: {out}", flush=True)
            return previous
        marker = checkout / ".fitrec-render.json"
        if checkout.exists() and any(checkout.iterdir()) and not marker.is_file():
            raise RuntimeError(f"Refusing to overwrite an unowned render directory: {checkout}")
        checkout.mkdir(parents=True, exist_ok=True)
        write_json(marker, {"signature": fingerprint})
        for relative in sources:
            if relative == "maintainer/assemble_aggregate.py":
                continue
            dest = checkout / relative
            dest.parent.mkdir(parents=True, exist_ok=True)
            shutil.copyfile(repo / relative, dest)
        write_json(receipt_path, receipt)
        count = assemble_fresh_aggregates(repo, Path(estimation["model_dir"]), checkout / "data/aggregate",
                                         work / "logs/assemble.log")
        env = clean_environment(output_dir=out, repo=repo)
        run_logged([rscript, "--vanilla", str(checkout / "run.R")], work, work / "logs/render.log", env)
        with (out / "validation/summary.csv").open(encoding="utf-8", newline="") as stream:
            checks = list(csv.DictReader(stream))
        if len(checks) != 2 or any(int(row["matched"]) != int(row["compared"]) for row in checks):
            raise RuntimeError("The rendered results did not reproduce all expected table and text values.")
        receipt.update(status="completed", completed=utc_now(), models=count, validation=checks,
                       outputs=file_hashes(out), fresh_aggregate_hashes=file_hashes(checkout / "data/aggregate"))
    except BaseException as exc:
        receipt.update(status="failed", finished=utc_now(),
                       error={"type": type(exc).__name__, "message": str(exc)})
        # A validation failure does not discard freshly fitted results or replace them
        # with the reference values. Preserve both the diagnostics and their hashes.
        if out is not None and out.is_dir():
            receipt["outputs"] = file_hashes(out)
            summary = out / "validation/summary.csv"
            if summary.is_file():
                with summary.open(encoding="utf-8", newline="") as stream:
                    receipt["validation"] = list(csv.DictReader(stream))
        if checkout is not None and (checkout / "data/aggregate").is_dir():
            receipt["fresh_aggregate_hashes"] = file_hashes(checkout / "data/aggregate")
        write_json(receipt_path, receipt)
        raise
    write_json(receipt_path, receipt)
    return receipt


def run_analysis(repo, work, input_dir, rscript=None, stage="all", resume=False, dry_run=False):
    repo, input_dir = Path(repo).resolve(), Path(input_dir).expanduser().resolve()
    work = validate_work_dir(repo, work)
    if stage not in ("estimate", "render", "all"):
        raise RuntimeError(f"Unknown analysis stage: {stage}")
    if dry_run:
        executable = find_rscript(rscript)
        print(f"Input panels: {input_dir}")
        print(f"Work directory: {work}")
        if stage in ("estimate", "all"):
            for part in PARTS:
                print(subprocess.list2cmdline([executable, "--vanilla", str(repo / "record_level/R/01_models.R"), part]))
        if stage in ("render", "all"):
            print("Assemble newly fitted outputs in an isolated render checkout, then run its run.R.")
        return None
    work.mkdir(parents=True, exist_ok=True)
    receipt_path = work / "reproduction.json"
    receipt = {"status": "running", "started": utc_now(), "stage": stage, "input_dir": str(input_dir),
               "scope": REFERENCE_SCOPE, "estimation_receipt": "receipts/estimation.json",
               "rendering_receipt": "receipts/rendering.json" if stage != "estimate" else None,
               "estimation_completed_in_this_run": False}
    write_json(receipt_path, receipt)
    try:
        executable = find_rscript(rscript)
        # Hash only the public reference folders, never raw data or credentials.
        protected = {relative: file_hashes(repo / relative) for relative in ("data/aggregate", "data/published")}
        if stage in ("estimate", "all"):
            fitted = estimate(repo, work, input_dir, executable, resume)
        else:
            fitted = load_completed_estimation(repo, work, input_dir, executable)
        receipt["estimation_completed_in_this_run"] = True
        write_json(receipt_path, receipt)
        result = render(repo, work, fitted, executable, resume) if stage in ("render", "all") else fitted
        for relative, hashes in protected.items():
            if hashes != file_hashes(repo / relative):
                raise RuntimeError(f"Repository reference files changed during the run: {relative}")
        receipt.update(status="completed", completed=utc_now(), result=result)
    except BaseException as exc:
        receipt.update(status="failed", finished=utc_now(),
                       error={"type": type(exc).__name__, "message": str(exc)})
        write_json(receipt_path, receipt)
        raise
    write_json(receipt_path, receipt)
    print(f"Completed {stage}. Receipt: {work / 'reproduction.json'}", flush=True)
    if result.get("output_dir"):
        print(f"Tables, figures and validation: {result['output_dir']}", flush=True)
    return result


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--stage", choices=("estimate", "render", "all"), default="all")
    parser.add_argument("--work-dir", type=Path, default=REPO / "data/processed/local/rebuild")
    parser.add_argument("--input-dir", type=Path, required=True)
    parser.add_argument("--rscript")
    parser.add_argument("--resume", action="store_true")
    parser.add_argument("--dry-run", action="store_true")
    args = parser.parse_args(argv)
    run_analysis(REPO, args.work_dir, args.input_dir, args.rscript, args.stage, args.resume, args.dry_run)
    return 0


if __name__ == "__main__":
    try:
        raise SystemExit(main())
    except (RuntimeError, OSError, ValueError) as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        raise SystemExit(1)
