#!/usr/bin/env python3
"""Prepare the source records, fit the registered models, and reproduce the displays.

The preparation stages download only when --download is supplied. Estimation reads
individual records and uses the unchanged R implementation in record_level/R/.
Generated files stay in the work directory; the repository's reference data are
never replaced. See source_workflow/README.md for source access and dependencies.
"""
from __future__ import annotations

import argparse
import importlib.util
import subprocess
import sys
from pathlib import Path


REPO = Path(__file__).resolve().parent
PREPARATION_STAGES = ("inspect", "source", "weather", "panels", "prepare")


def load_analysis_runner(repo=REPO):
    path = repo / "source_workflow/06_estimate_and_render.py"
    spec = importlib.util.spec_from_file_location("fitrec_source_analysis", path)
    if spec is None or spec.loader is None:
        raise RuntimeError(f"Cannot load analysis runner: {path}")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def preparation_command(args, repo=REPO):
    stage = "all" if args.stage in ("prepare", "all") else args.stage
    command = [sys.executable, "-B", str(repo / "source_workflow/05_build_panels.py"),
               "--stage", stage, "--work-dir", str(args.work_dir),
               "--raw-dir", str(args.raw_dir), "--workers", str(args.workers)]
    if args.weather_cache is not None:
        command += ["--weather-cache", str(args.weather_cache)]
    if args.download:
        command.append("--download")
    return command


def positive_integer(value):
    try:
        number = int(value)
    except ValueError as exc:
        raise argparse.ArgumentTypeError("must be a positive integer") from exc
    if number < 1:
        raise argparse.ArgumentTypeError("must be a positive integer")
    return number


def parser():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--stage", choices=PREPARATION_STAGES + ("estimate", "render", "all"), default="all")
    p.add_argument("--work-dir", type=Path, default=REPO / "data/processed/local/rebuild",
                   help="Local preparation, model, log and result directory.")
    p.add_argument("--raw-dir", type=Path, default=REPO / "data/raw",
                   help="Directory containing the original FitRec archives.")
    p.add_argument("--weather-cache", type=Path, help="Existing weather cache accepted by the preparation workflow.")
    p.add_argument("--workers", type=positive_integer, default=4,
                   help="Processes for Python preparation only (default: 4); use 1 or 2 to reduce memory use.")
    p.add_argument("--download", action="store_true", help="Permit missing downloads from the official providers.")
    p.add_argument("--input-dir", type=Path,
                   help="Use existing prepared Parquet panels; with --stage all, skip preparation.")
    p.add_argument("--rscript", help="Rscript executable; otherwise discover it on PATH or in the Windows R installation.")
    p.add_argument("--resume", action="store_true",
                   help="Reuse an estimation/render stage only if its code, inputs and saved outputs still match its receipt.")
    p.add_argument("--dry-run", action="store_true", help="Print the selected commands without executing them or creating files.")
    return p


def main(argv=None):
    args = parser().parse_args(argv)
    runner = load_analysis_runner()
    args.work_dir = runner.validate_work_dir(REPO, args.work_dir)
    args.raw_dir = args.raw_dir.expanduser().resolve()
    if args.weather_cache is not None:
        args.weather_cache = args.weather_cache.expanduser().resolve()
    if args.input_dir is not None and args.stage in PREPARATION_STAGES:
        raise RuntimeError("--input-dir applies to estimation and rendering, not to preparation stages.")
    prepare = args.stage in PREPARATION_STAGES or (args.stage == "all" and args.input_dir is None)
    if prepare:
        command = preparation_command(args)
        if args.dry_run:
            print(subprocess.list2cmdline(command))
        else:
            if not (REPO / "source_workflow/05_build_panels.py").is_file():
                raise RuntimeError("The preparation script source_workflow/05_build_panels.py is missing.")
            # inspect remains read-only, including when its work directory does not exist.
            if args.stage == "inspect":
                subprocess.run(command, cwd=REPO, check=True)
            else:
                receipt_path = args.work_dir / "reproduction.json"
                receipt = {"status": "running", "started": runner.utc_now(), "stage": args.stage,
                           "phase": "preparation"}
                # On the first run, the builder owns initialization of an empty work
                # directory. On reruns, invalidate an earlier success before starting.
                if receipt_path.exists():
                    runner.write_json(receipt_path, receipt)
                try:
                    runner.run_logged(command, REPO, args.work_dir / "logs" / f"prepare_{args.stage}.log")
                except BaseException as exc:
                    receipt.update(status="failed", finished=runner.utc_now(),
                                   error={"type": type(exc).__name__, "message": str(exc)})
                    if receipt_path.exists() or (args.work_dir / ".fitrec-source-workspace.json").exists():
                        runner.write_json(receipt_path, receipt)
                    raise
                if args.stage != "all":
                    receipt.update(status="completed", completed=runner.utc_now())
                    runner.write_json(receipt_path, receipt)
    if args.stage in ("estimate", "render", "all"):
        inputs = (args.input_dir or args.work_dir / "data/record_level").expanduser().resolve()
        runner.run_analysis(REPO, args.work_dir, inputs, args.rscript, args.stage,
                            resume=args.resume, dry_run=args.dry_run)
    return 0


if __name__ == "__main__":
    try:
        raise SystemExit(main())
    except (RuntimeError, OSError, subprocess.CalledProcessError) as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        raise SystemExit(1)
