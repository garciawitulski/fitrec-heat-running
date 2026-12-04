"""Full-suite test gate required before any massive weather download (approved 2026-09-28).

`python -B src/python/test_gate.py` runs the whole unittest suite and records the
result with a checksum of every source, test and config file. `require_green()`
refuses unless the latest record shows every test passing (at least
MINIMUM_TESTS) and no source, test or config file has changed since.
"""
from __future__ import annotations

import hashlib
import json
import re
import subprocess
import sys
sys.dont_write_bytecode = True

from project_io import PROJECT, output_path, utc_now, write_json

RECORD = "outputs/logs/test_gate.json"
MINIMUM_TESTS = 260
TREE_GLOBS = ("src/python/*.py", "tests/*.py", "config/*", "*.py")


def code_tree_sha256():
    """One digest over every source, test, config and root script file (path + bytes)."""
    digest = hashlib.sha256()
    for pattern in TREE_GLOBS:
        for path in sorted(PROJECT.glob(pattern)):
            if path.is_file():
                digest.update(path.relative_to(PROJECT).as_posix().encode())
                digest.update(hashlib.sha256(path.read_bytes()).digest())
    return digest.hexdigest()


def parse(output):
    ran = re.search(r"^Ran (\d+) tests? in", output, re.M)
    status = re.search(r"^(OK|FAILED)(?: \(([^)]*)\))?\s*$", output, re.M)
    counts = {"failures": 0, "errors": 0, "skipped": 0}
    if status and status.group(2):
        for key, value in re.findall(r"(failures|errors|skipped)=(\d+)", status.group(2)):
            counts[key] = int(value)
    return {"tests_run": int(ran.group(1)) if ran else 0, **counts,
            "all_passed": bool(ran and status and status.group(1) == "OK")}


def run_and_record():
    before = code_tree_sha256()
    result = subprocess.run([sys.executable, "-B", "-m", "unittest", "discover", "-s", "tests"],
                            cwd=PROJECT, capture_output=True, text=True)
    summary = parse(result.stdout + "\n" + result.stderr)
    if code_tree_sha256() != before:
        raise RuntimeError("Source, test or config files changed while the suite was running")
    record = {"recorded_at_utc": utc_now(), **summary, "minimum_tests": MINIMUM_TESTS,
              "green": bool(summary["all_passed"] and summary["tests_run"] >= MINIMUM_TESTS),
              "code_tree_sha256": before, "command": "python -B -m unittest discover -s tests"}
    write_json(RECORD, record)
    return record


CONFIG = "config/stage1c_pilot.json"
CONFIG_SHA256 = "23a14c875888882a6878261968ffe414b2b053082e3c03021ac4027e228bbf1e"
PILOT_DECISION = "outputs/audit/stage1c_pilot_decision.json"
APPROVED_DECISION = "B. PILOT_REPAIRED_WITH_LAND_AWARE_RULE"


def require_green():
    """Raise unless the recorded full suite is green for the current code tree, the rule file is
    unchanged, the approved pilot decision is B and the public privacy scan is clean."""
    path = output_path(RECORD)
    if not path.is_file():
        raise RuntimeError("No full-suite test record; run src/python/test_gate.py first")
    record = json.loads(path.read_text(encoding="utf-8"))
    if not record.get("green") or record.get("failures") or record.get("errors"):
        raise RuntimeError("Full test suite is not green; massive downloads are blocked")
    if record.get("tests_run", 0) < MINIMUM_TESTS:
        raise RuntimeError("Recorded suite ran fewer tests than required")
    if record.get("code_tree_sha256") != code_tree_sha256():
        raise RuntimeError("Code, tests or config changed since the green test record; rerun the suite")
    from project_io import sha256
    from public_privacy import scan_project
    if sha256(output_path(CONFIG)) != CONFIG_SHA256:
        raise RuntimeError("config/stage1c_pilot.json changed; the approved rule file must stay byte-identical")
    if json.loads(output_path(PILOT_DECISION).read_text(encoding="utf-8")).get("decision") != APPROVED_DECISION:
        raise RuntimeError("Approved pilot decision B is not the recorded decision")
    if scan_project(PROJECT):
        raise RuntimeError("Public privacy scan reports violations")
    return record


if __name__ == "__main__":
    outcome = run_and_record()
    print(json.dumps({k: outcome[k] for k in ("tests_run", "failures", "errors", "skipped", "green")}))
    raise SystemExit(0 if outcome["green"] else 1)
