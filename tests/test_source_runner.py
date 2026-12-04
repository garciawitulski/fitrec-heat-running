"""Boundary and provenance tests for the source-reproduction orchestrator."""
import argparse
import contextlib
import importlib.util
import io
import json
import os
import tempfile
import unittest
from pathlib import Path
from unittest import mock


REPO = Path(__file__).resolve().parents[1]


def load(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


entry = load("source_entry", REPO / "run_from_source.py")
analysis = load("source_analysis", REPO / "source_workflow/06_estimate_and_render.py")


class SourceRunnerTests(unittest.TestCase):
    def test_preparation_arguments_preserve_explicit_source_locations(self):
        args = argparse.Namespace(stage="all", work_dir=Path("work with spaces"), raw_dir=Path("original archives"),
                                  weather_cache=Path("cached climate"), download=True, workers=2)
        command = entry.preparation_command(args)
        self.assertEqual(command[command.index("--stage") + 1], "all")
        self.assertEqual(command[command.index("--raw-dir") + 1], "original archives")
        self.assertEqual(command[command.index("--weather-cache") + 1], "cached climate")
        self.assertEqual(command[command.index("--workers") + 1], "2")
        self.assertIn("--download", command)

    def test_download_is_opt_in(self):
        args = argparse.Namespace(stage="weather", work_dir=Path("work"), raw_dir=Path("raw"),
                                  weather_cache=None, download=False, workers=4)
        command = entry.preparation_command(args)
        self.assertNotIn("--download", command)
        self.assertNotIn("--weather-cache", command)

    def test_workers_default_and_invalid_values(self):
        self.assertEqual(entry.parser().parse_args([]).workers, 4)
        self.assertEqual(entry.parser().parse_args(["--workers", "1"]).workers, 1)
        for value in ("0", "-1", "1.5", "many"):
            with self.subTest(value=value), contextlib.redirect_stderr(io.StringIO()):
                with self.assertRaises(SystemExit) as error:
                    entry.parser().parse_args(["--workers", value])
                self.assertEqual(error.exception.code, 2)

    def test_protected_work_directories_are_rejected_before_writing(self):
        for destination in (REPO, REPO.parent, REPO / "data/aggregate", REPO / "scripts", REPO / "data/raw"):
            with self.subTest(destination=destination), self.assertRaises(RuntimeError):
                analysis.validate_work_dir(REPO, destination)
        self.assertEqual(analysis.validate_work_dir(REPO, REPO / "data/processed/local/rebuild"),
                         (REPO / "data/processed/local/rebuild").resolve())

    def test_missing_inputs_fail_before_arrow_or_r_is_used(self):
        with tempfile.TemporaryDirectory() as directory:
            with self.assertRaisesRegex(RuntimeError, "Prepared inputs are missing"):
                analysis.checked_inputs(Path(directory))

    def test_resume_checks_output_content_and_code_input_signature(self):
        with tempfile.TemporaryDirectory() as directory:
            base = Path(directory)
            output = base / "estimated.csv"
            output.write_text("coefficient\n1.25\n", encoding="utf-8")
            receipt = base / "receipt.json"
            analysis.write_json(receipt, {"status": "completed", "signature": "code-and-input-hash",
                                         "outputs": {"estimated.csv": analysis.sha256(output)}})
            self.assertTrue(analysis.receipt_matches(receipt, "code-and-input-hash", base))
            self.assertFalse(analysis.receipt_matches(receipt, "changed-code-or-input", base))
            output.write_text("coefficient\n9.99\n", encoding="utf-8")
            self.assertFalse(analysis.receipt_matches(receipt, "code-and-input-hash", base))

    def test_resume_rejects_receipt_path_traversal(self):
        with tempfile.TemporaryDirectory() as directory:
            parent = Path(directory)
            base = parent / "model_outputs"
            base.mkdir()
            external = parent / "other.txt"
            external.write_text("outside model outputs", encoding="utf-8")
            receipt = base / "receipt.json"
            analysis.write_json(receipt, {"status": "completed", "signature": "s",
                                         "outputs": {"../other.txt": analysis.sha256(external)}})
            self.assertFalse(analysis.receipt_matches(receipt, "s", base))

    def test_inherited_sensitivity_filter_cannot_narrow_reproduction(self):
        with mock.patch.dict(os.environ, {"FITREC_SPECS": "months", "FITREC_HEAT_INPUT_DIR": "old-input"}):
            env = analysis.clean_environment(Path("prepared"), Path("new-models"))
        self.assertNotIn("FITREC_SPECS", env)
        self.assertEqual(env["FITREC_HEAT_INPUT_DIR"], "prepared")
        self.assertEqual(env["FITREC_HEAT_OUTPUT"], "new-models")

    def test_reference_displays_are_explicitly_identified(self):
        copied = analysis.REFERENCE_SCOPE["copied_reference_inputs"]
        self.assertIn("Table S1", copied)
        self.assertIn("Figure S1 map", copied)
        self.assertIn("Figure 1 descriptive series", copied)
        self.assertLess(analysis.PARTS.index("daily"), analysis.PARTS.index("selection"))

    def test_failed_command_has_no_success_receipt(self):
        with tempfile.TemporaryDirectory() as directory:
            log = Path(directory) / "stage.log"
            with self.assertRaises(RuntimeError):
                analysis.run_logged([os.sys.executable, "-c", "raise SystemExit(7)"], directory, log)
            self.assertIn("Exit code: 7", log.read_text(encoding="utf-8"))
            self.assertEqual([p.name for p in Path(directory).iterdir()], ["stage.log"])

    def test_model_outputs_reject_unrecorded_files(self):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            outputs = root / "models"
            receipts = root / "receipts"
            outputs.mkdir()
            for part in analysis.PARTS:
                target = outputs / f"{part}.csv"
                target.write_text("value\n1\n", encoding="utf-8")
                analysis.write_json(receipts / f"{part}.json", {
                    "status": "completed", "outputs": {target.name: analysis.sha256(target)}})
            analysis.validate_claimed_outputs(receipts, outputs)
            (outputs / "unregistered.csv").write_text("value\n9\n", encoding="utf-8")
            with self.assertRaisesRegex(RuntimeError, "exactly match"):
                analysis.validate_claimed_outputs(receipts, outputs)

    def test_render_failure_replaces_previous_success_and_preserves_diagnostics(self):
        with tempfile.TemporaryDirectory() as directory:
            work = Path(directory)
            analysis.write_json(work / "reproduction.json", {"status": "completed", "result": "old-success"})
            analysis.write_json(work / "receipts/rendering.json", {"status": "completed", "result": "old-success"})
            model_dir = work / "models/fixture"
            model_dir.mkdir(parents=True)
            fitted = {"signature": "fixture", "outputs": {}, "model_dir": str(model_dir)}

            def fixture_aggregate(repo, models, target, log):
                target.mkdir(parents=True)
                (target / "models.csv").write_text("model_id\nfixture\n", encoding="utf-8")
                return 1

            def failed_renderer(command, cwd, log_path, env):
                self.assertEqual(json.loads((work / "reproduction.json").read_text())["status"], "running")
                self.assertEqual(json.loads((work / "receipts/rendering.json").read_text())["status"], "running")
                out = Path(env["FITREC_HEAT_OUTPUT"])
                (out / "validation").mkdir(parents=True)
                (out / "tables").mkdir()
                (out / "validation/summary.csv").write_text(
                    "check,compared,matched\ntable cells,1,0\nnumbers in the text,1,1\n", encoding="utf-8")
                (out / "tables/fixture.csv").write_text("estimated,reference\n1.01,1.00\n", encoding="utf-8")
                raise RuntimeError("Fixture numerical comparison failed")

            with mock.patch.object(analysis, "find_rscript", return_value="fixture-Rscript"), \
                    mock.patch.object(analysis, "estimate", return_value=fitted), \
                    mock.patch.object(analysis, "r_runtime", return_value={"versions": "fixture"}), \
                    mock.patch.object(analysis, "assemble_fresh_aggregates", side_effect=fixture_aggregate), \
                    mock.patch.object(analysis, "run_logged", side_effect=failed_renderer):
                with self.assertRaisesRegex(RuntimeError, "Fixture numerical comparison failed"):
                    analysis.run_analysis(REPO, work, work / "inputs", stage="all")

            summary = json.loads((work / "reproduction.json").read_text())
            failed = json.loads((work / "receipts/rendering.json").read_text())
            self.assertEqual(summary["status"], "failed")
            self.assertNotIn("result", summary)
            self.assertTrue(summary["estimation_completed_in_this_run"])
            self.assertEqual(failed["status"], "failed")
            self.assertEqual(failed["validation"][0]["matched"], "0")
            self.assertIn("tables/fixture.csv", failed["outputs"])
            self.assertIn("models.csv", failed["fresh_aggregate_hashes"])
            output = Path(failed["output_dir"]) / "tables/fixture.csv"
            self.assertEqual(analysis.sha256(output), failed["outputs"]["tables/fixture.csv"])

    def test_preparation_failure_invalidates_old_success(self):
        with tempfile.TemporaryDirectory() as directory:
            work = Path(directory)
            analysis.write_json(work / "reproduction.json", {"status": "completed", "result": "old-success"})

            def fail(*args, **kwargs):
                self.assertEqual(json.loads((work / "reproduction.json").read_text())["status"], "running")
                raise RuntimeError("Fixture preparation failed")

            with mock.patch.object(entry, "load_analysis_runner", return_value=analysis), \
                    mock.patch.object(analysis, "run_logged", side_effect=fail):
                with self.assertRaisesRegex(RuntimeError, "Fixture preparation failed"):
                    entry.main(["--stage", "source", "--work-dir", str(work)])
            summary = json.loads((work / "reproduction.json").read_text())
            self.assertEqual(summary["status"], "failed")
            self.assertEqual(summary["phase"], "preparation")
            self.assertNotIn("result", summary)

    def test_first_preparation_leaves_workspace_initialization_to_builder(self):
        with tempfile.TemporaryDirectory() as directory:
            work = Path(directory)

            def prepare(*args, **kwargs):
                self.assertFalse((work / "reproduction.json").exists())
                (work / ".fitrec-source-workspace.json").write_text("{}", encoding="utf-8")

            with mock.patch.object(entry, "load_analysis_runner", return_value=analysis), \
                    mock.patch.object(analysis, "run_logged", side_effect=prepare):
                entry.main(["--stage", "source", "--work-dir", str(work)])
            self.assertEqual(json.loads((work / "reproduction.json").read_text())["status"], "completed")


if __name__ == "__main__":
    unittest.main()
