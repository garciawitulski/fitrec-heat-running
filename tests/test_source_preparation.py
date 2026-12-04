"""Regression checks for source-workspace isolation and stage provenance."""
from __future__ import annotations
import ast
import hashlib
import importlib.util
import json
import os
from pathlib import Path
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location("build_panels", ROOT / "source_workflow/05_build_panels.py")
builder = importlib.util.module_from_spec(spec)
spec.loader.exec_module(builder)


class CacheIsolationTests(unittest.TestCase):
    def test_mutable_cache_metadata_is_a_separate_file(self):
        with tempfile.TemporaryDirectory() as temporary:
            folder = Path(temporary)
            for extension in ("json", "npz"):
                source, target = folder / ("source." + extension), folder / ("work." + extension)
                source.write_bytes(b"source bytes")
                builder.local_input(source, target, immutable=False)
                self.assertFalse(os.path.samefile(source, target))
                target.write_bytes(b"updated work bytes")
                self.assertEqual(source.read_bytes(), b"source bytes")

    def test_reuse_detaches_legacy_mutable_hardlink(self):
        with tempfile.TemporaryDirectory() as temporary:
            folder = Path(temporary)
            source, target = folder / "source.json", folder / "work.json"
            source.write_bytes(b"original receipt")
            try:
                os.link(source, target)
            except OSError as error:
                self.skipTest("Filesystem does not support hardlinks: " + type(error).__name__)
            self.assertTrue(os.path.samefile(source, target))
            builder.local_input(source, target, immutable=False)
            self.assertFalse(os.path.samefile(source, target))
            target.write_bytes(b"new receipt")
            self.assertEqual(source.read_bytes(), b"original receipt")

    def test_equal_size_different_content_is_rejected(self):
        with tempfile.TemporaryDirectory() as temporary:
            folder = Path(temporary)
            source, target = folder / "source.json", folder / "work.json"
            source.write_bytes(b"AAA")
            target.write_bytes(b"BBB")
            with self.assertRaisesRegex(ValueError, "Existing input differs"):
                builder.local_input(source, target, immutable=False)
            self.assertEqual(source.read_bytes(), b"AAA")
            self.assertEqual(target.read_bytes(), b"BBB")


class StageProvenanceTests(unittest.TestCase):
    def test_weather_rejects_a_new_upstream_source_receipt(self):
        # Exercise the actual receipt-verification functions without importing
        # the scientific stack or requiring any licensed research records.
        parsed = ast.parse((ROOT / "source_workflow/pipeline/prepare.py").read_text())
        nodes = [node for node in parsed.body if isinstance(node, ast.FunctionDef)
                 and node.name in ("stage_receipt", "verify_stage")]
        with tempfile.TemporaryDirectory() as temporary:
            project = Path(temporary)
            def digest(path):
                return hashlib.sha256(path.read_bytes()).hexdigest()
            namespace = {"PROJECT": project, "json": json, "sha256": digest,
                         "stage_signature": lambda stage: {}, "weather_document_hashes": lambda: {}}
            exec(compile(ast.Module(body=nodes, type_ignores=[]), "prepare_receipt_functions", "exec"), namespace)
            raw = project / "data/raw"
            raw.mkdir(parents=True)
            for name in ("endomondoHR.json.gz", "endomondoMeta.json.gz"):
                (raw / name).write_bytes(b"test fixture")
            result = project / "source_output.parquet"
            result.write_bytes(b"first source result")
            source = {"code": {}, "inputs": {p.name: digest(p) for p in raw.iterdir()},
                      "outputs": {result.name: digest(result)}}
            receipt_path = namespace["stage_receipt"]
            receipt_path("source").parent.mkdir(parents=True)
            receipt_path("source").write_text(json.dumps(source))
            weather = {"code": {}, "inputs": {"source_receipt": source}, "outputs": {}, "cache_documents": {}}
            receipt_path("weather").write_text(json.dumps(weather))
            namespace["verify_stage"]("weather")
            result.write_bytes(b"second valid source result")
            source["outputs"][result.name] = digest(result)
            receipt_path("source").write_text(json.dumps(source))
            namespace["verify_stage"]("source")
            with self.assertRaisesRegex(RuntimeError, "weather inputs changed"):
                namespace["verify_stage"]("weather")


if __name__ == "__main__":
    unittest.main()
