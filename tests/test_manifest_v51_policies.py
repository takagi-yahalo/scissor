"""Policy-level tests that do not require R."""

import copy
import importlib.util
import json
import tempfile
import unittest
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
GUARD = ROOT / "scripts" / "pipeline_guard.py"
spec = importlib.util.spec_from_file_location("pipeline_guard_v51", GUARD)
pipeline_guard = importlib.util.module_from_spec(spec)
spec.loader.exec_module(pipeline_guard)


class ManifestPolicyTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.root = Path(self.temp.name)
        self.data = json.loads(
            (ROOT / "assets" / "analysis_manifest.example.json").read_text(
                encoding="utf-8"
            )
        )
        self.data["analysis_id"] = "policy-test"
        self.data["output_dir"] = "run"
        self.data["project"] = {
            "organism": "synthetic",
            "tissue_or_compartment": "synthetic",
            "assay": "scRNA-seq",
        }
        (self.root / "single.rds").write_bytes(b"placeholder")
        (self.root / "bulk.csv").write_text(
            "gene_id,S1,S2\nG1,1,2\nG2,2,3\n", encoding="utf-8"
        )
        (self.root / "sc_manifest.csv").write_text(
            "sample_id,donor_id\nS1,D1\nS2,D2\n", encoding="utf-8"
        )
        self.data["inputs"]["single_cell_rds"] = "single.rds"
        self.data["tables"].update(
            {
                "scissor_bulk": "bulk.csv",
                "scissor_phenotype": "phenotype.csv",
                "external_bulk": None,
                "external_phenotype": None,
            }
        )
        self.data["workflow"].update(
            {
                "run_scissors": False,
                "run_discovery_lodo": False,
                "run_scissor": True,
                "run_integration": False,
                "run_deconvolution": False,
                "run_lodo_benchmark": False,
                "run_deconvolution_lodo": False,
                "run_external_validation": False,
            }
        )
        self.data["scissor"]["cv_policy"] = "require_unique_donors"
        self.data["outcome"] = {
            "family": "gaussian",
            "variable": "status",
            "time": None,
            "status": None,
            "positive_value": None,
        }
        self.data["cells"]["discovery_donor_ids"] = ["D1", "D2"]
        self.data["scissor"]["run_reliability_test"] = False
        self.write_phenotype(["D1", "D2"])
        self.manifest = self.root / "manifest.json"
        self.manifest.write_text(json.dumps(self.data), encoding="utf-8")

    def tearDown(self):
        self.temp.cleanup()

    def write_phenotype(self, donors):
        rows = ["sample_id,donor_id,time,status"]
        rows.extend(f"S{i+1},{donor},5,{i % 2}" for i, donor in enumerate(donors))
        (self.root / "phenotype.csv").write_text("\n".join(rows) + "\n", encoding="utf-8")

    def validate(self):
        return pipeline_guard.validate_manifest(self.manifest, check_files=True)

    def test_repeated_donor_blocks_official_scissor_cv(self):
        self.write_phenotype(["D1", "D1"])
        report = self.validate()
        self.assertFalse(report["ok"])
        self.assertTrue(any("repeated donor" in item for item in report["errors"]))

    def test_custom_grouped_cv_requires_explicit_script(self):
        self.write_phenotype(["D1", "D1"])
        self.data["scissor"]["cv_policy"] = "custom_grouped_cv_supplement"
        self.data["scissor"]["custom_grouped_cv_script"] = None
        self.manifest.write_text(json.dumps(self.data), encoding="utf-8")
        report = self.validate()
        self.assertFalse(report["ok"])
        self.assertTrue(
            any("custom_grouped_cv_supplement" in item for item in report["errors"])
        )

    def test_bayesprism_log_scale_is_blocked(self):
        self.data["workflow"]["run_scissors"] = True
        self.data["workflow"]["run_scissor"] = False
        self.data["workflow"]["run_deconvolution"] = True
        self.data["deconvolution"]["reference_scale"] = "raw_counts"
        self.data["deconvolution"]["mixture_scale"] = "log_expression"
        self.manifest.write_text(json.dumps(self.data), encoding="utf-8")
        report = self.validate()
        self.assertFalse(report["ok"])
        self.assertTrue(
            any("log-expression" in item for item in report["errors"])
        )

    def test_example_matches_declared_json_schema(self):
        try:
            import jsonschema
        except ImportError:
            self.skipTest("jsonschema is not installed in this Python runtime")
        schema = json.loads(
            (ROOT / "assets" / "analysis_manifest.schema.json").read_text(
                encoding="utf-8"
            )
        )
        jsonschema.validate(self.data, schema)


if __name__ == "__main__":
    unittest.main()
