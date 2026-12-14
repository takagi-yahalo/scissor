"""Static and policy regressions for the v5.2 repair set.

The R-dependent behavior is also covered by executable R test scripts. Those
tests remain PENDING when R/Rscript is unavailable in the authoring runtime.
"""

import json
import unittest
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]


class V52ContractTests(unittest.TestCase):
    def read(self, relative):
        return (ROOT / relative).read_text(encoding="utf-8")

    def test_scissors_stability_is_per_run_and_missing_states_are_preserved(self):
        source = self.read("scripts/run_scissors.R")
        self.assertIn("state_stability", source)
        self.assertIn("state_absent", source)
        self.assertIn("n_runs_observed", source)
        self.assertIn("jaccard_zero_counted_as_failure", source)
        self.assertNotIn(
            "state_best <- aggregate(jaccard ~ baseline_state",
            source,
        )

    def test_grid_cutoff_eligibility_is_separate_from_unconstrained_best(self):
        source = self.read("scripts/run_scissors.R")
        for token in (
            "eligible_by_cutoff",
            "best_unconstrained",
            "best_eligible",
            "matches_official_selection",
            "selection_status",
        ):
            self.assertIn(token, source)

    def test_global_matching_is_not_greedy(self):
        source = self.read("scripts/r_utils.R")
        self.assertIn("hungarian_linear_assignment", source)
        self.assertIn("max_weight_assignment", source)
        self.assertNotIn("used_baseline <- character()", source)

    def test_discovery_lodo_is_conditional_and_uses_signed_abstention(self):
        source = self.read("scripts/run_discovery_lodo.R")
        for token in (
            "conditional_discovery_lodo",
            "full_pipeline_discovery_lodo",
            'identical(direction, "down")',
            "assignment_status",
            "top1_top2_margin",
            "max_weight_assignment",
        ):
            self.assertIn(token, source)
        self.assertNotIn("intersect(colnames(truth), colnames(predicted))", source)

    def test_deconvolution_missing_states_remain_in_coverage(self):
        source = self.read("scripts/run_lodo_simulation.R")
        for token in (
            "expected_states",
            "missing_state",
            "lodo_state_coverage.tsv",
            "prediction_coverage_fraction",
        ):
            self.assertIn(token, source)

    def test_cox_uses_merged_response_column_and_model_n(self):
        source = self.read("scripts/run_integration.R")
        for token in (
            "response_value",
            "order(frame$donor_id)",
            "fit$n",
            "n_events",
            "Cox donor time/status must be finite",
        ):
            self.assertIn(token, source)

    def test_bayesprism_adapter_requires_count_matrix_raw_counts(self):
        source = self.read("scripts/run_bayesprism.R")
        self.assertIn("supports only raw_counts reference input", source)
        self.assertIn("requires raw_counts mixture input", source)
        self.assertIn("signature_definition_role", source)

    def test_scissor_blocks_donor_cv_before_model_and_records_compatibility(self):
        source = self.read("scripts/run_scissor.R")
        for token in (
            "allow_exploratory_sample_cv",
            "blocked_donor_cv",
            "Official Scissor was not called",
            "compatibility_preprocessing",
            "execution_status",
            "model_fit_status",
            "runtime_validation_status",
            "alpha_trace_status",
        ):
            self.assertIn(token, source)

    def test_scissors_signature_rule_and_donor_pseudobulk_are_explicit(self):
        source = self.read("scripts/run_scissors.R")
        for token in (
            "signature_rule",
            "donor_marker_pseudobulk.tsv",
            "signature_tier",
            "require_donor_support",
            "n_donors_supporting",
        ):
            self.assertIn(token, source)

    def test_scissor_declares_bulk_scale_and_platform(self):
        source = self.read("scripts/run_scissor.R")
        for token in (
            "bulk_expression_scale",
            "bulk_normalization_method",
            "bulk_platform",
            "tissue_compartment",
            "joint_quantile_normalization_note",
        ):
            self.assertIn(token, source)

    def test_adapter_smoke_test_is_present(self):
        self.assertTrue((ROOT / "scripts" / "bayesprism_adapter_smoke_test.R").exists())
        self.assertTrue((ROOT / "tests" / "test_global_matching.R").exists())

    def test_schema_conditional_fields_when_jsonschema_is_available(self):
        try:
            import jsonschema
        except ImportError:
            self.skipTest("jsonschema is not installed in this Python runtime")
        manifest = json.loads(self.read("assets/analysis_manifest.example.json"))
        schema = json.loads(self.read("assets/analysis_manifest.schema.json"))
        manifest["scissor"].pop("compatibility", None)
        with self.assertRaises(jsonschema.ValidationError):
            jsonschema.validate(manifest, schema)

    def test_example_defaults_are_safe(self):
        manifest = json.loads(self.read("assets/analysis_manifest.example.json"))
        workflow = manifest["workflow"]
        self.assertFalse(workflow["run_deconvolution"])
        self.assertFalse(workflow["run_deconvolution_lodo"])
        self.assertFalse(workflow["run_external_validation"])
        self.assertEqual(manifest["tables"]["bulk_expression_scale"], "log_expression")
        self.assertFalse(manifest["scissor"]["allow_exploratory_sample_cv"])
        self.assertIn("compatibility", manifest["scissor"])
        self.assertIn("signature_rule", manifest["scissors"])


if __name__ == "__main__":
    unittest.main()
