"""Static regression checks retained from v5.1 and applicable to v5.2.

These tests do not execute R. R execution tests remain explicitly PENDING until
the target environment has R and the pinned packages installed.
"""

import json
import unittest
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]


class V51StaticContractTests(unittest.TestCase):
    def read(self, relative):
        return (ROOT / relative).read_text(encoding="utf-8")

    def test_scissors_grid_audit_contains_real_public_rerun(self):
        source = self.read("scripts/run_scissors.R")
        self.assertIn("compute_grid_audit <- function", source)
        self.assertIn("official_rerun", source)
        self.assertIn("silhouette_barcode_audit.tsv", source)
        self.assertIn("selected_by_grid", source)
        self.assertIn("cutoff_score = as.numeric(config$cutoff_score)", source)
        self.assertIn("tie_member_parameters", source)
        self.assertIn("order_sensitive", source)
        self.assertIn("selection_status", source)
        self.assertIn("one_to_one_jaccard", source)

    def test_silhouette_mapping_checks_pca_rownames(self):
        source = self.read("scripts/run_scissors.R")
        self.assertIn("Seurat::Embeddings", source)
        self.assertIn("pca_embedding", source)
        self.assertIn("silhouette_barcode_audit", source)

    def test_lodo_truth_uses_multinomial_draw(self):
        source = self.read("scripts/run_lodo_simulation.R")
        self.assertIn("truth[mixture_index, names(state_counts)]", source)
        self.assertIn("deconvolution LODO requires reference_scale=raw_counts", source)
        self.assertIn("counts columns do not exactly match Seurat cell order", source)

    def test_reliability_is_tristate(self):
        source = self.read("scripts/run_scissor.R")
        self.assertIn("reliability_performed", source)
        self.assertIn('status = if (!reliability_performed)', source)
        self.assertIn("official_cv_donor_independent", source)

    def test_integration_uses_filtered_reference(self):
        source = self.read("scripts/pipeline_guard.py")
        self.assertIn('output_dir / "stages" / "00_reference" / "reference_object.rds"', source)
        self.assertIn('"scissor_sample_donor_map.tsv"', source)

    def test_bayesprism_rejects_log_and_microarray_scales(self):
        source = self.read("scripts/run_bayesprism.R")
        self.assertIn("log_expression", source)
        self.assertIn("normalized_microarray", source)
        self.assertIn("Matrix::t(genes_by_samples)", source)
        self.assertIn("No automatic inverse/log transform", source)
        self.assertIn("linear_nonnegative/GEP reference mode is not implemented", source)

    def test_bayesprism_scale_check_runs_after_counts_are_loaded(self):
        source = self.read("scripts/run_bayesprism.R")
        counts_load = source.index("counts <- tryCatch(")
        reference_check = source.index("reference_values <-")
        self.assertLess(counts_load, reference_check)

    def test_manifest_declares_new_policy_fields(self):
        manifest = json.loads(self.read("assets/analysis_manifest.example.json"))
        self.assertEqual(manifest["scissor"]["cv_policy"], "require_unique_donors")
        self.assertEqual(manifest["scissors"]["grid_audit_enabled"], True)
        self.assertEqual(manifest["deconvolution"]["reference_scale"], "raw_counts")
        self.assertEqual(manifest["deconvolution"]["mixture_scale"], "raw_counts")


if __name__ == "__main__":
    unittest.main()
