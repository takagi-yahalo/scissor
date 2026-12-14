"""Regression test for source-hash and vector-file verification."""

import json
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
VERIFIER = ROOT / "scripts" / "verify_figure_outputs.py"
TABLE_VERIFIER = ROOT / "scripts" / "verify_table_outputs.py"


class FigureVerifierTests(unittest.TestCase):
    def test_valid_vector_figures_and_sources_pass(self):
        with tempfile.TemporaryDirectory() as temp:
            root = Path(temp)
            source = root / "source.tsv"
            source.write_text("state\tn\nA\t4\n", encoding="utf-8")
            figure_dir = root / "figures"
            figure_dir.mkdir()
            pdf = figure_dir / "fig1.pdf"
            pdf.write_bytes(b"%PDF-1.4\n% synthetic fixture\n")
            svg = figure_dir / "fig1.svg"
            svg.write_text(
                '<svg xmlns="http://www.w3.org/2000/svg"><text>fixture</text></svg>',
                encoding="utf-8",
            )
            manifest = {
                "figures": [
                    {
                        "id": "fig1",
                        "path_pdf": str(pdf),
                        "path_svg": str(svg),
                        "caption": "Synthetic fixture; n = 4 cells.",
                        "analysis_unit": "cell",
                        "n": {"cells": 4},
                        "data_sources": [str(source)],
                    }
                ],
                "sources": [{"path": str(source)}],
            }
            (figure_dir / "figure_manifest.json").write_text(
                json.dumps(manifest), encoding="utf-8"
            )
            result = subprocess.run(
                [sys.executable, str(VERIFIER), "--figure-dir", str(figure_dir)],
                capture_output=True,
                text=True,
                check=False,
            )
            self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
            verified = json.loads(
                (figure_dir / "figure_manifest.json").read_text(encoding="utf-8")
            )
            self.assertIn("sha256", verified["sources"][0])
            self.assertEqual(verified["verification"]["status"], "passed")

    def test_missing_source_fails(self):
        with tempfile.TemporaryDirectory() as temp:
            root = Path(temp)
            figure_dir = root / "figures"
            figure_dir.mkdir()
            (figure_dir / "figure_manifest.json").write_text(
                json.dumps(
                    {
                        "figures": [
                            {
                                "id": "fig1",
                                "path_pdf": str(root / "missing.pdf"),
                                "path_svg": str(root / "missing.svg"),
                                "caption": "Fixture.",
                                "analysis_unit": "cell",
                                "n": {"cells": 1},
                                "data_sources": [str(root / "missing.tsv")],
                            }
                        ],
                        "sources": [],
                    }
                ),
                encoding="utf-8",
            )
            result = subprocess.run(
                [sys.executable, str(VERIFIER), "--figure-dir", str(figure_dir)],
                capture_output=True,
                text=True,
                check=False,
            )
            self.assertNotEqual(result.returncode, 0)
            self.assertIn("missing", result.stdout.lower())

    def test_table_sources_and_vector_tex_are_verified(self):
        with tempfile.TemporaryDirectory() as temp:
            root = Path(temp)
            source = root / "source.tsv"
            source.write_text("a\tb\n1\t2\n", encoding="utf-8")
            tsv = root / "table.tsv"
            tsv.write_text("a\tb\n1\t2\n", encoding="utf-8")
            tex = root / "table.tex"
            tex.write_text("\\\\begin{tabular}{lr}a & b \\\\\\\\end{tabular}\n", encoding="utf-8")
            manifest = {
                "tables": [
                    {
                        "id": "table_test",
                        "tsv": str(tsv),
                        "tex": str(tex),
                        "source": str(source),
                        "source_sha256": __import__("hashlib").sha256(
                            source.read_bytes()
                        ).hexdigest(),
                        "row_count": 1,
                    }
                ]
            }
            (root / "table_manifest.json").write_text(
                json.dumps(manifest), encoding="utf-8"
            )
            result = subprocess.run(
                [sys.executable, str(TABLE_VERIFIER), "--table-dir", str(root)],
                capture_output=True,
                text=True,
                check=False,
            )
            self.assertEqual(result.returncode, 0, result.stdout + result.stderr)


if __name__ == "__main__":
    unittest.main()
