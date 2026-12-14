#!/usr/bin/env python3
"""Create paper tables directly from recorded run artifacts."""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
from pathlib import Path


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def read_rows(path: Path, delimiter: str) -> tuple[list[str], list[dict[str, str]]]:
    with path.open("r", encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle, delimiter=delimiter)
        return list(reader.fieldnames or []), list(reader)


def write_tsv(path: Path, header: list[str], rows: list[dict[str, str]]) -> None:
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=header, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


def latex_table(path: Path, title: str, header: list[str], rows: list[dict[str, str]]) -> None:
    def esc(value: object) -> str:
        text = str(value)
        replacements = {
            "\\": "\\textbackslash{}",
            "&": "\\&",
            "%": "\\%",
            "$": "\\$",
            "#": "\\#",
            "_": "\\_",
            "{": "\\{",
            "}": "\\}",
            "~": "\\textasciitilde{}",
            "^": "\\textasciicircum{}",
        }
        return "".join(replacements.get(character, character) for character in text)

    columns = "l" + "r" * max(0, len(header) - 1)
    lines = [
        "\\begin{table}[t]",
        "\\centering",
        f"\\caption{{{esc(title)}}}",
        f"\\begin{{tabular}}{{{columns}}}",
        "\\hline",
        " & ".join(esc(item) for item in header) + " \\\\",
        "\\hline",
    ]
    lines.extend(
        " & ".join(esc(row.get(column, "")) for column in header) + " \\\\"
        for row in rows[:100]
    )
    lines.extend(["\\hline", "\\end{tabular}", "\\end{table}", ""])
    path.write_text("\n".join(lines), encoding="utf-8")


def copy_table(
    source: Path,
    output_dir: Path,
    stem: str,
    title: str,
    delimiter: str,
    manifest: dict,
) -> None:
    if not source.exists():
        return
    header, rows = read_rows(source, delimiter)
    target_tsv = output_dir / f"{stem}.tsv"
    write_tsv(target_tsv, header, rows)
    latex_table(output_dir / f"{stem}.tex", title, header, rows)
    manifest["tables"].append(
        {
            "id": stem,
            "tsv": str(target_tsv),
            "tex": str(output_dir / f"{stem}.tex"),
            "source": str(source),
            "source_sha256": sha256(source),
            "row_count": len(rows),
            "displayed_row_count": min(len(rows), 100),
            "truncated": len(rows) > 100,
        }
    )


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--run-dir", required=True)
    parser.add_argument("--output-dir", required=True)
    parser.add_argument("--manifest", required=True)
    args = parser.parse_args()
    run_dir = Path(args.run_dir).resolve()
    output_dir = Path(args.output_dir).resolve()
    manifest_path = Path(args.manifest).resolve()
    output_dir.mkdir(parents=True, exist_ok=True)
    if any(output_dir.iterdir()):
        raise SystemExit(f"table output directory is not empty: {output_dir}")
    table_manifest = {
        "analysis_manifest": str(manifest_path),
        "analysis_manifest_sha256": sha256(manifest_path),
        "tables": [],
    }
    manifest_data = json.loads(manifest_path.read_text(encoding="utf-8-sig"))
    cohort_rows = []
    inputs = manifest_data.get("inputs", {})
    tables = manifest_data.get("tables", {})
    workflow = manifest_data.get("workflow", {})
    cohort_rows.append(
        {
            "cohort": "single_cell_reference",
            "role": "discovery_or_source_reference",
            "enabled": str(bool(workflow.get("run_scissors") or workflow.get("run_scissor"))).lower(),
            "dataset_id": "inputs.single_cell_rds",
            "sample_manifest": tables.get("sample_id_column", "sample_id"),
            "expression_or_cell_path": inputs.get("single_cell_rds", ""),
        }
    )
    cohort_rows.append(
        {
            "cohort": "bulk_phenotype_training",
            "role": "scissor_phenotype_training",
            "enabled": str(bool(workflow.get("run_scissor"))).lower(),
            "dataset_id": "tables.scissor_bulk",
            "sample_manifest": tables.get("sample_id_column", "sample_id"),
            "expression_or_cell_path": tables.get("scissor_bulk", ""),
        }
    )
    cohort_rows.append(
        {
            "cohort": "external_bulk_validation",
            "role": "independent_bulk_validation",
            "enabled": str(bool(workflow.get("run_external_validation"))).lower(),
            "dataset_id": "tables.external_bulk",
            "sample_manifest": tables.get("sample_id_column", "sample_id"),
            "expression_or_cell_path": tables.get("external_bulk", ""),
        }
    )
    table1_header = [
        "cohort",
        "role",
        "enabled",
        "dataset_id",
        "sample_manifest",
        "expression_or_cell_path",
    ]
    table1_tsv = output_dir / "table1_cohorts_and_overlap.tsv"
    write_tsv(table1_tsv, table1_header, cohort_rows)
    latex_table(
        output_dir / "table1_cohorts_and_overlap.tex",
        "Cohort roles and input provenance",
        table1_header,
        cohort_rows,
    )
    table_manifest["tables"].append(
        {
            "id": "table1_cohorts_and_overlap",
            "tsv": str(table1_tsv),
            "tex": str(output_dir / "table1_cohorts_and_overlap.tex"),
            "source": str(manifest_path),
            "source_sha256": sha256(manifest_path),
            "row_count": len(cohort_rows),
        }
    )

    copy_table(
        run_dir / "stages" / "01_scissors" / "scissors_grid_audit.tsv",
        output_dir,
        "table2_scissors_grid_and_stability",
        "SCISSORS parameter grid and silhouette audit",
        "\t",
        table_manifest,
    )
    copy_table(
        run_dir / "stages" / "02_scissor" / "scissor_alpha_trace.tsv",
        output_dir,
        "table3_scissor_alpha_trace",
        "Scissor alpha trace",
        "\t",
        table_manifest,
    )
    copy_table(
        run_dir / "stages" / "03_integration" / "donor_stats.tsv",
        output_dir,
        "table4_donor_level_state_association",
        "Donor-level state association",
        "\t",
        table_manifest,
    )
    copy_table(
        run_dir / "stages" / "04b_deconvolution_lodo" / "lodo_metrics.tsv",
        output_dir,
        "table5_lodo_metrics",
        "Deconvolution LODO metrics",
        "\t",
        table_manifest,
    )
    copy_table(
        run_dir / "stages" / "05_validation" / "validation_association.tsv",
        output_dir,
        "table6_external_validation",
        "External validation association",
        "\t",
        table_manifest,
    )
    (output_dir / "table_manifest.json").write_text(
        json.dumps(table_manifest, indent=2, ensure_ascii=False) + "\n",
        encoding="utf-8",
    )
    print(output_dir / "table_manifest.json")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
