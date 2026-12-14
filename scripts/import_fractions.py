#!/usr/bin/env python3
"""Validate and normalize external deconvolution fractions to a frozen TSV contract."""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
from datetime import datetime, timezone
from pathlib import Path


def delimiter_for(path: Path) -> str:
    return "\t" if ".tsv" in [suffix.lower() for suffix in path.suffixes] else ","


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", required=True)
    parser.add_argument("--output", required=True)
    parser.add_argument(
        "--cohort",
        required=True,
        choices=("scissor_training", "external_validation"),
    )
    parser.add_argument("--method", default="CIBERSORTx")
    parser.add_argument("--mode", required=True, choices=("relative", "absolute"))
    parser.add_argument("--sample-column", default="sample_id")
    parser.add_argument("--sum-tolerance", type=float, default=0.05)
    parser.add_argument("--analysis-id")
    parser.add_argument("--manifest-sha256")
    args = parser.parse_args()

    source = Path(args.input).resolve()
    destination = Path(args.output).resolve()
    if not source.exists():
        raise SystemExit(f"input fraction table not found: {source}")
    if destination.exists():
        raise SystemExit(f"refusing to overwrite existing output: {destination}")

    with source.open("r", encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle, delimiter=delimiter_for(source))
        if not reader.fieldnames:
            raise SystemExit("input fraction table has no header")
        if args.sample_column not in reader.fieldnames:
            raise SystemExit(
                f"input lacks sample column {args.sample_column!r}; "
                f"available columns: {reader.fieldnames}"
            )
        quality_names = {
            "correlation",
            "rmse",
            "p-value",
            "p_value",
            "pvalue",
            "absolute_score",
            "absolute score",
            "class",
        }
        value_columns = [
            column
            for column in reader.fieldnames
            if column != args.sample_column
            and column.strip().lower() not in quality_names
        ]
        quality_columns = [
            column
            for column in reader.fieldnames
            if column != args.sample_column and column not in value_columns
        ]
        rows = list(reader)

    if not rows:
        raise SystemExit("input fraction table has no sample rows")
    if not value_columns:
        raise SystemExit("input fraction table has no state columns")
    sample_ids = [(row.get(args.sample_column) or "").strip() for row in rows]
    if any(not sample for sample in sample_ids):
        raise SystemExit("blank sample ID encountered")
    if len(sample_ids) != len(set(sample_ids)):
        raise SystemExit("duplicate sample IDs encountered")

    parsed: list[list[float]] = []
    for row_number, row in enumerate(rows, start=2):
        values: list[float] = []
        for state in value_columns:
            raw = (row.get(state) or "").strip()
            try:
                value = float(raw)
            except ValueError as exc:
                raise SystemExit(
                    f"non-numeric fraction for {state!r} at row {row_number}"
                ) from exc
            if not math.isfinite(value) or value < -1e-8:
                raise SystemExit(
                    f"invalid fraction for {state!r} at row {row_number}: {value}"
                )
            values.append(max(value, 0.0))
        total = sum(values)
        if args.mode == "relative" and abs(total - 1.0) > args.sum_tolerance:
            raise SystemExit(
                f"fraction sum at row {row_number} is {total:.6f}; "
                f"expected 1 ± {args.sum_tolerance}"
            )
        parsed.append(values)

    destination.parent.mkdir(parents=True, exist_ok=True)
    temp = destination.with_suffix(destination.suffix + ".tmp")
    with temp.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(["sample_id", *value_columns])
        for sample, values in zip(sample_ids, parsed):
            writer.writerow([sample, *[format(value, ".12g") for value in values]])
    temp.replace(destination)

    metadata = {
        "status": "complete",
        "cohort": args.cohort,
        "method": args.method,
        "analysis_id": args.analysis_id,
        "manifest_sha256": args.manifest_sha256,
        "script_sha256": sha256(Path(__file__).resolve()),
        "source_path": str(source),
        "source_sha256": sha256(source),
        "output_path": str(destination),
        "sample_count": len(sample_ids),
        "state_count": len(value_columns),
        "states": value_columns,
        "quality_columns": quality_columns,
        "output_mode": args.mode,
        "value_table": (
            "fractions_state_first.tsv"
            if args.mode == "relative"
            else "absolute_scores_state_first.tsv"
        ),
        "note": (
            "External values were validated without rescaling. Relative and "
            "absolute outputs retain different semantics."
        ),
        "checked_at": datetime.now(timezone.utc).isoformat(),
    }
    metadata_path = destination.parent / "deconvolution_metadata.json"
    if quality_columns:
        quality_path = destination.parent / "quality_metrics.tsv"
        with quality_path.open("w", encoding="utf-8", newline="") as handle:
            writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
            writer.writerow(["sample_id", *quality_columns])
            for row in rows:
                writer.writerow(
                    [row.get(args.sample_column, ""), *[row.get(c, "") for c in quality_columns]]
                )
    metadata_path.write_text(
        json.dumps(metadata, indent=2, ensure_ascii=False) + "\n",
        encoding="utf-8",
    )
    print(destination)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
