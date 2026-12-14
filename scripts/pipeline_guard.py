#!/usr/bin/env python3
"""Leakage-safe, branch-aware orchestration for SCISSORS and Scissor."""

from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import json
import math
import os
import platform
import re
import shutil
import subprocess
import sys
import tempfile
from collections import Counter
from datetime import datetime, timezone
from pathlib import Path
from typing import Any


SCHEMA_VERSION = "3.0"
SKILL_NAME = "scissors-scissor-analysis"
SCRIPT_DIR = Path(__file__).resolve().parent
SKILL_DIR = SCRIPT_DIR.parent
ASSET_DIR = SKILL_DIR / "assets"
STAGES = (
    "reference",
    "scissors",
    "discovery_lodo",
    "scissor",
    "integration",
    "deconvolution",
    "deconvolution_lodo",
    "validation",
)
MISSING = object()


def _get(data: dict[str, Any], path: str, default: Any = MISSING) -> Any:
    current: Any = data
    for part in path.split("."):
        if not isinstance(current, dict) or part not in current:
            if default is MISSING:
                raise KeyError(path)
            return default
        current = current[part]
    return current


def _resolve(base: Path, value: str | os.PathLike[str]) -> Path:
    path = Path(value).expanduser()
    if not path.is_absolute():
        path = base / path
    return path.resolve()


def _open_text(path: Path):
    if path.suffix.lower() == ".gz":
        return gzip.open(path, "rt", encoding="utf-8-sig", newline="")
    return path.open("r", encoding="utf-8-sig", newline="")


def _delimiter(path: Path, configured: str) -> str:
    value = str(configured or "auto").lower()
    if value == "csv":
        return ","
    if value == "tsv":
        return "\t"
    if value != "auto":
        raise ValueError("tables.delimiter must be auto, csv, or tsv")
    suffixes = [s.lower() for s in path.suffixes]
    return "\t" if ".tsv" in suffixes or ".tab" in suffixes else ","


def _atomic_json(path: Path, payload: Any) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    temp = path.with_suffix(path.suffix + ".tmp")
    temp.write_text(
        json.dumps(payload, indent=2, ensure_ascii=False) + "\n", encoding="utf-8"
    )
    temp.replace(path)


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def _read_bulk_summary(
    path: Path, orientation: str, delimiter: str
) -> tuple[list[str], list[str]]:
    genes: list[str] = []
    samples: list[str] = []
    with _open_text(path) as handle:
        reader = csv.reader(handle, delimiter=delimiter)
        try:
            header = next(reader)
        except StopIteration as exc:
            raise ValueError(f"bulk table is empty: {path}") from exc
        if len(header) < 2:
            raise ValueError(f"bulk table needs at least two columns: {path}")
        if orientation == "genes_by_samples":
            for row_number, row in enumerate(reader, start=2):
                if not row or not row[0].strip():
                    raise ValueError(f"empty gene ID at {path}:{row_number}")
                genes.append(row[0].strip())
            samples = [item.strip() for item in header[1:]]
        elif orientation == "samples_by_genes":
            genes = [item.strip() for item in header[1:]]
            for row_number, row in enumerate(reader, start=2):
                if not row or not row[0].strip():
                    raise ValueError(f"empty sample ID at {path}:{row_number}")
                samples.append(row[0].strip())
        else:
            raise ValueError(
                "tables.bulk_orientation must be genes_by_samples or samples_by_genes"
            )
    for label, values in (("sample", samples), ("gene", genes)):
        if not values or any(not value for value in values):
            raise ValueError(f"blank or absent {label} IDs in {path}")
        seen: set[str] = set()
        duplicates: list[str] = []
        for value in values:
            if value in seen and value not in duplicates:
                duplicates.append(value)
            seen.add(value)
        if duplicates:
            raise ValueError(
                f"duplicate {label} IDs in {path}: {', '.join(duplicates[:8])}"
            )
    return samples, genes


def _read_table(
    path: Path, delimiter: str
) -> tuple[list[str], list[dict[str, str]]]:
    with _open_text(path) as handle:
        reader = csv.DictReader(handle, delimiter=delimiter)
        return list(reader.fieldnames or []), list(reader)


def _read_phenotype(
    path: Path,
    delimiter: str,
    sample_column: str,
    donor_column: str | None,
) -> tuple[list[dict[str, str]], list[str], list[str]]:
    header, rows = _read_table(path, delimiter)
    if sample_column not in header:
        raise ValueError(f"phenotype table {path} lacks {sample_column!r}")
    if donor_column and donor_column not in header:
        raise ValueError(f"phenotype table {path} lacks {donor_column!r}")
    sample_ids = [(row.get(sample_column) or "").strip() for row in rows]
    if not rows or any(not sample for sample in sample_ids):
        raise ValueError(f"empty phenotype rows or blank sample IDs in {path}")
    if len(sample_ids) != len(set(sample_ids)):
        raise ValueError(f"duplicate sample IDs in {path}")
    donors: list[str] = []
    if donor_column:
        donors = [(row.get(donor_column) or "").strip() for row in rows]
        if any(not donor for donor in donors):
            raise ValueError(f"blank donor IDs in {path}")
    return rows, sample_ids, donors


def _read_cell_id_file(path: Path, delimiter: str) -> list[str]:
    header, rows = _read_table(path, delimiter)
    id_column = "cell_id"
    if header:
        for candidate in ("cell_id", "cell", "barcode"):
            matches = [column for column in header if column.lower() == candidate]
            if matches:
                id_column = matches[0]
                break
        if id_column not in header:
            id_column = header[0]
    ids = [(row.get(id_column) or "").strip() for row in rows]
    ids = [value for value in ids if value]
    if not ids or len(ids) != len(set(ids)):
        raise ValueError(f"cell-ID file is empty or has duplicates: {path}")
    return ids


def _numeric(values: list[str], label: str) -> list[float]:
    result: list[float] = []
    for index, value in enumerate(values, start=2):
        text = str(value).strip()
        try:
            number = float(text)
        except ValueError as exc:
            raise ValueError(f"non-numeric {label} at row {index}: {text!r}") from exc
        if not math.isfinite(number):
            raise ValueError(f"non-finite {label} at row {index}")
        result.append(number)
    return result


def _check_outcome_columns(
    outcome: dict[str, Any], rows: list[dict[str, str]], role: str
) -> list[str]:
    errors: list[str] = []
    family = str(outcome.get("family", "")).lower()
    if family not in {"gaussian", "binomial", "cox"}:
        return ["outcome.family must be gaussian, binomial, or cox"]
    if family in {"gaussian", "binomial"}:
        columns = [str(outcome.get("variable") or "")]
    else:
        columns = [str(outcome.get("time") or ""), str(outcome.get("status") or "")]
    if any(not column for column in columns):
        return [f"missing outcome columns for family {family!r}"]
    for column in columns:
        if column not in rows[0]:
            errors.append(f"{role} phenotype lacks outcome column {column!r}")
    if errors:
        return errors
    if family == "cox":
        try:
            times = _numeric([row.get(columns[0], "") for row in rows], "time")
            statuses = _numeric([row.get(columns[1], "") for row in rows], "status")
        except ValueError as exc:
            return [f"{role}: {exc}"]
        if any(value < 0 for value in times):
            errors.append(f"{role}: survival time cannot be negative")
        if any(value not in {0.0, 1.0} for value in statuses):
            errors.append(f"{role}: survival status must be encoded 0/1")
        if sum(statuses) < 2:
            errors.append(f"{role}: at least two survival events are required")
    elif family == "gaussian":
        try:
            values = _numeric(
                [row.get(columns[0], "") for row in rows], "gaussian outcome"
            )
        except ValueError as exc:
            return [f"{role}: {exc}"]
        if len(set(values)) < 2:
            errors.append(f"{role}: gaussian outcome is constant")
    else:
        raw = [str(row.get(columns[0], "")).strip() for row in rows]
        classes = set(raw)
        if len(classes) != 2:
            errors.append(f"{role}: binomial outcome must have exactly two classes")
        positive = outcome.get("positive_value")
        if positive is None:
            errors.append("outcome.positive_value is required for binomial analysis")
        else:
            found = str(positive) in classes
            if not found:
                try:
                    positive_number = float(positive)
                    found = positive_number in {float(value) for value in classes}
                except (TypeError, ValueError):
                    found = False
            if not found:
                errors.append(f"{role}: positive_value is absent from the outcome")
    return errors


def _fraction_columns(header: list[str]) -> list[str]:
    quality = {
        "correlation",
        "rmse",
        "p-value",
        "p_value",
        "pvalue",
        "absolute_score",
        "absolute score",
        "class",
    }
    return [
        column
        for column in header
        if column != "sample_id" and column.strip().lower() not in quality
    ]


def _fraction_check(
    path: Path,
    expected_samples: list[str],
    delimiter: str,
    label: str,
    output_mode: str,
) -> list[str]:
    if not path.exists():
        return [f"{label} does not exist: {path}"]
    header, rows = _read_table(path, delimiter)
    errors: list[str] = []
    if not header or header[0] != "sample_id":
        return [f"{label} must have a first column named sample_id"]
    columns = _fraction_columns(header)
    if not columns:
        return [f"{label} contains no state/score columns"]
    sample_ids = [(row.get("sample_id") or "").strip() for row in rows]
    if set(sample_ids) != set(expected_samples) or len(rows) != len(expected_samples):
        errors.append(f"{label} sample IDs differ from the declared cohort")
    for row_number, row in enumerate(rows, start=2):
        values: list[float] = []
        for column in columns:
            try:
                value = float((row.get(column) or "").strip())
            except ValueError:
                errors.append(f"{label}: non-numeric {column!r} at row {row_number}")
                break
            if not math.isfinite(value) or value < -1e-8:
                errors.append(f"{label}: invalid {column!r} at row {row_number}")
                break
            values.append(value)
        if values and output_mode in {"relative", "relative_fraction", "posterior_fraction"}:
            if abs(sum(values) - 1.0) > 0.05:
                errors.append(
                    f"{label}: relative rows must sum to ~1; row {row_number} sums {sum(values):.4f}"
                )
    return errors


def _resolve_inputs(manifest: dict[str, Any], base: Path) -> dict[str, Path]:
    paths: dict[str, Path] = {}
    single = _get(manifest, "inputs.single_cell_rds", None)
    if single:
        paths["single_cell_rds"] = _resolve(base, single)
    for key in ("scissor_bulk", "scissor_phenotype", "external_bulk", "external_phenotype"):
        value = _get(manifest, f"tables.{key}", None)
        if value:
            paths[key] = _resolve(base, value)
    cell_ids = _get(manifest, "cells.discovery_cell_ids_path", None)
    if cell_ids:
        paths["discovery_cell_ids"] = _resolve(base, cell_ids)
    representative = _get(
        manifest, "scissor.representative_sample_path", None
    )
    if representative:
        paths["scissor_representative_samples"] = _resolve(base, representative)
    custom_cv = _get(manifest, "scissor.custom_grouped_cv_script", None)
    if custom_cv:
        paths["scissor_custom_grouped_cv_script"] = _resolve(base, custom_cv)
    method = str(_get(manifest, "deconvolution.method", "")).lower()
    for key in ("signature_matrix_path", "signature_definition_path"):
        value = _get(manifest, f"deconvolution.{key}", None)
        if value:
            paths[key] = _resolve(base, value)
    if method == "cibersortx":
        for key, path_key in (
            ("cibersortx_scissor_training", "deconvolution.cibersortx.discovery_input"),
            ("cibersortx_external_validation", "deconvolution.cibersortx.external_input"),
        ):
            value = _get(manifest, path_key, None)
            if value:
                paths[key] = _resolve(base, value)
    figure_plan = _get(manifest, "figures.plan_path", None)
    if figure_plan:
        paths["figure_plan"] = _resolve(base, figure_plan)
    return paths


def validate_manifest(manifest_path: Path, check_files: bool = True) -> dict[str, Any]:
    manifest_path = manifest_path.resolve()
    errors: list[str] = []
    warnings: list[str] = []
    if not manifest_path.exists():
        return {"ok": False, "errors": [f"manifest not found: {manifest_path}"], "warnings": []}
    try:
        manifest = json.loads(manifest_path.read_text(encoding="utf-8-sig"))
    except (OSError, json.JSONDecodeError) as exc:
        return {"ok": False, "errors": [f"cannot parse manifest: {exc}"], "warnings": []}
    if not isinstance(manifest, dict):
        return {"ok": False, "errors": ["manifest root must be an object"], "warnings": []}
    base = manifest_path.parent
    if manifest.get("schema_version") != SCHEMA_VERSION:
        errors.append(f"schema_version must be {SCHEMA_VERSION!r}")
    analysis_id = str(manifest.get("analysis_id", ""))
    if not re.fullmatch(r"[A-Za-z0-9._-]+", analysis_id):
        errors.append("analysis_id must contain only letters, digits, dot, underscore, or hyphen")
    if analysis_id.startswith("replace-"):
        errors.append("analysis_id still contains the template placeholder")
    if not isinstance(manifest.get("seed"), int):
        errors.append("seed must be an integer")
    project = manifest.get("project", {})
    if not isinstance(project, dict):
        errors.append("project must be an object")
    else:
        for key in ("organism", "tissue_or_compartment", "assay"):
            value = str(project.get(key) or "")
            if not value or value.startswith("replace_"):
                errors.append(f"project.{key} is unresolved")
    try:
        output_dir = _resolve(base, _get(manifest, "output_dir"))
        paths = _resolve_inputs(manifest, base)
    except (KeyError, TypeError, ValueError) as exc:
        return {"ok": False, "errors": errors + [str(exc)], "warnings": []}

    workflow = manifest.get("workflow", {})
    if not isinstance(workflow, dict):
        errors.append("workflow must be an object")
        workflow = {}
    bool_keys = (
        "run_scissors",
        "run_discovery_lodo",
        "run_scissor",
        "run_integration",
        "run_deconvolution",
        "run_lodo_benchmark",
        "run_deconvolution_lodo",
        "run_external_validation",
    )
    for key in bool_keys:
        if not isinstance(workflow.get(key), bool):
            errors.append(f"workflow.{key} must be boolean")
    if not workflow.get("run_scissors") and not workflow.get("run_scissor"):
        errors.append("enable at least one of SCISSORS or Scissor")
    mode = str(workflow.get("scissor_reference_mode", ""))
    if mode not in {"source_object", "scissors_object"}:
        errors.append("workflow.scissor_reference_mode must be source_object or scissors_object")
    if workflow.get("run_scissor") and mode == "scissors_object" and not workflow.get("run_scissors"):
        errors.append("scissors_object mode requires run_scissors=true")
    if workflow.get("run_integration") and not (
        workflow.get("run_scissors") and workflow.get("run_scissor")
    ):
        errors.append("integration requires both SCISSORS and Scissor")
    if workflow.get("run_deconvolution") and not workflow.get("run_scissors"):
        errors.append("deconvolution requires SCISSORS-derived states")
    if workflow.get("run_lodo_benchmark") and not workflow.get("run_deconvolution"):
        errors.append("LODO benchmark requires deconvolution")
    if workflow.get("run_lodo_benchmark") and workflow.get("run_deconvolution_lodo"):
        errors.append(
            "run_lodo_benchmark is a legacy alias; do not enable it together with "
            "run_deconvolution_lodo"
        )
    if workflow.get("run_discovery_lodo") and not workflow.get("run_scissors"):
        errors.append("discovery LODO requires run_scissors=true")
    if workflow.get("run_deconvolution_lodo") and not workflow.get("run_deconvolution"):
        errors.append("deconvolution LODO requires run_deconvolution=true")
    if workflow.get("run_external_validation") and not workflow.get("run_deconvolution"):
        errors.append("external validation requires deconvolution")

    source_lock = manifest.get("source_lock")
    if not isinstance(source_lock, dict):
        errors.append("source_lock must be an object")
    else:
        expected_locks = json.loads(
            (ASSET_DIR / "source_lock.json").read_text(encoding="utf-8")
        )
        expected_commits = {
            "scissors": expected_locks["scissors"]["audited_commit"],
            "scissor": expected_locks["scissor"]["audited_commit"],
            "bayesprism": expected_locks["bayesprism"]["audited_commit"],
        }
        enabled_locks = []
        if workflow.get("run_scissors"):
            enabled_locks.append("scissors")
        if workflow.get("run_scissor"):
            enabled_locks.append("scissor")
        if workflow.get("run_deconvolution") and str(
            _get(manifest, "deconvolution.method", "")
        ).lower() == "bayesprism":
            enabled_locks.append("bayesprism")
        for component in enabled_locks:
            observed = str(source_lock.get(component, "")).lower()
            expected = expected_commits[component].lower()
            if observed != expected:
                errors.append(
                    f"source_lock.{component} must equal audited commit {expected}"
                )
        if source_lock.get("require_exact_commits") is not True:
            errors.append("source_lock.require_exact_commits must be true")
        if source_lock.get("drift_reviewed") not in {None, False}:
            errors.append(
                "source drift cannot be pre-approved in the manifest; create a new audited source lock"
            )

    required_input_keys = ["single_cell_rds"]
    if workflow.get("run_scissor") or workflow.get("run_deconvolution"):
        required_input_keys.append("scissor_bulk")
    if workflow.get("run_scissor"):
        required_input_keys.append("scissor_phenotype")
    if workflow.get("run_external_validation"):
        required_input_keys.extend(["external_bulk", "external_phenotype"])
    for key in required_input_keys:
        if key not in paths:
            errors.append(f"missing required input path: {key}")
    if check_files:
        for key in required_input_keys:
            if key in paths and not paths[key].exists():
                errors.append(f"{key} does not exist: {paths[key]}")
        if "discovery_cell_ids" in paths and not paths["discovery_cell_ids"].exists():
            errors.append(f"discovery_cell_ids does not exist: {paths['discovery_cell_ids']}")
        for key in (
            "signature_matrix_path",
            "signature_definition_path",
            "figure_plan",
            "scissor_representative_samples",
            "scissor_custom_grouped_cv_script",
        ):
            if key in paths and not paths[key].exists():
                errors.append(f"{key} does not exist: {paths[key]}")

    if not check_files:
        return {
            "ok": not errors,
            "errors": errors,
            "warnings": warnings,
            "manifest": str(manifest_path),
            "output_dir": str(output_dir),
        }
    if errors:
        return {
            "ok": False,
            "errors": errors,
            "warnings": warnings,
            "manifest": str(manifest_path),
            "output_dir": str(output_dir),
        }

    delimiter_setting = _get(manifest, "tables.delimiter", "auto")
    orientation = str(_get(manifest, "tables.bulk_orientation", "")).lower()
    sample_column = str(_get(manifest, "tables.sample_id_column", "sample_id"))
    donor_value = _get(
        manifest,
        "scissor.donor_id_column",
        _get(manifest, "tables.donor_id_column", None),
    )
    donor_column = str(donor_value) if donor_value else None
    training_samples: list[str] = []
    training_genes: list[str] = []
    external_samples: list[str] = []
    external_genes: list[str] = []
    training_rows: list[dict[str, str]] = []
    external_rows: list[dict[str, str]] = []
    training_donors: list[str] = []
    external_donors: list[str] = []
    if workflow.get("run_scissor") or workflow.get("run_deconvolution"):
        try:
            training_samples, training_genes = _read_bulk_summary(
                paths["scissor_bulk"],
                orientation,
                _delimiter(paths["scissor_bulk"], delimiter_setting),
            )
        except ValueError as exc:
            errors.append(f"Scissor training bulk: {exc}")
    if workflow.get("run_scissor"):
        try:
            training_rows, phenotype_ids, training_donors = _read_phenotype(
                paths["scissor_phenotype"],
                _delimiter(paths["scissor_phenotype"], delimiter_setting),
                sample_column,
                donor_column,
            )
            if phenotype_ids != training_samples:
                errors.append("Scissor bulk columns and phenotype sample IDs/order differ")
        except ValueError as exc:
            errors.append(f"Scissor training phenotype: {exc}")
        scissor_cv = manifest.get("scissor", {})
        cv_policy = str(scissor_cv.get("cv_policy", "require_unique_donors"))
        repeated_donors = sorted(
            donor for donor, count in Counter(training_donors).items() if count > 1
        )
        if repeated_donors:
            allow_exploratory = scissor_cv.get(
                "allow_exploratory_sample_cv", False
            ) is True
            if cv_policy == "require_unique_donors":
                if not allow_exploratory:
                    errors.append(
                        "Scissor training phenotype has repeated donor IDs; "
                        "official lambda tuning and reliability.test() use "
                        "sample-level folds"
                    )
                else:
                    warnings.append(
                        "Scissor sample-level CV is explicitly exploratory; "
                        "results are not donor-independent"
                    )
            elif cv_policy == "one_representative_sample_per_donor":
                representative_path = paths.get("scissor_representative_samples")
                if not representative_path:
                    errors.append(
                        "one_representative_sample_per_donor requires "
                        "scissor.representative_sample_path"
                    )
                else:
                    try:
                        selected_header, selected_rows = _read_table(
                            representative_path, "," if representative_path.suffix.lower() == ".csv" else "\t"
                        )
                        selected_column = (
                            scissor_cv.get("representative_sample_id_column")
                            or "sample_id"
                        )
                        if selected_column not in selected_header:
                            if not selected_header:
                                raise ValueError("representative sample file has no header")
                            selected_column = selected_header[0]
                        selected_samples = [
                            (row.get(selected_column) or "").strip()
                            for row in selected_rows
                        ]
                        if not selected_samples or any(not value for value in selected_samples):
                            errors.append("representative sample file has blank sample IDs")
                        if any(value not in training_samples for value in selected_samples):
                            errors.append(
                                "representative sample file contains samples absent from Scissor bulk"
                            )
                        selected_donors = [
                            training_donors[training_samples.index(sample)]
                            for sample in selected_samples
                            if sample in training_samples and training_donors
                        ]
                        duplicate_selected = sorted(
                            donor
                            for donor, count in Counter(selected_donors).items()
                            if count > 1
                        )
                        if duplicate_selected:
                            errors.append(
                                "representative sample selection still has repeated donors: "
                                + ", ".join(duplicate_selected[:10])
                            )
                    except (OSError, ValueError) as exc:
                        errors.append(f"representative sample audit failed: {exc}")
            elif cv_policy == "custom_grouped_cv_supplement":
                if "scissor_custom_grouped_cv_script" not in paths:
                    errors.append(
                        "custom_grouped_cv_supplement requires "
                        "scissor.custom_grouped_cv_script"
                    )
                else:
                    warnings.append(
                        "Official Scissor lambda tuning/reliability remain sample-level; "
                        "custom grouped-CV is a separately labelled supplement"
                    )
            else:
                errors.append(
                    "scissor.cv_policy must be require_unique_donors, "
                    "one_representative_sample_per_donor, or custom_grouped_cv_supplement"
                )
    if workflow.get("run_external_validation"):
        try:
            external_samples, external_genes = _read_bulk_summary(
                paths["external_bulk"],
                orientation,
                _delimiter(paths["external_bulk"], delimiter_setting),
            )
            external_rows, external_ids, external_donors = _read_phenotype(
                paths["external_phenotype"],
                _delimiter(paths["external_phenotype"], delimiter_setting),
                sample_column,
                donor_column,
            )
            if external_ids != external_samples:
                errors.append("external bulk columns and phenotype sample IDs/order differ")
        except ValueError as exc:
            errors.append(f"external validation data: {exc}")
        validation_design = str(manifest.get("split", {}).get("validation_design", ""))
        if validation_design not in {
            "independent_donors",
            "independent_samples",
            "external_cohort",
        }:
            errors.append(
                "split.validation_design must be independent_donors, independent_samples, or external_cohort"
            )
        if set(training_samples) & set(external_samples):
            overlap = sorted(set(training_samples) & set(external_samples))
            errors.append(f"training/external sample IDs overlap: {', '.join(overlap[:10])}")
        if donor_column:
            if set(training_donors) & set(external_donors):
                overlap = sorted(set(training_donors) & set(external_donors))
                errors.append(f"training/external donor IDs overlap: {', '.join(overlap[:10])}")
        elif validation_design == "independent_donors":
            errors.append("independent_donors requires tables.donor_id_column")
        if training_genes and len(set(training_genes) & set(external_genes)) < 100:
            errors.append("fewer than 100 gene IDs overlap training and external bulk")

    cells = manifest.get("cells", {})
    sc_cell_donors: list[str] = []
    if not isinstance(cells, dict):
        errors.append("cells must be an object")
        cells = {}
    reference_scope = str(cells.get("reference_scope", "discovery_only"))
    if reference_scope not in {"discovery_only", "external_outcome_blind"}:
        errors.append("cells.reference_scope must be discovery_only or external_outcome_blind")
    if reference_scope == "external_outcome_blind":
        if not str(cells.get("scope_rationale") or "").strip():
            errors.append("external_outcome_blind reference requires cells.scope_rationale")
    else:
        donor_values = cells.get("discovery_donor_ids", [])
        if not isinstance(donor_values, list):
            errors.append("cells.discovery_donor_ids must be a list")
            donor_values = []
        sc_cell_donors = [str(value).strip() for value in donor_values if str(value).strip()]
        cell_id_path = cells.get("discovery_cell_ids_path")
        if not sc_cell_donors and not cell_id_path:
            errors.append(
                "discovery_only reference requires discovery_donor_ids or discovery_cell_ids_path"
            )
        if cell_id_path and "discovery_cell_ids" in paths:
            try:
                _read_cell_id_file(
                    paths["discovery_cell_ids"],
                    _delimiter(paths["discovery_cell_ids"], delimiter_setting),
                )
            except ValueError as exc:
                errors.append(str(exc))
        if sc_cell_donors:
            if not str(cells.get("donor_id_column") or ""):
                errors.append("cells.donor_id_column is required with discovery_donor_ids")
            leaked = sorted(set(sc_cell_donors) & set(external_donors))
            if leaked:
                errors.append(
                    "single-cell discovery donors overlap external validation donors: "
                    + ", ".join(leaked[:10])
                )
    if workflow.get("run_scissors") and not str(cells.get("donor_id_column") or ""):
        errors.append("SCISSORS state-donor reporting requires cells.donor_id_column")
    if workflow.get("run_integration") and not str(cells.get("donor_id_column") or ""):
        errors.append("integration requires cells.donor_id_column")

    outcome = manifest.get("outcome", {})
    if not isinstance(outcome, dict):
        errors.append("outcome must be an object")
    else:
        if training_rows:
            errors.extend(_check_outcome_columns(outcome, training_rows, "Scissor training"))
        if external_rows:
            errors.extend(_check_outcome_columns(outcome, external_rows, "external validation"))

    leakage = manifest.get("leakage", {})
    allowed_scopes = {
        "preprocessing_fit_on": {"discovery", "external_outcome_blind"},
        "scissors_data_scope": {"discovery_outcome_blind", "external_outcome_blind"},
        "scissor_hyperparameter_scope": {"discovery"},
        "deconvolution_signature_source": {"discovery", "external_outcome_blind"},
    }
    for key, allowed in allowed_scopes.items():
        if str(leakage.get(key, "")) not in allowed:
            errors.append(f"leakage.{key} must be one of {sorted(allowed)}")
    if leakage.get("validation_outcomes_used_in_discovery") is not False:
        errors.append("leakage.validation_outcomes_used_in_discovery must be false")
    if leakage.get("frozen_before_validation") is not True:
        errors.append("leakage.frozen_before_validation must be true")

    scissors = manifest.get("scissors", {})
    if workflow.get("run_scissors"):
        cutoff = scissors.get("cutoff_score", 0.25)
        if not isinstance(cutoff, (int, float)) or not 0 <= cutoff <= 1:
            errors.append("scissors.cutoff_score must be between 0 and 1")
        for key in ("k_vals", "resolution_vals"):
            values = scissors.get(key)
            if not isinstance(values, list) or not values or any(
                not isinstance(value, (int, float)) or value <= 0 for value in values
            ):
                errors.append(f"scissors.{key} must be a positive numeric list")
        stability = scissors.get("stability", {})
        if stability.get("enabled"):
            seeds = stability.get("seeds")
            if not isinstance(seeds, list) or not seeds or any(
                not isinstance(value, int) for value in seeds
            ):
                errors.append("scissors.stability.seeds must be a non-empty integer list")
            else:
                baseline_seed = scissors.get("random_seed")
                if all(value == baseline_seed for value in seeds):
                    errors.append(
                        "SCISSORS stability requires at least one seed different "
                        "from random_seed"
                    )
            for key in (
                "min_median_pairwise_ari",
                "min_state_jaccard",
                "min_fraction_states_passing_jaccard",
            ):
                value = stability.get(key)
                if value is not None and (
                    not isinstance(value, (int, float)) or not 0 <= value <= 1
                ):
                    errors.append(f"scissors.stability.{key} must be between 0 and 1")
            variants = stability.get("parameter_variants", [])
            if not isinstance(variants, list):
                errors.append("scissors.stability.parameter_variants must be a list")
            else:
                for index, variant in enumerate(variants):
                    if not isinstance(variant, dict):
                        errors.append(
                            f"scissors.stability.parameter_variants[{index}] must be an object"
                        )
                        continue
                    for key in ("k_vals", "resolution_vals"):
                        values = variant.get(key)
                        if not isinstance(values, list) or not values or any(
                            not isinstance(value, (int, float)) or value <= 0
                            for value in values
                        ):
                            errors.append(
                                "scissors.stability.parameter_variants"
                                f"[{index}].{key} must be a positive numeric list"
                            )
        grid_audit_enabled = scissors.get("grid_audit_enabled")
        if grid_audit_enabled is not True:
            errors.append("scissors.grid_audit_enabled must be true for v5.2")
        if scissors.get("grid_audit_mode") not in {
            "official_rerun",
            "instrumented_patch",
        }:
            errors.append("scissors.grid_audit_mode is invalid")
        discovery_lodo = scissors.get("discovery_lodo", {})
        if not isinstance(discovery_lodo, dict):
            errors.append("scissors.discovery_lodo must be an object")
        elif workflow.get("run_discovery_lodo"):
            if discovery_lodo.get("enabled") is not True:
                errors.append(
                    "workflow.run_discovery_lodo requires scissors.discovery_lodo.enabled=true"
                )
            if not isinstance(discovery_lodo.get("min_folds_with_state"), int) or discovery_lodo.get(
                "min_folds_with_state", 0
            ) < 1:
                errors.append(
                    "scissors.discovery_lodo.min_folds_with_state must be a positive integer"
                )
            if (
                not isinstance(
                    discovery_lodo.get("min_median_signature_jaccard"), (int, float)
                )
                or not 0
                <= discovery_lodo.get("min_median_signature_jaccard", -1)
                <= 1
            ):
                errors.append(
                    "scissors.discovery_lodo.min_median_signature_jaccard must be in [0, 1]"
                )
            lodo_mode = str(discovery_lodo.get("lodo_mode", "conditional")).lower()
            if lodo_mode not in {"conditional", "full_pipeline"}:
                errors.append("scissors.discovery_lodo.lodo_mode is invalid")
            if lodo_mode == "full_pipeline":
                errors.append(
                    "full_pipeline discovery LODO is not implemented; use conditional"
                )
            for key in ("min_effective_markers_per_state", "min_top2_margin"):
                value = discovery_lodo.get(key)
                if value is not None and (
                    not isinstance(value, (int, float)) or value < 0
                ):
                    errors.append(
                        f"scissors.discovery_lodo.{key} must be nonnegative"
                    )
        stability = scissors.get("stability", {})
        if stability.get("enabled"):
            value = stability.get("min_run_fraction_states_passing_jaccard", 0.8)
            if not isinstance(value, (int, float)) or not 0 <= value <= 1:
                errors.append(
                    "scissors.stability.min_run_fraction_states_passing_jaccard "
                    "must be in [0, 1]"
                )
        signature_rule = scissors.get("signature_rule", {})
        if not isinstance(signature_rule, dict):
            errors.append("scissors.signature_rule must be an object")
        else:
            for key in ("marker_fdr_max", "marker_log2fc_min"):
                value = signature_rule.get(key)
                if value is not None and (
                    not isinstance(value, (int, float)) or value < 0
                ):
                    errors.append(f"scissors.signature_rule.{key} must be nonnegative")
            for key in ("min_donors_supporting", "min_cells_per_donor_arm"):
                value = signature_rule.get(key)
                if value is not None and (
                    not isinstance(value, int) or value < 0
                ):
                    errors.append(f"scissors.signature_rule.{key} must be nonnegative integer")
            if signature_rule.get("require_donor_support") is not None and not isinstance(
                signature_rule.get("require_donor_support"), bool
            ):
                errors.append("scissors.signature_rule.require_donor_support must be boolean")

    scissor = manifest.get("scissor", {})
    if workflow.get("run_scissors") and not workflow.get("run_scissor"):
        compatibility = scissor.get("compatibility", {})
        if not isinstance(compatibility, dict):
            errors.append("scissor.compatibility must be an object")
        elif any(
            key not in compatibility
            for key in (
                "normalize_method",
                "scale_factor",
                "hvg_selection_method",
                "n_hvg",
                "pca_npcs",
                "neighbor_dims",
            )
        ):
            errors.append(
                "scissor.compatibility fields are required when run_scissors=true"
            )
    if workflow.get("run_scissor"):
        tables = manifest.get("tables", {})
        bulk_scale = str(tables.get("bulk_expression_scale", "") or "").lower()
        allowed_bulk_scales = {
            "raw_counts",
            "counts_per_million",
            "normalized_linear",
            "log_expression",
            "unknown",
        }
        if bulk_scale not in allowed_bulk_scales or bulk_scale == "unknown":
            errors.append(
                "tables.bulk_expression_scale must be a declared, non-unknown scale"
            )
        if bulk_scale == "raw_counts" and tables.get("allow_raw_bulk_counts") is not True:
            errors.append(
                "raw bulk counts are blocked unless tables.allow_raw_bulk_counts=true"
            )
        for key in (
            "bulk_normalization_method",
            "bulk_platform",
            "tissue_compartment",
        ):
            if not str(tables.get(key, "") or "").strip():
                errors.append(f"tables.{key} is required for Scissor")
        alpha = scissor.get("alpha")
        if alpha is not None and (
            not isinstance(alpha, list)
            or not alpha
            or any(not isinstance(value, (int, float)) or not 0 <= value <= 1 for value in alpha)
        ):
            errors.append("scissor.alpha must be null or a list in [0, 1]")
        selected_cutoff = scissor.get("cutoff", 0.2)
        if not isinstance(selected_cutoff, (int, float)) or not 0 < selected_cutoff <= 0.5:
            errors.append("scissor.cutoff must be in (0, 0.5]")
        if scissor.get("network_alignment") != "barcode_strict":
            errors.append("scissor.network_alignment must be barcode_strict")
        if not isinstance(scissor.get("run_reliability_test"), bool):
            errors.append("scissor.run_reliability_test must be boolean")
        cv_policy = str(scissor.get("cv_policy", ""))
        if cv_policy not in {
            "require_unique_donors",
            "one_representative_sample_per_donor",
            "custom_grouped_cv_supplement",
        }:
            errors.append("scissor.cv_policy is invalid")
        if not isinstance(scissor.get("run_evaluate_cell"), bool):
            errors.append("scissor.run_evaluate_cell must be boolean")
        if not isinstance(scissor.get("run_grouped_cv_audit", False), bool):
            errors.append("scissor.run_grouped_cv_audit must be boolean")
        if scissor.get("run_grouped_cv_audit"):
            if not isinstance(scissor.get("grouped_cv_folds"), int) or scissor.get(
                "grouped_cv_folds", 1
            ) < 2:
                errors.append("scissor.grouped_cv_folds must be >= 2")
        if scissor.get("run_evaluate_cell"):
            if not isinstance(scissor.get("evaluate_cell_bootstrap_n"), int) or scissor.get(
                "evaluate_cell_bootstrap_n", 0
            ) < 1:
                errors.append("scissor.evaluate_cell_bootstrap_n must be a positive integer")
            fdr_cutoff = scissor.get("evaluate_cell_fdr_cutoff")
            if (
                not isinstance(fdr_cutoff, (int, float))
                or isinstance(fdr_cutoff, bool)
                or not 0 < fdr_cutoff < 1
            ):
                errors.append("scissor.evaluate_cell_fdr_cutoff must be in (0, 1)")
        if not isinstance(scissor.get("allow_exploratory_sample_cv", False), bool):
            errors.append("scissor.allow_exploratory_sample_cv must be boolean")
        compatibility = scissor.get("compatibility", {})
        if not isinstance(compatibility, dict):
            errors.append("scissor.compatibility must be an object")
        else:
            required_compat = (
                "normalize_method",
                "scale_factor",
                "hvg_selection_method",
                "n_hvg",
                "pca_npcs",
                "neighbor_dims",
            )
            for key in required_compat:
                if key not in compatibility:
                    errors.append(f"scissor.compatibility.{key} is required")
            if compatibility.get("normalize_method") not in {
                "LogNormalize",
                "CLR",
                "RC",
            }:
                errors.append("scissor.compatibility.normalize_method is invalid")
            if compatibility.get("hvg_selection_method") not in {
                "vst",
                "mean.var.plot",
                "dispersion",
            }:
                errors.append("scissor.compatibility.hvg_selection_method is invalid")
            if not isinstance(compatibility.get("scale_factor"), (int, float)) or compatibility.get(
                "scale_factor"
            ) <= 0:
                errors.append("scissor.compatibility.scale_factor must be > 0")
            if not isinstance(compatibility.get("n_hvg"), int) or compatibility.get(
                "n_hvg"
            ) < 1:
                errors.append("scissor.compatibility.n_hvg must be a positive integer")
            for key in ("pca_npcs", "neighbor_dims"):
                value = compatibility.get(key)
                if value != "auto" and (
                    not isinstance(value, int) or value < 2
                ):
                    errors.append(
                        f"scissor.compatibility.{key} must be auto or an integer >= 2"
                    )

    integration = manifest.get("integration", {})
    if workflow.get("run_integration"):
        if integration.get("enabled") is not True:
            errors.append("integration.enabled must be true when workflow.run_integration is true")
        donor_test = integration.get("donor_test", {})
        if donor_test.get("enabled"):
            if donor_test.get("outcome_family") not in {"binomial", "gaussian", "cox"}:
                errors.append("integration.donor_test.outcome_family is invalid")
            min_donors = donor_test.get("min_donors_per_group", 3)
            if not isinstance(min_donors, int) or min_donors < 2:
                errors.append("integration.donor_test.min_donors_per_group must be >= 2")

    deconv = manifest.get("deconvolution", {})
    method = str(deconv.get("method", "")).lower()
    if workflow.get("run_deconvolution"):
        if method not in {"bayesprism", "cibersortx"}:
            errors.append("deconvolution.method must be bayesprism or cibersortx")
        if deconv.get("signature_frozen") is not True:
            errors.append("deconvolution.signature_frozen must be true")
        output_mode = str(deconv.get("output_mode", ""))
        if output_mode not in {"posterior_fraction", "relative_fraction", "absolute_score"}:
            errors.append("deconvolution.output_mode is invalid")
        if method == "bayesprism" and output_mode != "posterior_fraction":
            errors.append("BayesPrism output_mode must be posterior_fraction")
        if method == "bayesprism":
            allowed_bayes_scales = {
                "raw_counts",
                "linear_nonnegative",
                "log_expression",
                "normalized_microarray",
                "unknown",
            }
            for scale_key in ("reference_scale", "mixture_scale"):
                if deconv.get(scale_key) not in allowed_bayes_scales:
                    errors.append(f"deconvolution.{scale_key} is invalid")
            if deconv.get("reference_scale") in {
                "log_expression",
                "normalized_microarray",
                "unknown",
            } or deconv.get("mixture_scale") in {
                "log_expression",
                "normalized_microarray",
                "unknown",
            }:
                errors.append(
                    "BayesPrism blocks log-expression, normalized-microarray, "
                    "and unknown input scales; no automatic back-transform is allowed"
                )
            if deconv.get("reference_scale") != "raw_counts" or deconv.get(
                "mixture_scale"
            ) != "raw_counts":
                errors.append(
                    "v5.2 BayesPrism adapter supports only raw_counts reference "
                    "and mixture in count.matrix mode; GEP/linear mode is not implemented"
                )
        if method == "cibersortx" and output_mode == "posterior_fraction":
            errors.append("CIBERSORTx output_mode must be relative_fraction or absolute_score")
        fraction_level = deconv.get("fraction_level", "state_first")
        if fraction_level not in {"state_first", "type_final"}:
            errors.append("deconvolution.fraction_level is invalid")
        if method == "cibersortx" and fraction_level != "state_first":
            errors.append("CIBERSORTx import must use fraction_level=state_first")
        lodo = deconv.get("lodo", {})
        if workflow.get("run_deconvolution_lodo") or workflow.get("run_lodo_benchmark"):
            if lodo.get("enabled") is not True:
                errors.append(
                    "deconvolution LODO requires deconvolution.lodo.enabled=true"
                )
            if method == "cibersortx":
                errors.append(
                    "CIBERSORTx LODO simulation cannot be executed by this skill; "
                    "run it externally or disable deconvolution LODO"
                )
            if not str(cells.get("donor_id_column") or ""):
                errors.append("LODO benchmark requires cells.donor_id_column")
            if not isinstance(lodo.get("mixtures_per_donor"), int) or lodo.get(
                "mixtures_per_donor", 0
            ) < 1:
                errors.append("deconvolution.lodo.mixtures_per_donor must be positive")
            if not isinstance(lodo.get("mixture_cells"), int) or lodo.get(
                "mixture_cells", 0
            ) < 10:
                errors.append("deconvolution.lodo.mixture_cells must be >= 10")
            min_pearson = lodo.get("min_median_pearson", 0.8)
            if not isinstance(min_pearson, (int, float)) or not -1 <= min_pearson <= 1:
                errors.append("deconvolution.lodo.min_median_pearson must be in [-1, 1]")
            max_rmse = lodo.get("max_median_rmse", 0.1)
            if not isinstance(max_rmse, (int, float)) or max_rmse < 0:
                errors.append("deconvolution.lodo.max_median_rmse must be nonnegative")
            for key in (
                "min_donor_included_fraction",
                "min_state_evaluated_fraction",
            ):
                value = lodo.get(key, 0.8)
                if not isinstance(value, (int, float)) or not 0 <= value <= 1:
                    errors.append(
                        f"deconvolution.lodo.{key} must be in [0, 1]"
                    )
        if method == "cibersortx":
            import_keys = ["cibersortx_scissor_training"]
            if workflow.get("run_external_validation"):
                import_keys.append("cibersortx_external_validation")
            for key in import_keys:
                if key not in paths:
                    errors.append(f"CIBERSORTx requires {key}")
            if "cibersortx_scissor_training" in paths:
                errors.extend(
                    _fraction_check(
                        paths["cibersortx_scissor_training"],
                        training_samples,
                        _delimiter(paths["cibersortx_scissor_training"], delimiter_setting),
                        "CIBERSORTx Scissor-training output",
                        output_mode,
                    )
                )
            if "cibersortx_external_validation" in paths:
                errors.extend(
                    _fraction_check(
                        paths["cibersortx_external_validation"],
                        external_samples,
                        _delimiter(paths["cibersortx_external_validation"], delimiter_setting),
                        "CIBERSORTx external-validation output",
                        output_mode,
                    )
                )
    validation = manifest.get("validation", {})
    transform = validation.get("transform", "none")
    if transform not in {"none", "clr", "logit", "log"}:
        errors.append("validation.transform must be none, clr, logit, or log")
    if workflow.get("run_external_validation") and deconv.get("output_mode") == "absolute_score":
        if transform not in {"none", "log"}:
            errors.append("absolute scores require validation.transform none or log")
    if validation.get("analysis_unit", "donor") not in {"donor", "sample"}:
        errors.append("validation.analysis_unit must be donor or sample")
    min_success = validation.get("min_model_success_fraction", 0.8)
    if not isinstance(min_success, (int, float)) or not 0 <= min_success <= 1:
        errors.append("validation.min_model_success_fraction must be in [0, 1]")

    return {
        "ok": not errors,
        "errors": errors,
        "warnings": warnings,
        "manifest": str(manifest_path),
        "output_dir": str(output_dir),
        "workflow": workflow,
        "scissor_training_samples": training_samples,
        "external_validation_samples": external_samples,
        "scissor_training_donors": training_donors,
        "external_validation_donors": external_donors,
        "single_cell_discovery_donors": sc_cell_donors,
        "input_paths": {key: str(value) for key, value in paths.items()},
    }


def _load_manifest(path: Path) -> tuple[dict[str, Any], Path, Path]:
    path = path.resolve()
    manifest = json.loads(path.read_text(encoding="utf-8-sig"))
    workflow = manifest.get("workflow", {})
    if isinstance(workflow, dict) and workflow.get("run_lodo_benchmark"):
        workflow["run_deconvolution_lodo"] = True
    return manifest, path.parent, _resolve(path.parent, manifest["output_dir"])


def _require_valid(
    manifest_path: Path,
) -> tuple[dict[str, Any], Path, Path, dict[str, Any]]:
    report = validate_manifest(manifest_path, check_files=True)
    if not report["ok"]:
        print(json.dumps(report, indent=2, ensure_ascii=False))
        raise SystemExit(1)
    manifest, base, output_dir = _load_manifest(manifest_path)
    return manifest, base, output_dir, report


def _skill_file_hashes() -> dict[str, str]:
    result: dict[str, str] = {}
    for path in sorted(SKILL_DIR.rglob("*")):
        if path.is_file() and "__pycache__" not in path.parts:
            result[str(path.relative_to(SKILL_DIR)).replace("\\", "/")] = _sha256(path)
    return result


def _lock_payload(
    manifest_path: Path,
    manifest: dict[str, Any],
    input_paths: dict[str, Path],
) -> dict[str, Any]:
    files = {str(manifest_path): _sha256(manifest_path)}
    for label, path in input_paths.items():
        files[str(path)] = _sha256(path)
    rscript = str(_get(manifest, "runtime.rscript", "Rscript"))
    rscript_path = (
        str(Path(rscript).resolve())
        if Path(rscript).exists()
        else shutil.which(rscript)
    )
    r_version = None
    if rscript_path:
        result = subprocess.run(
            [rscript_path, "--version"],
            capture_output=True,
            text=True,
            timeout=15,
            check=False,
        )
        lines = (result.stdout or result.stderr).strip().splitlines()
        r_version = lines[0] if lines else None
    return {
        "skill": SKILL_NAME,
        "schema_version": SCHEMA_VERSION,
        "analysis_id": manifest["analysis_id"],
        "manifest": str(manifest_path),
        "manifest_sha256": _sha256(manifest_path),
        "source_lock": manifest.get("source_lock", {}),
        "input_files": files,
        "skill_files": _skill_file_hashes(),
        "runtime": {
            "python": sys.version.split()[0],
            "platform": platform.platform(),
            "rscript": rscript_path,
            "r_version": r_version,
        },
    }


def _ensure_lock(
    manifest_path: Path,
    manifest: dict[str, Any],
    output_dir: Path,
    input_paths: dict[str, Path],
) -> Path:
    payload = _lock_payload(manifest_path, manifest, input_paths)
    lock_path = output_dir / "provenance" / "run_lock.json"
    if lock_path.exists():
        previous = json.loads(lock_path.read_text(encoding="utf-8"))
        for key in ("manifest_sha256", "input_files", "skill_files"):
            if previous.get(key) != payload.get(key):
                raise RuntimeError(
                    f"run lock changed for {key}; start a new analysis_id/output_dir"
                )
    else:
        payload["locked_at"] = datetime.now(timezone.utc).isoformat()
        _atomic_json(lock_path, payload)
    return lock_path


def _script_hash(name: str) -> str:
    return _sha256(SCRIPT_DIR / name)


def _write_stage_configs(
    manifest: dict[str, Any],
    output_dir: Path,
    report: dict[str, Any],
) -> dict[str, Path]:
    config_dir = output_dir / "stage_configs"
    config_dir.mkdir(parents=True, exist_ok=True)
    paths = {key: Path(value) for key, value in report["input_paths"].items()}
    workflow = manifest["workflow"]
    cells = manifest["cells"]
    common = {
        "analysis_id": manifest["analysis_id"],
        "manifest_sha256": _sha256(Path(report["manifest"])),
    }
    configs: dict[str, Path] = {}
    reference_config = {
        **common,
        "script_sha256": _script_hash("prepare_reference.R"),
        "single_cell_rds": str(paths["single_cell_rds"]),
        "output_dir": str(output_dir / "stages" / "00_reference"),
        "assay": cells["assay"],
        "expression_layer": cells.get("expression_layer", "data"),
        "donor_id_column": cells.get("donor_id_column"),
        "reference_scope": cells.get("reference_scope", "discovery_only"),
        "discovery_donor_ids": cells.get("discovery_donor_ids", []),
        "discovery_cell_ids_path": (
            str(paths["discovery_cell_ids"])
            if "discovery_cell_ids" in paths
            else None
        ),
        "scope_rationale": cells.get("scope_rationale"),
        "n_hvg": manifest.get("scissors", {}).get("n_hvg", 3000),
        "compatibility": manifest.get("scissor", {}).get("compatibility", {}),
    }
    configs["reference"] = config_dir / "00_reference.json"
    _atomic_json(configs["reference"], reference_config)
    if workflow["run_scissors"]:
        config = {
            **common,
            "script_sha256": _script_hash("run_scissors.R"),
            "single_cell_rds": str(
                output_dir / "stages" / "00_reference" / "reference_object.rds"
            ),
            "output_dir": str(output_dir / "stages" / "01_scissors"),
            "assay": cells["assay"],
            "expression_layer": cells.get("expression_layer", "data"),
            "broad_cluster_column": cells["broad_cluster_column"],
            "cell_type_column": cells["cell_type_column"],
            "donor_id_column": cells.get("donor_id_column"),
            "condition_column": cells.get("condition_column"),
            "cell_reference_scope": cells.get("reference_scope", "discovery_only"),
            "discovery_donor_ids": cells.get("discovery_donor_ids", []),
            "discovery_cell_ids_path": (
                str(paths["discovery_cell_ids"])
                if "discovery_cell_ids" in paths
                else None
            ),
            "scope_rationale": cells.get("scope_rationale"),
            "pca_reduction": cells.get("pca_reduction", "pca"),
            "graph_name": cells.get("graph_name", "RNA_snn"),
            "n_cores": _get(manifest, "runtime.n_cores", 1),
            "compatibility": manifest.get("scissor", {}).get("compatibility", {}),
            **manifest["scissors"],
        }
        configs["scissors"] = config_dir / "01_scissors.json"
        _atomic_json(configs["scissors"], config)
        if workflow.get("run_discovery_lodo"):
            discovery_lodo = manifest.get("scissors", {}).get("discovery_lodo", {})
            config = {
                **common,
                "script_sha256": _script_hash("run_discovery_lodo.R"),
                "single_cell_rds": str(
                    output_dir / "stages" / "00_reference" / "reference_object.rds"
                ),
                "output_dir": str(output_dir / "stages" / "01b_discovery_lodo"),
                "assay": cells["assay"],
                "broad_cluster_column": cells["broad_cluster_column"],
                "cell_type_column": cells["cell_type_column"],
                "donor_id_column": cells.get("donor_id_column"),
                "pca_reduction": cells.get("pca_reduction", "pca"),
                "graph_name": cells.get("graph_name", "RNA_snn"),
                "n_hvg": manifest.get("scissors", {}).get("n_hvg", 4000),
                "n_pc": manifest.get("scissors", {}).get("n_pc", "auto"),
                "candidate_clusters": manifest.get("scissors", {}).get("candidate_clusters", "auto"),
                "merge_clusters": manifest.get("scissors", {}).get("merge_clusters", False),
                "k_vals": manifest.get("scissors", {}).get("k_vals", []),
                "resolution_vals": manifest.get("scissors", {}).get("resolution_vals", []),
                "cutoff_score": manifest.get("scissors", {}).get("cutoff_score", 0.25),
                "random_seed": manifest.get("scissors", {}).get("random_seed", 312),
                "n_cores": _get(manifest, "runtime.n_cores", 1),
                "compatibility": manifest.get("scissor", {}).get("compatibility", {}),
                "use_parallel": manifest.get("scissors", {}).get("use_parallel", False),
                "baseline_signature_path": str(
                    output_dir / "stages" / "01_scissors" / "signature_definition.tsv"
                ),
                **discovery_lodo,
            }
            configs["discovery_lodo"] = config_dir / "01b_discovery_lodo.json"
            _atomic_json(configs["discovery_lodo"], config)

    if workflow["run_scissor"]:
        source = (
            output_dir / "stages" / "00_reference" / "reference_object.rds"
            if workflow["scissor_reference_mode"] == "source_object"
            else output_dir / "stages" / "01_scissors" / "scissors_object.rds"
        )
        config = {
            **common,
            "script_sha256": _script_hash("run_scissor.R"),
            "single_cell_rds": str(source),
            "bulk_path": str(paths["scissor_bulk"]),
            "phenotype_path": str(paths["scissor_phenotype"]),
            "output_dir": str(output_dir / "stages" / "02_scissor"),
            "bulk_orientation": manifest["tables"]["bulk_orientation"],
            "delimiter": manifest["tables"].get("delimiter", "auto"),
            "sample_id_column": manifest["tables"].get("sample_id_column", "sample_id"),
            "donor_id_column": manifest.get("scissor", {}).get(
                "donor_id_column",
                manifest["tables"].get("donor_id_column", "donor_id"),
            ),
            "assay": cells["assay"],
            "expression_layer": cells.get("expression_layer", "data"),
            "graph_name": cells.get("graph_name", "RNA_snn"),
            "cell_type_column": cells["cell_type_column"],
            "bulk_expression_scale": manifest["tables"].get("bulk_expression_scale"),
            "bulk_normalization_method": manifest["tables"].get("bulk_normalization_method"),
            "bulk_platform": manifest["tables"].get("bulk_platform"),
            "tissue_compartment": manifest["tables"].get(
                "tissue_compartment",
                manifest.get("project", {}).get("tissue_or_compartment"),
            ),
            "allow_raw_bulk_counts": manifest["tables"].get("allow_raw_bulk_counts", False),
            "outcome": manifest["outcome"],
            "conditional_on_scissors": workflow["scissor_reference_mode"] == "scissors_object",
            **manifest["scissor"],
            "representative_sample_path": (
                str(paths["scissor_representative_samples"])
                if "scissor_representative_samples" in paths
                else None
            ),
            "custom_grouped_cv_script": (
                str(paths["scissor_custom_grouped_cv_script"])
                if "scissor_custom_grouped_cv_script" in paths
                else None
            ),
        }
        configs["scissor"] = config_dir / "02_scissor.json"
        _atomic_json(configs["scissor"], config)

    if workflow["run_integration"]:
        config = {
            **common,
            "script_sha256": _script_hash("run_integration.R"),
            "single_cell_rds": str(
                output_dir / "stages" / "00_reference" / "reference_object.rds"
            ),
            "scissors_fine_states": str(
                output_dir / "stages" / "01_scissors" / "fine_states.csv"
            ),
            "scissor_cell_labels": str(
                output_dir / "stages" / "02_scissor" / "scissor_cell_labels.csv"
            ),
            "output_dir": str(output_dir / "stages" / "03_integration"),
            "donor_id_column": cells.get("donor_id_column"),
            "condition_column": cells.get("condition_column"),
            **manifest["integration"],
        }
        configs["integration"] = config_dir / "03_integration.json"
        _atomic_json(configs["integration"], config)

    deconv = manifest.get("deconvolution", {})
    if workflow["run_deconvolution"]:
        for cohort, table_key in (
            ("scissor_training", "scissor_bulk"),
            ("external_validation", "external_bulk"),
        ):
            if cohort == "external_validation" and not workflow["run_external_validation"]:
                continue
            config = {
                **common,
                **deconv,
                "script_sha256": _script_hash("run_bayesprism.R"),
                "cohort": cohort,
                "single_cell_rds": str(
                    output_dir / "stages" / "01_scissors" / "scissors_object.rds"
                ),
                "mixture_path": str(paths[table_key]),
                "output_dir": str(
                    output_dir / "stages" / "04_deconvolution" / cohort
                ),
                "bulk_orientation": manifest["tables"]["bulk_orientation"],
                "delimiter": manifest["tables"].get("delimiter", "auto"),
                "assay": cells["assay"],
                "cell_type_column": cells["cell_type_column"],
                "cell_state_column": "scissors_state",
                "signature_definition_path": (
                    str(paths["signature_definition_path"])
                    if "signature_definition_path" in paths
                    else str(
                        output_dir
                        / "stages"
                        / "01_scissors"
                        / "signature_definition.tsv"
                    )
                ),
                "signature_matrix_path": (
                    str(paths["signature_matrix_path"])
                    if "signature_matrix_path" in paths
                    else None
                ),
            }
            configs[f"deconvolution_{cohort}"] = (
                config_dir / f"04_deconvolution_{cohort}.json"
            )
            _atomic_json(configs[f"deconvolution_{cohort}"], config)
        if (
            workflow.get("run_deconvolution_lodo")
            or workflow.get("run_lodo_benchmark")
        ) and deconv["method"] == "bayesprism":
            config = {
                **common,
                "script_sha256": _script_hash("run_lodo_simulation.R"),
                "single_cell_rds": str(
                    output_dir / "stages" / "01_scissors" / "scissors_object.rds"
                ),
                "output_dir": str(output_dir / "stages" / "04b_deconvolution_lodo"),
                "assay": cells["assay"],
                "cell_type_column": cells["cell_type_column"],
                "cell_state_column": "scissors_state",
                "donor_id_column": cells.get("donor_id_column"),
                **deconv,
                **deconv.get("lodo", {}),
            }
            configs["deconvolution_lodo"] = config_dir / "04b_deconvolution_lodo.json"
            _atomic_json(configs["deconvolution_lodo"], config)

    if workflow["run_external_validation"]:
        mode = deconv["output_mode"]
        fraction_level = deconv["fraction_level"]
        stem = (
            "fractions_state_first.tsv"
            if fraction_level == "state_first"
            else "fractions_type_final.tsv"
        )
        if mode == "absolute_score":
            stem = "absolute_scores_state_first.tsv"
        config = {
            **common,
            "script_sha256": _script_hash("run_validation.R"),
            "values_path": str(
                output_dir
                / "stages"
                / "04_deconvolution"
                / "external_validation"
                / stem
            ),
            "phenotype_path": str(paths["external_phenotype"]),
            "output_dir": str(output_dir / "stages" / "05_validation"),
            "delimiter": manifest["tables"].get("delimiter", "auto"),
            "sample_id_column": manifest["tables"].get("sample_id_column", "sample_id"),
            "donor_id_column": manifest["tables"].get("donor_id_column"),
            "outcome": manifest["outcome"],
            "value_semantics": mode,
            **manifest["validation"],
        }
        configs["validation"] = config_dir / "05_validation.json"
        _atomic_json(configs["validation"], config)
    _atomic_json(
        config_dir / "config_manifest.json",
        {
            "analysis_id": manifest["analysis_id"],
            "manifest_sha256": _sha256(Path(report["manifest"])),
            "configs": {
                key: {"path": str(path), "sha256": _sha256(path)}
                for key, path in sorted(configs.items())
            },
        },
    )
    return configs


def _run_r_stage(
    rscript: str,
    script_name: str,
    config: Path,
    output_dir: Path,
    logs_dir: Path,
) -> None:
    rscript_path = shutil.which(rscript)
    if not rscript_path:
        raise RuntimeError(
            f"Rscript executable not found: {rscript!r}. Install R or set runtime.rscript."
        )
    if output_dir.exists() and any(output_dir.iterdir()):
        raise RuntimeError(f"stage output directory is not empty: {output_dir}")
    logs_dir.mkdir(parents=True, exist_ok=True)
    log_path = logs_dir / f"{output_dir.name}.log"
    command = [
        rscript_path,
        str(SCRIPT_DIR / script_name),
        "--config",
        str(config),
    ]
    result = subprocess.run(
        command,
        cwd=str(SKILL_DIR),
        capture_output=True,
        text=True,
        check=False,
    )
    log_path.write_text(
        "COMMAND\n"
        + " ".join(command)
        + "\n\nSTDOUT\n"
        + result.stdout
        + "\n\nSTDERR\n"
        + result.stderr,
        encoding="utf-8",
    )
    if result.returncode != 0:
        tail = (result.stdout[-3000:] + "\n" + result.stderr[-3000:]).strip()
        raise RuntimeError(f"{script_name} failed. Log: {log_path}\n{tail}")


def _meta(
    path: Path,
    manifest: dict[str, Any],
    expected_sha: str,
) -> list[str]:
    if not path.exists():
        return [f"missing stage metadata: {path}"]
    try:
        payload = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError) as exc:
        return [f"invalid metadata {path}: {exc}"]
    errors: list[str] = []
    if payload.get("status") != "complete":
        errors.append(f"stage status is not complete: {path}")
    if payload.get("analysis_id") != manifest["analysis_id"]:
        errors.append(f"analysis ID mismatch: {path}")
    if payload.get("manifest_sha256") != expected_sha:
        errors.append(f"manifest hash mismatch: {path}")
    return errors


def _require_files(directory: Path, names: list[str]) -> list[str]:
    return [
        f"missing stage output: {directory / name}"
        for name in names
        if not (directory / name).exists()
    ]


def _check_values_table(
    path: Path,
    expected_samples: set[str],
    mode: str,
) -> list[str]:
    header, rows = _read_table(path, "\t")
    errors: list[str] = []
    if not header or header[0] != "sample_id":
        return [f"value table must begin with sample_id: {path}"]
    observed = {(row.get("sample_id") or "").strip() for row in rows}
    if observed != expected_samples:
        errors.append(f"value-table samples differ from declared cohort: {path}")
    states = [column for column in header[1:] if column]
    if not states:
        errors.append(f"value table has no state columns: {path}")
    for row_number, row in enumerate(rows, start=2):
        values: list[float] = []
        for state in states:
            try:
                value = float((row.get(state) or "").strip())
            except ValueError:
                errors.append(f"non-numeric value at {path}:{row_number}:{state}")
                break
            if not math.isfinite(value) or value < -1e-8:
                errors.append(f"invalid value at {path}:{row_number}:{state}")
                break
            values.append(value)
        if values and mode in {"relative", "relative_fraction", "posterior_fraction"}:
            if abs(sum(values) - 1) > 0.05:
                errors.append(f"relative row does not sum to ~1 at {path}:{row_number}")
    return errors


def _stage_check(
    manifest: dict[str, Any],
    output_dir: Path,
    stage: str,
    report: dict[str, Any],
) -> dict[str, Any]:
    expected_sha = _sha256(Path(report["manifest"]))
    workflow = manifest["workflow"]
    enabled = {
        "reference": True,
        "scissors": workflow["run_scissors"],
        "discovery_lodo": workflow.get("run_discovery_lodo", False),
        "scissor": workflow["run_scissor"],
        "integration": workflow["run_integration"],
        "deconvolution": workflow["run_deconvolution"],
        "deconvolution_lodo": (
            workflow.get("run_deconvolution_lodo", False)
            or workflow.get("run_lodo_benchmark", False)
        ),
        "validation": workflow["run_external_validation"],
    }
    selected = [name for name in STAGES if enabled[name]] if stage == "all" else [stage]
    results: dict[str, Any] = {}
    configuration = {"ok": True, "errors": []}
    config_manifest_path = output_dir / "stage_configs" / "config_manifest.json"
    if not config_manifest_path.exists():
        configuration["ok"] = False
        configuration["errors"].append("missing stage_configs/config_manifest.json")
    else:
        try:
            config_manifest = json.loads(
                config_manifest_path.read_text(encoding="utf-8")
            )
            for name, record in config_manifest.get("configs", {}).items():
                path = Path(record["path"])
                if not path.exists() or _sha256(path) != record["sha256"]:
                    configuration["ok"] = False
                    configuration["errors"].append(
                        f"stage config changed or missing: {name}"
                    )
        except (OSError, json.JSONDecodeError, KeyError, TypeError) as exc:
            configuration["ok"] = False
            configuration["errors"].append(f"invalid config manifest: {exc}")
    for name in selected:
        if not enabled[name]:
            results[name] = {"ok": True, "errors": [], "skipped": True}
            continue
        errors: list[str] = []
        if name == "reference":
            directory = output_dir / "stages" / "00_reference"
            errors.extend(
                _require_files(
                    directory, ["reference_object.rds", "stage_metadata.json"]
                )
            )
            if not errors:
                errors.extend(
                    _meta(directory / "stage_metadata.json", manifest, expected_sha)
                )
        elif name == "scissors":
            directory = output_dir / "stages" / "01_scissors"
            required = [
                "scissors_object.rds",
                "silhouette_scores.csv",
                "silhouette_cells.tsv",
                "silhouette_barcode_audit.tsv",
                "scissors_grid_audit.tsv",
                "scissors_official_selected_trace.tsv",
                "fine_states.csv",
                "markers.csv",
                "marker_donor_support.tsv",
                "donor_marker_pseudobulk.tsv",
                "state_marker_annotation.tsv",
                "state_donor_summary.tsv",
                "scissors_embeddings.tsv",
                "stage_metadata.json",
            ]
            if manifest["scissors"].get("stability", {}).get("enabled"):
                required.extend(
                    [
                        "stability_summary.csv",
                        "state_jaccard.csv",
                        "state_jaccard_pairs.csv",
                        "state_stability.csv",
                    ]
                )
            if workflow.get("run_deconvolution"):
                required.append("signature_definition.tsv")
            errors.extend(_require_files(directory, required))
            if not errors:
                errors.extend(
                    _meta(directory / "stage_metadata.json", manifest, expected_sha)
                )
                fine_header, fine_rows = _read_table(
                    directory / "fine_states.csv", ","
                )
                for column in ("cell_id", "scissors_state", "donor_id"):
                    if column not in fine_header:
                        errors.append(f"fine_states.csv lacks {column!r}")
                if not fine_rows:
                    errors.append("fine_states.csv has no cells")
                grid_header, grid_rows = _read_table(
                    directory / "scissors_grid_audit.tsv", "\t"
                )
                for column in (
                    "candidate_scope",
                    "k",
                    "resolution",
                    "seed",
                    "silhouette_score",
                    "cutoff_score",
                    "eligible_by_cutoff",
                    "best_unconstrained",
                    "best_eligible",
                    "matches_official_selection",
                    "grid_order",
                    "tie_count",
                    "order_sensitive",
                    "tie_member_parameters",
                    "selection_status",
                    "selected_by_grid",
                ):
                    if column not in grid_header:
                        errors.append(f"scissors_grid_audit.tsv lacks {column!r}")
                if not grid_rows:
                    errors.append("scissors_grid_audit.tsv has no candidate scores")
                elif not any(
                    (row.get("selected_by_grid") or "").upper() == "TRUE"
                    for row in grid_rows
                ) and not any(
                    (row.get("selection_status") or "") == "below_cutoff"
                    for row in grid_rows
                ):
                    errors.append(
                        "SCISSORS grid audit has neither a selected row nor a below-cutoff result"
                    )
                audit_header, audit_rows = _read_table(
                    directory / "silhouette_barcode_audit.tsv", "\t"
                )
                for column in ("cell_id", "pca_row_id", "barcode_match", "cluster_match"):
                    if column not in audit_header:
                        errors.append(f"silhouette_barcode_audit.tsv lacks {column!r}")
                if not audit_rows:
                    errors.append("silhouette barcode audit has no cells")
                if any(
                    (row.get("barcode_match") or "").upper() != "TRUE"
                    or (row.get("cluster_match") or "").upper() != "TRUE"
                    for row in audit_rows
                ):
                    errors.append("silhouette barcode or cluster audit contains a failure")
                if manifest["scissors"].get("stability", {}).get("enabled"):
                    stability_header, _ = _read_table(
                        directory / "stability_summary.csv", ","
                    )
                    for column in (
                        "run_name",
                        "run_type",
                        "seed",
                        "adjusted_rand_index",
                        "normalized_mutual_info",
                        "median_state_jaccard",
                        "fraction_states_passing_jaccard",
                    ):
                        if column not in stability_header:
                            errors.append(
                                f"stability_summary.csv lacks {column!r}"
                            )
                    state_header, state_rows = _read_table(
                        directory / "state_stability.csv", ","
                    )
                    for column in (
                        "baseline_state",
                        "n_runs_expected",
                        "n_runs_observed",
                        "run_fraction_passing",
                        "median_jaccard",
                        "state_stability_passed",
                    ):
                        if column not in state_header:
                            errors.append(f"state_stability.csv lacks {column!r}")
                    if not state_rows:
                        errors.append("state_stability.csv has no state rows")
        elif name == "discovery_lodo":
            directory = output_dir / "stages" / "01b_discovery_lodo"
            required = [
                "fold_summary.tsv",
                "signature_recovery.tsv",
                "discovery_lodo_summary.json",
                "heldout_state_assignments.tsv",
                "stage_metadata.json",
            ]
            errors.extend(_require_files(directory, required))
            if not errors:
                errors.extend(
                    _meta(directory / "stage_metadata.json", manifest, expected_sha)
                )
                summary = json.loads(
                    (directory / "discovery_lodo_summary.json").read_text(
                        encoding="utf-8"
                    )
                )
                if summary.get("lodo_type") != "conditional_discovery_lodo":
                    errors.append("discovery LODO summary has wrong type")
                if summary.get("official_equivalent") is not False:
                    errors.append(
                        "discovery LODO must be labelled non-official custom audit"
                    )
                if summary.get("full_pipeline_discovery_lodo") is not False:
                    errors.append(
                        "conditional discovery LODO must not claim full-pipeline independence"
                    )
        elif name == "scissor":
            directory = output_dir / "stages" / "02_scissor"
            required = [
                "scissor_cell_labels.csv",
                "scissor_coefficients.csv",
                "scissor_alpha_trace.tsv",
                "scissor_sample_donor_map.tsv",
                "scissor_donor_cv_audit.json",
                "barcode_alignment.json",
                "reliability_test.json",
                "stage_metadata.json",
            ]
            if manifest.get("scissor", {}).get("run_evaluate_cell"):
                required.extend(
                    ["evaluate_cell_raw.csv", "evaluate_cell_numeric.csv"]
                )
            errors.extend(_require_files(directory, required))
            if not errors:
                errors.extend(
                    _meta(directory / "stage_metadata.json", manifest, expected_sha)
                )
                with (directory / "scissor_cell_labels.csv").open(
                    "r", encoding="utf-8-sig", newline=""
                ) as handle:
                    rows = list(csv.DictReader(handle))
                if not rows:
                    errors.append("Scissor produced no cell labels")
                statuses = {row.get("scissor") for row in rows}
                if not statuses.issubset({"Scissor+", "Scissor-", "background"}):
                    errors.append("unexpected Scissor labels")
                if not statuses & {"Scissor+", "Scissor-"}:
                    errors.append("Scissor selected no cells")
                alignment = json.loads(
                    (directory / "barcode_alignment.json").read_text(encoding="utf-8")
                )
                if not alignment.get("passed"):
                    errors.append("Scissor barcode/network alignment did not pass")
                if alignment.get("saved_x_cell_order_identical") is not True:
                    errors.append("Scissor saved-X cell order was not proven")
                if alignment.get("coefficient_signs_match_selected_ids") is not True:
                    errors.append("Scissor coefficient signs do not match selected IDs")
                with (directory / "scissor_cell_labels.csv").open(
                    "r", encoding="utf-8-sig", newline=""
                ) as handle:
                    label_rows = list(csv.DictReader(handle))
                if not label_rows:
                    errors.append("Scissor labels file has no rows")
                reliability = json.loads(
                    (directory / "reliability_test.json").read_text(encoding="utf-8")
                )
                if reliability.get("performed") and not reliability.get("passed"):
                    errors.append("Scissor reliability test did not pass")
                if reliability.get("performed"):
                    if not isinstance(reliability.get("empirical_denominator_n"), int):
                        errors.append("reliability test lacks empirical denominator n")
                    if reliability.get("empirical_favorable_count_k") is None:
                        errors.append("reliability test lacks empirical count k")
        elif name == "integration":
            directory = output_dir / "stages" / "03_integration"
            required = [
                "barcode_audit.json",
                "state_scissor_counts.tsv",
                "donor_state_summary.tsv",
                "stage_metadata.json",
            ]
            if manifest["integration"].get("donor_test", {}).get("enabled"):
                required.append("donor_stats.tsv")
            errors.extend(_require_files(directory, required))
            if not errors:
                errors.extend(
                    _meta(directory / "stage_metadata.json", manifest, expected_sha)
                )
                audit = json.loads(
                    (directory / "barcode_audit.json").read_text(encoding="utf-8")
                )
                if not audit.get("passed"):
                    errors.append("SCISSORS/Scissor barcode reconciliation did not pass")
        elif name == "deconvolution":
            root = output_dir / "stages" / "04_deconvolution"
            cohorts = ["scissor_training"]
            if workflow["run_external_validation"]:
                cohorts.append("external_validation")
            for cohort in cohorts:
                directory = root / cohort
                required = [
                    "fractions_state_first.tsv",
                    "deconvolution_metadata.json",
                ]
                if manifest["deconvolution"]["method"] == "bayesprism":
                    required.append("fractions_type_final.tsv")
                if manifest["deconvolution"]["output_mode"] == "absolute_score":
                    required = ["absolute_scores_state_first.tsv", "deconvolution_metadata.json"]
                errors.extend(_require_files(directory, required))
                if not errors:
                    errors.extend(
                        _meta(
                            directory / "deconvolution_metadata.json",
                            manifest,
                            expected_sha,
                        )
                    )
                    table_name = required[0]
                    expected = set(
                        report[
                            "scissor_training_samples"
                            if cohort == "scissor_training"
                            else "external_validation_samples"
                        ]
                    )
                    errors.extend(
                        _check_values_table(
                            directory / table_name,
                            expected,
                            manifest["deconvolution"]["output_mode"],
                        )
                    )
        elif name == "deconvolution_lodo":
            directory = output_dir / "stages" / "04b_deconvolution_lodo"
            required = [
                "lodo_predictions.tsv",
                "lodo_metrics.tsv",
                "lodo_state_coverage.tsv",
                "lodo_summary.json",
                "stage_metadata.json",
            ]
            errors.extend(_require_files(directory, required))
            if not errors:
                errors.extend(
                    _meta(directory / "stage_metadata.json", manifest, expected_sha)
                )
                metric_header, metric_rows = _read_table(
                    directory / "lodo_metrics.tsv", "\t"
                )
                for column in (
                    "state",
                    "observed_pearson",
                    "rmse",
                    "mae",
                    "bias",
                    "n_predictions",
                    "n_missing_or_nonfinite",
                    "prediction_coverage_fraction",
                ):
                    if column not in metric_header:
                        errors.append(f"lodo_metrics.tsv lacks {column!r}")
                if not metric_rows:
                    errors.append("lodo_metrics.tsv has no state rows")
                coverage_header, coverage_rows = _read_table(
                    directory / "lodo_state_coverage.tsv", "\t"
                )
                for column in (
                    "held_out_donor",
                    "state",
                    "n_expected_mixtures",
                    "n_predicted_mixtures",
                    "prediction_coverage_fraction",
                ):
                    if column not in coverage_header:
                        errors.append(f"lodo_state_coverage.tsv lacks {column!r}")
                if not coverage_rows:
                    errors.append("lodo_state_coverage.tsv has no rows")
                summary = json.loads(
                    (directory / "lodo_summary.json").read_text(encoding="utf-8")
                )
                if summary.get("lodo_type") != "deconvolution_lodo":
                    errors.append("deconvolution LODO summary has wrong type")
        elif name == "validation":
            directory = output_dir / "stages" / "05_validation"
            errors.extend(
                _require_files(
                    directory,
                    ["validation_association.tsv", "validation_stage_metadata.json"],
                )
            )
            if not errors:
                errors.extend(
                    _meta(
                        directory / "validation_stage_metadata.json",
                        manifest,
                        expected_sha,
                    )
                )
                header, rows = _read_table(
                    directory / "validation_association.tsv", "\t"
                )
                for column in ("state", "effect_measure", "effect", "p_value", "fdr"):
                    if column not in header:
                        errors.append(
                            f"validation_association.tsv lacks {column!r}"
                        )
                if not rows:
                    errors.append("validation_association.tsv has no model rows")
        results[name] = {"ok": not errors, "errors": errors}
    payload = {
        "ok": configuration["ok"]
        and all(item["ok"] for item in results.values()),
        "checked_at": datetime.now(timezone.utc).isoformat(),
        "configuration": configuration,
        "stages": results,
    }
    _atomic_json(output_dir / "provenance" / "stage_check.json", payload)
    return payload


def _copy_cibersortx(
    manifest: dict[str, Any],
    output_dir: Path,
    report: dict[str, Any],
) -> None:
    workflow = manifest["workflow"]
    deconv = manifest["deconvolution"]
    mode = deconv["output_mode"]
    output_mode = "absolute" if mode == "absolute_score" else "relative"
    sources = {key: Path(value) for key, value in report["input_paths"].items()}
    for cohort, key in (
        ("scissor_training", "cibersortx_scissor_training"),
        ("external_validation", "cibersortx_external_validation"),
    ):
        if cohort == "external_validation" and not workflow["run_external_validation"]:
            continue
        directory = output_dir / "stages" / "04_deconvolution" / cohort
        directory.mkdir(parents=True, exist_ok=True)
        name = (
            "absolute_scores_state_first.tsv"
            if mode == "absolute_score"
            else "fractions_state_first.tsv"
        )
        target = directory / name
        command = [
            sys.executable,
            str(SCRIPT_DIR / "import_fractions.py"),
            "--input",
            str(sources[key]),
            "--output",
            str(target),
            "--cohort",
            cohort,
            "--method",
            "CIBERSORTx",
            "--mode",
            output_mode,
            "--analysis-id",
            manifest["analysis_id"],
            "--manifest-sha256",
            _sha256(Path(report["manifest"])),
        ]
        result = subprocess.run(command, capture_output=True, text=True, check=False)
        if result.returncode != 0:
            raise RuntimeError(result.stderr or result.stdout)


def _write_evidence_levels(
    manifest: dict[str, Any],
    output_dir: Path,
    stages: dict[str, Any],
) -> dict[str, Any]:
    fine_path = output_dir / "stages" / "01_scissors" / "fine_states.csv"
    donor_path = output_dir / "stages" / "01_scissors" / "state_donor_summary.tsv"
    signature_path = output_dir / "stages" / "01_scissors" / "signature_definition.tsv"
    scissors_meta_path = output_dir / "stages" / "01_scissors" / "stage_metadata.json"
    reliability_path = output_dir / "stages" / "02_scissor" / "reliability_test.json"
    validation_path = output_dir / "stages" / "05_validation" / "validation_association.tsv"
    deconv_lodo_path = output_dir / "stages" / "04b_deconvolution_lodo" / "lodo_metrics.tsv"

    rows: list[dict[str, Any]] = []
    if fine_path.exists():
        _, fine_rows = _read_table(fine_path, ",")
        states = sorted(
            {
                (row.get("scissors_state") or "").strip()
                for row in fine_rows
                if (row.get("scissors_state") or "").strip()
            }
        )
        donor_rows: list[dict[str, str]] = []
        if donor_path.exists():
            _, donor_rows = _read_table(donor_path, "\t")
        signature_rows: list[dict[str, str]] = []
        if signature_path.exists():
            _, signature_rows = _read_table(signature_path, "\t")
        scissors_meta = (
            json.loads(scissors_meta_path.read_text(encoding="utf-8"))
            if scissors_meta_path.exists()
            else {}
        )
        stability_ok = (
            scissors_meta.get("stability_applicable") is True
            and scissors_meta.get("stability_passed") is True
        )
        reliability = (
            json.loads(reliability_path.read_text(encoding="utf-8"))
            if reliability_path.exists()
            else {}
        )
        reliability_ok = (
            reliability.get("performed") is True
            and reliability.get("passed") is True
        )
        validation_rows: list[dict[str, str]] = []
        if validation_path.exists():
            _, validation_rows = _read_table(validation_path, "\t")
        validation_states = {
            (row.get("state") or "").strip()
            for row in validation_rows
            if (row.get("fdr") or "").strip() not in {"", "NA"}
            and float(row.get("fdr", "1")) <= float(
                manifest.get("validation", {}).get("fdr_alpha", 0.05)
            )
        }
        deconv_states = set()
        if deconv_lodo_path.exists():
            _, metric_rows = _read_table(deconv_lodo_path, "\t")
            deconv_states = {
                (row.get("state") or "").strip() for row in metric_rows
            }
        for state in states:
            state_donor_rows = [
                row for row in donor_rows if row.get("scissors_state") == state
            ]
            donor_count = len(
                {
                    row.get("donor_id")
                    for row in state_donor_rows
                    if (row.get("donor_id") or "").strip()
                }
            )
            state_signature_rows = [
                row for row in signature_rows if row.get("state") == state
            ]
            e1 = bool(state_signature_rows)
            e2 = stability_ok and donor_count >= 2
            e3 = False
            e4 = state in validation_states and stages.get("validation", {}).get("ok")
            e5 = False
            rows.append(
                {
                    "state": state,
                    "n_cells": len(
                        [row for row in fine_rows if row.get("scissors_state") == state]
                    ),
                    "n_donors": donor_count,
                    "n_signature_genes": len(state_signature_rows),
                    "E1_candidate": e1,
                    "E2_internal_stability_and_donor_support": e2,
                    "E3_independent_single_cell": e3,
                    "E4_independent_bulk": e4,
                    "E5_orthogonal": e5,
                    "claim_status": (
                        "external_bulk_association"
                        if e4
                        else "internal_candidate"
                        if e1 or e2
                        else "unresolved"
                    ),
                }
            )
    header = [
        "state",
        "n_cells",
        "n_donors",
        "n_signature_genes",
        "E1_candidate",
        "E2_internal_stability_and_donor_support",
        "E3_independent_single_cell",
        "E4_independent_bulk",
        "E5_orthogonal",
        "claim_status",
    ]
    destination = output_dir / "provenance" / "evidence_levels.tsv"
    destination.parent.mkdir(parents=True, exist_ok=True)
    with destination.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=header, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)
    payload = {
        "analysis_id": manifest["analysis_id"],
        "levels_definition": {
            "E1": "algorithm candidate discovery",
            "E2": "internal stability and donor support",
            "E3": "independent single-cell replication",
            "E4": "independent bulk deconvolution/validation",
            "E5": "orthogonal spatial/protein/functional evidence",
        },
        "automatic_confirmation": False,
        "note": (
            "E1/E2 never establish a confirmed new cell type. E3-E5 require "
            "separate donor-disjoint or orthogonal evidence."
        ),
        "states": rows,
        "path": str(destination),
    }
    _atomic_json(output_dir / "provenance" / "evidence_levels.json", payload)
    return payload


def _write_evidence(
    manifest: dict[str, Any], output_dir: Path, check: dict[str, Any]
) -> dict[str, Any]:
    stages = check["stages"]
    reliability_performed = False
    reliability_passed = False
    stability_passed = False
    discovery_lodo_passed = False
    deconvolution_lodo_passed = False
    donor_level_inference = False
    reliability_path = output_dir / "stages" / "02_scissor" / "reliability_test.json"
    if reliability_path.exists():
        reliability = json.loads(reliability_path.read_text(encoding="utf-8"))
        reliability_performed = reliability.get("performed") is True
        reliability_passed = reliability_performed and reliability.get("passed") is True
    scissors_meta_path = output_dir / "stages" / "01_scissors" / "stage_metadata.json"
    if scissors_meta_path.exists():
        stability_passed = bool(
            json.loads(scissors_meta_path.read_text(encoding="utf-8")).get(
                "stability_passed"
            )
        )
    discovery_lodo_path = (
        output_dir / "stages" / "01b_discovery_lodo" / "discovery_lodo_summary.json"
    )
    if discovery_lodo_path.exists():
        discovery_lodo_passed = bool(
            json.loads(discovery_lodo_path.read_text(encoding="utf-8")).get("passed")
        )
    deconvolution_lodo_path = (
        output_dir / "stages" / "04b_deconvolution_lodo" / "lodo_summary.json"
    )
    if not deconvolution_lodo_path.exists():
        deconvolution_lodo_path = (
            output_dir / "stages" / "04_deconvolution" / "lodo" / "lodo_summary.json"
        )
    if deconvolution_lodo_path.exists():
        deconvolution_lodo_passed = bool(
            json.loads(deconvolution_lodo_path.read_text(encoding="utf-8")).get("passed")
        )
    integration_meta_path = (
        output_dir / "stages" / "03_integration" / "stage_metadata.json"
    )
    if integration_meta_path.exists():
        donor_level_inference = bool(
            json.loads(integration_meta_path.read_text(encoding="utf-8")).get(
                "donor_test_completed"
            )
        )
    evidence = {
        "internal_fit": bool(
            stages.get("scissor", {}).get("ok")
            or stages.get("integration", {}).get("ok")
        ),
        "internal_robustness": (
            reliability_passed
            or stability_passed
            or discovery_lodo_passed
            or deconvolution_lodo_passed
        ),
        "state_stability_passed": stability_passed,
        "scissor_reliability_performed": reliability_performed,
        "scissor_reliability_passed": reliability_passed,
        "discovery_lodo_passed": discovery_lodo_passed,
        "deconvolution_lodo_passed": deconvolution_lodo_passed,
        "donor_level_inference": donor_level_inference,
        "independent_single_cell": False,
        "external_bulk": bool(stages.get("validation", {}).get("ok")),
        "orthogonal": False,
        "claim_ceiling": (
            "external_bulk_association"
            if stages.get("validation", {}).get("ok")
            else "internal_association_or_robustness"
        ),
        "interpretation": (
            "Internal fit/robustness is not external validation. "
            "External bulk evidence requires a successful frozen-signature validation stage."
        ),
    }
    payload = {
        "analysis_id": manifest["analysis_id"],
        "evidence": evidence,
        "stage_status": stages,
    }
    levels = _write_evidence_levels(manifest, output_dir, stages)
    payload["evidence_levels_path"] = levels["path"]
    payload["automatic_confirmation"] = False
    _atomic_json(output_dir / "provenance" / "evidence_assessment.json", payload)
    return payload


def _write_output_hashes(output_dir: Path) -> Path:
    roots = [
        output_dir / "stages",
        output_dir / "figures",
    ]
    records: dict[str, dict[str, Any]] = {}
    for root in roots:
        if not root.exists():
            continue
        for path in sorted(p for p in root.rglob("*") if p.is_file()):
            if path.name.endswith(".tmp"):
                continue
            records[path.relative_to(output_dir).as_posix()] = {
                "sha256": _sha256(path),
                "size_bytes": path.stat().st_size,
            }
    destination = output_dir / "provenance" / "output_hashes.json"
    _atomic_json(
        destination,
        {
            "created_utc": datetime.now(timezone.utc).isoformat(),
            "file_count": len(records),
            "files": records,
        },
    )
    return destination


def _write_summary(
    manifest: dict[str, Any], output_dir: Path, evidence: dict[str, Any]
) -> Path:
    lines = [
        f"# Analysis summary: {manifest['analysis_id']}",
        "",
        "## Workflow",
        "",
        f"- SCISSORS: {manifest['workflow']['run_scissors']}",
        f"- Discovery LODO: {manifest['workflow'].get('run_discovery_lodo')}",
        f"- Scissor: {manifest['workflow']['run_scissor']}",
        f"- Scissor reference mode: `{manifest['workflow']['scissor_reference_mode']}`",
        f"- Integration: {manifest['workflow']['run_integration']}",
        f"- Deconvolution: {manifest['workflow']['run_deconvolution']}",
        f"- Deconvolution LODO: {manifest['workflow'].get('run_deconvolution_lodo')}",
        f"- External validation: {manifest['workflow']['run_external_validation']}",
        "",
        "## Evidence",
        "",
        "```json",
        json.dumps(evidence["evidence"], indent=2),
        "```",
        "",
    ]
    scissor_meta = output_dir / "stages" / "02_scissor" / "stage_metadata.json"
    scissors_meta = output_dir / "stages" / "01_scissors" / "stage_metadata.json"
    integration_meta = output_dir / "stages" / "03_integration" / "stage_metadata.json"
    key_metadata: list[str] = []
    if scissors_meta.exists():
        data = json.loads(scissors_meta.read_text(encoding="utf-8"))
        key_metadata.extend(
            [
                f"SCISSORS candidate mode: {data.get('candidate_mode')}",
                f"SCISSORS grid audit rows: {len(data.get('grid_audit', []))}",
                f"SCISSORS embedding: {data.get('embedding_name')}",
                f"SCISSORS stability gate: {data.get('stability_gate_ok')}",
            ]
        )
    if scissor_meta.exists():
        data = json.loads(scissor_meta.read_text(encoding="utf-8"))
        key_metadata.extend(
            [
                f"Scissor family: {data.get('family')}",
                f"Scissor alpha: {data.get('alpha')}",
                f"Scissor lambda: {data.get('lambda')}",
                f"Selected fraction: {data.get('selected_percent')}",
                f"Cutoff reached: {data.get('cutoff_reached')}",
                f"Donor CV blocked: {data.get('donor_cv_blocked')}",
                f"Reliability status: {data.get('reliability_status')}",
                f"Reliability passed: {data.get('reliability_passed')}",
                f"Reliability empirical k/n: {data.get('reliability_empirical_k')}/{data.get('reliability_empirical_n')}",
            ]
        )
    if integration_meta.exists():
        data = json.loads(integration_meta.read_text(encoding="utf-8"))
        key_metadata.extend(
            [
                f"Integrated cells: {data.get('integrated_cells')}",
                f"Donor-level tests completed: {data.get('donor_test_completed')}",
            ]
        )
    if key_metadata:
        lines.extend(["## Key stage metadata", ""])
        lines.extend(f"- {item}" for item in key_metadata)
        lines.append("")
    lodo_metrics = output_dir / "stages" / "04b_deconvolution_lodo" / "lodo_metrics.tsv"
    if lodo_metrics.exists():
        _, rows = _read_table(lodo_metrics, "\t")
        if rows:
            numeric = [
                float(row["observed_pearson"])
                for row in rows
                if row.get("observed_pearson") not in {None, "", "NA"}
            ]
            if numeric:
                lines.extend(
                    [
                        "## Deconvolution LODO",
                        "",
                        f"- Median state Pearson: {sorted(numeric)[len(numeric)//2]:.4f}",
                        "- Interpretation: internal donor-generalizability evidence.",
                        "",
                    ]
                )
    discovery_summary = (
        output_dir / "stages" / "01b_discovery_lodo" / "discovery_lodo_summary.json"
    )
    if discovery_summary.exists():
        discovery_data = json.loads(discovery_summary.read_text(encoding="utf-8"))
        lines.extend(
            [
                "## Discovery LODO",
                "",
                f"- Passed: {discovery_data.get('passed')}",
                f"- Folds with fine states: {discovery_data.get('folds_with_fine_states')}",
                f"- Median signature recovery: {discovery_data.get('median_signature_recovery')}",
                "- Interpretation: custom discovery audit; not external validation.",
                "",
            ]
        )
    evidence_levels = output_dir / "provenance" / "evidence_levels.tsv"
    if evidence_levels.exists():
        lines.extend(
            [
                "## Evidence levels",
                "",
                f"- Table: {evidence_levels}",
                "- E1/E2 are candidate/internal evidence; they do not confirm a new cell type.",
                "",
            ]
        )
    association = output_dir / "stages" / "05_validation" / "validation_association.tsv"
    if association.exists():
        with association.open("r", encoding="utf-8-sig", newline="") as handle:
            rows = list(csv.DictReader(handle, delimiter="\t"))
        if rows:
            lines.extend(
                [
                    "## External validation",
                    "",
                    "| State | Measure | Effect | 95% CI | p | FDR |",
                    "|---|---|---:|---:|---:|---:|",
                ]
            )
            for row in rows[:30]:
                lines.append(
                    "| {state} | {measure} | {effect} | {low} to {high} | {p} | {fdr} |".format(
                        state=row.get("state", ""),
                        measure=row.get("effect_measure", ""),
                        effect=row.get("effect", ""),
                        low=row.get("ci_low", ""),
                        high=row.get("ci_high", ""),
                        p=row.get("p_value", ""),
                        fdr=row.get("fdr", ""),
                    )
                )
    lines.extend(
        [
            "",
            "## Required claim boundary",
            "",
            "- Scissor and cell-level enrichment are association evidence.",
            "- Reliability and stability tests are internal robustness evidence.",
            "- Only non-overlapping external samples/donors support external-validation language.",
            "- Relative fractions and absolute scores must retain their method-specific interpretation.",
            "",
        ]
    )
    path = output_dir / "run_summary.md"
    path.write_text("\n".join(lines), encoding="utf-8")
    return path


def _stage_dir(output_dir: Path, stage: str) -> Path:
    mapping = {
        "reference": "00_reference",
        "scissors": "01_scissors",
        "discovery_lodo": "01b_discovery_lodo",
        "scissor": "02_scissor",
        "integration": "03_integration",
        "deconvolution": "04_deconvolution",
        "deconvolution_lodo": "04b_deconvolution_lodo",
        "validation": "05_validation",
    }
    return output_dir / "stages" / mapping[stage]


def _stage_complete(
    manifest: dict[str, Any], output_dir: Path, stage: str, report: dict[str, Any]
) -> bool:
    return _stage_check(manifest, output_dir, stage, report)["ok"]


def _run_enabled_stage(
    manifest: dict[str, Any],
    output_dir: Path,
    stage: str,
    configs: dict[str, Path],
    logs: Path,
) -> None:
    rscript = str(_get(manifest, "runtime.rscript", "Rscript"))
    if stage == "scissors":
        _run_r_stage(
            rscript,
            "run_scissors.R",
            configs["scissors"],
            _stage_dir(output_dir, "scissors"),
            logs,
        )
    elif stage == "discovery_lodo":
        _run_r_stage(
            rscript,
            "run_discovery_lodo.R",
            configs["discovery_lodo"],
            _stage_dir(output_dir, "discovery_lodo"),
            logs,
        )
    elif stage == "scissor":
        _run_r_stage(
            rscript,
            "run_scissor.R",
            configs["scissor"],
            _stage_dir(output_dir, "scissor"),
            logs,
        )
    elif stage == "integration":
        _run_r_stage(
            rscript,
            "run_integration.R",
            configs["integration"],
            _stage_dir(output_dir, "integration"),
            logs,
        )
    elif stage == "deconvolution":
        deconv = manifest["deconvolution"]
        if deconv["method"] == "cibersortx":
            report_stub = {
                "manifest": str(output_dir),
                "input_paths": {},
            }
            # CIBERSORTx paths were already validated and are resolved by cmd_run.
            raise RuntimeError("internal: CIBERSORTx copy needs the validation report")
        _run_r_stage(
            rscript,
            "run_bayesprism.R",
            configs["deconvolution_scissor_training"],
            _stage_dir(output_dir, "deconvolution") / "scissor_training",
            logs,
        )
        if manifest["workflow"]["run_external_validation"]:
            _run_r_stage(
                rscript,
                "run_bayesprism.R",
                configs["deconvolution_external_validation"],
                _stage_dir(output_dir, "deconvolution") / "external_validation",
                logs,
            )
    elif stage == "deconvolution_lodo":
        _run_r_stage(
            rscript,
            "run_lodo_simulation.R",
            configs["deconvolution_lodo"],
            _stage_dir(output_dir, "deconvolution_lodo"),
            logs,
        )
    elif stage == "validation":
        _run_r_stage(
            rscript,
            "run_validation.R",
            configs["validation"],
            _stage_dir(output_dir, "validation"),
            logs,
        )
    elif stage == "reference":
        _run_r_stage(
            rscript,
            "prepare_reference.R",
            configs["reference"],
            _stage_dir(output_dir, "reference"),
            logs,
        )


def cmd_validate(args: argparse.Namespace) -> int:
    report = validate_manifest(Path(args.manifest), check_files=not args.no_files)
    print(json.dumps(report, indent=2, ensure_ascii=False))
    return 0 if report["ok"] else 1


def cmd_init(args: argparse.Namespace) -> int:
    destination = Path(args.output).resolve()
    if destination.exists() and not args.force:
        raise SystemExit(f"refusing to overwrite existing manifest: {destination}")
    payload = json.loads(
        (ASSET_DIR / "analysis_manifest.example.json").read_text(encoding="utf-8")
    )
    payload["analysis_id"] = args.analysis_id
    payload["output_dir"] = args.output_dir or f"runs/{args.analysis_id}"
    _atomic_json(destination, payload)
    print(destination)
    return 0


def cmd_lock(args: argparse.Namespace) -> int:
    manifest_path = Path(args.manifest).resolve()
    manifest, _, output_dir, report = _require_valid(manifest_path)
    input_paths = {key: Path(value) for key, value in report["input_paths"].items()}
    print(_ensure_lock(manifest_path, manifest, output_dir, input_paths))
    return 0


def cmd_prepare(args: argparse.Namespace) -> int:
    manifest_path = Path(args.manifest).resolve()
    manifest, _, output_dir, report = _require_valid(manifest_path)
    input_paths = {key: Path(value) for key, value in report["input_paths"].items()}
    lock_path = _ensure_lock(manifest_path, manifest, output_dir, input_paths)
    configs = _write_stage_configs(manifest, output_dir, report)
    print(
        json.dumps(
            {
                "lock": str(lock_path),
                "stage_configs": {key: str(value) for key, value in configs.items()},
            },
            indent=2,
            ensure_ascii=False,
        )
    )
    return 0


def cmd_stage_check(args: argparse.Namespace) -> int:
    manifest_path = Path(args.manifest).resolve()
    manifest, _, output_dir, report = _require_valid(manifest_path)
    payload = _stage_check(manifest, output_dir, args.stage, report)
    print(json.dumps(payload, indent=2, ensure_ascii=False))
    return 0 if payload["ok"] else 1


def cmd_run(args: argparse.Namespace) -> int:
    manifest_path = Path(args.manifest).resolve()
    manifest, _, output_dir, report = _require_valid(manifest_path)
    input_paths = {key: Path(value) for key, value in report["input_paths"].items()}
    _ensure_lock(manifest_path, manifest, output_dir, input_paths)
    configs = _write_stage_configs(manifest, output_dir, report)
    logs = output_dir / "logs"
    workflow = manifest["workflow"]
    for stage in STAGES:
        enabled_key = {
            "reference": None,
            "scissors": "run_scissors",
            "discovery_lodo": "run_discovery_lodo",
            "scissor": "run_scissor",
            "integration": "run_integration",
            "deconvolution": "run_deconvolution",
            "deconvolution_lodo": "run_deconvolution_lodo",
            "validation": "run_external_validation",
        }[stage]
        if enabled_key is not None and not workflow[enabled_key]:
            continue
        if _stage_complete(manifest, output_dir, stage, report):
            continue
        if stage == "deconvolution" and manifest["deconvolution"]["method"] == "cibersortx":
            directory = _stage_dir(output_dir, "deconvolution")
            if directory.exists() and any(directory.iterdir()):
                raise RuntimeError(f"partial deconvolution output exists: {directory}")
            _copy_cibersortx(manifest, output_dir, report)
        else:
            target = _stage_dir(output_dir, stage)
            if target.exists() and any(target.iterdir()):
                raise RuntimeError(
                    f"partial {stage} output exists; inspect {target} or use a new output_dir"
                )
            _run_enabled_stage(manifest, output_dir, stage, configs, logs)
        if not _stage_complete(manifest, output_dir, stage, report):
            raise RuntimeError(f"{stage} output contract failed")
    final = _stage_check(manifest, output_dir, "all", report)
    if not final["ok"]:
        print(json.dumps(final, indent=2, ensure_ascii=False))
        raise RuntimeError("one or more enabled stages failed")
    evidence = _write_evidence(manifest, output_dir, final)
    _write_output_hashes(output_dir)
    summary = _write_summary(manifest, output_dir, evidence)
    print(summary)
    return 0


def cmd_figures(args: argparse.Namespace) -> int:
    manifest_path = Path(args.manifest).resolve()
    manifest, base, output_dir, report = _require_valid(manifest_path)
    stage_check = _stage_check(manifest, output_dir, "all", report)
    if not stage_check["ok"]:
        print(json.dumps(stage_check, indent=2, ensure_ascii=False))
        raise RuntimeError("all enabled analysis stages must pass before figure generation")

    figure_config = manifest.get("figures", {})
    plan_value = figure_config.get("plan_path") or str(
        ASSET_DIR / "figure_plan.example.json"
    )
    plan_path = (
        Path(plan_value)
        if Path(plan_value).is_absolute()
        else (base / plan_value).resolve()
    )
    if not plan_path.exists():
        raise RuntimeError(f"figure plan not found: {plan_path}")

    figure_dir = output_dir / "figures"
    if figure_dir.exists() and any(figure_dir.iterdir()):
        raise RuntimeError(
            f"figure output directory is not empty: {figure_dir}; inspect it or use a new output_dir"
        )
    figure_dir.mkdir(parents=True, exist_ok=True)
    config_dir = output_dir / "stage_configs"
    config_dir.mkdir(parents=True, exist_ok=True)
    config_path = config_dir / "06_figures.json"
    payload = {
        "analysis_id": manifest["analysis_id"],
        "manifest_sha256": _sha256(manifest_path),
        "manifest_path": str(manifest_path),
        "script_sha256": _script_hash("make_paper_figures.R"),
        "run_dir": str(output_dir),
        "output_dir": str(figure_dir),
        "plan_path": str(plan_path),
    }
    _atomic_json(config_path, payload)

    rscript_requested = str(_get(manifest, "runtime.rscript", "Rscript"))
    rscript = (
        str(Path(rscript_requested).resolve())
        if Path(rscript_requested).exists()
        else shutil.which(rscript_requested)
    )
    if not rscript:
        raise RuntimeError("Rscript executable not found for figure generation")
    command = [
        rscript,
        str(SCRIPT_DIR / "make_paper_figures.R"),
        "--config",
        str(config_path),
    ]
    result = subprocess.run(command, capture_output=True, text=True, check=False)
    (output_dir / "logs").mkdir(parents=True, exist_ok=True)
    (output_dir / "logs" / "06_figures.log").write_text(
        (result.stdout or "") + ("\n" + result.stderr if result.stderr else ""),
        encoding="utf-8",
    )
    if result.returncode != 0:
        raise RuntimeError(result.stderr or result.stdout or "figure generation failed")

    verify = subprocess.run(
        [
            sys.executable,
            str(SCRIPT_DIR / "verify_figure_outputs.py"),
            "--figure-dir",
            str(figure_dir),
        ],
        capture_output=True,
        text=True,
        check=False,
    )
    if verify.returncode != 0:
        raise RuntimeError(verify.stderr or verify.stdout or "figure verification failed")
    tables = subprocess.run(
        [
            sys.executable,
            str(SCRIPT_DIR / "make_paper_tables.py"),
            "--run-dir",
            str(output_dir),
            "--output-dir",
            str(figure_dir / "tables"),
            "--manifest",
            str(manifest_path),
        ],
        capture_output=True,
        text=True,
        check=False,
    )
    if tables.returncode != 0:
        raise RuntimeError(tables.stderr or tables.stdout or "paper table generation failed")
    table_verify = subprocess.run(
        [
            sys.executable,
            str(SCRIPT_DIR / "verify_table_outputs.py"),
            "--table-dir",
            str(figure_dir / "tables"),
        ],
        capture_output=True,
        text=True,
        check=False,
    )
    if table_verify.returncode != 0:
        raise RuntimeError(
            table_verify.stderr or table_verify.stdout or "paper table verification failed"
        )
    _write_output_hashes(output_dir)
    print(verify.stdout)
    return 0


def cmd_grouped_cv(args: argparse.Namespace) -> int:
    manifest_path = Path(args.manifest).resolve()
    manifest, base, output_dir, report = _require_valid(manifest_path)
    scissor_inputs = output_dir / "stages" / "02_scissor" / "Scissor_inputs.RData"
    donor_map = output_dir / "stages" / "02_scissor" / "scissor_sample_donor_map.tsv"
    if not scissor_inputs.exists() or not donor_map.exists():
        raise RuntimeError(
            "grouped-CV audit requires completed Scissor stage inputs and donor map"
        )
    custom_script = _get(manifest, "scissor.custom_grouped_cv_script", None)
    script_path = (
        (base / custom_script).resolve()
        if custom_script
        else (SCRIPT_DIR / "scissor_grouped_cv_audit.R").resolve()
    )
    if not script_path.exists():
        raise RuntimeError(f"grouped-CV script not found: {script_path}")
    output_dir_stage = output_dir / "stages" / "02b_grouped_cv_audit"
    if output_dir_stage.exists() and any(output_dir_stage.iterdir()):
        raise RuntimeError(f"grouped-CV output directory is not empty: {output_dir_stage}")
    output_dir_stage.mkdir(parents=True, exist_ok=True)
    config_dir = output_dir / "stage_configs"
    config_dir.mkdir(parents=True, exist_ok=True)
    config_path = config_dir / "02b_grouped_cv_audit.json"
    payload = {
        "analysis_id": manifest["analysis_id"],
        "manifest_sha256": _sha256(manifest_path),
        "script_sha256": _sha256(script_path),
        "scissor_inputs": str(scissor_inputs),
        "donor_map_path": str(donor_map),
        "output_dir": str(output_dir_stage),
        "random_seed": manifest.get("seed", 312),
        "grouped_cv_folds": manifest.get("scissor", {}).get("grouped_cv_folds", 3),
        "alpha": manifest.get("scissor", {}).get("alpha"),
        "cutoff": manifest.get("scissor", {}).get("cutoff", 0.2),
        "family": manifest.get("outcome", {}).get("family"),
    }
    _atomic_json(config_path, payload)
    rscript_requested = str(_get(manifest, "runtime.rscript", "Rscript"))
    rscript = (
        str(Path(rscript_requested).resolve())
        if Path(rscript_requested).exists()
        else shutil.which(rscript_requested)
    )
    if not rscript:
        raise RuntimeError("Rscript executable not found for grouped-CV audit")
    result = subprocess.run(
        [rscript, str(script_path), "--config", str(config_path)],
        capture_output=True,
        text=True,
        cwd=str(SKILL_DIR),
        check=False,
    )
    (output_dir / "logs").mkdir(parents=True, exist_ok=True)
    (output_dir / "logs" / "02b_grouped_cv_audit.log").write_text(
        (result.stdout or "") + ("\n" + result.stderr if result.stderr else ""),
        encoding="utf-8",
    )
    if result.returncode != 0:
        raise RuntimeError(result.stderr or result.stdout or "grouped-CV audit failed")
    _write_output_hashes(output_dir)
    print(output_dir_stage)
    return 0


def cmd_doctor(args: argparse.Namespace) -> int:
    rscript = "Rscript"
    manifest = None
    if args.manifest:
        manifest, _, _ = _load_manifest(Path(args.manifest))
        rscript = str(_get(manifest, "runtime.rscript", "Rscript"))
    rscript_path = shutil.which(rscript)
    packages = [
        "jsonlite",
        "Seurat",
        "SeuratObject",
        "SCISSORS",
        "Scissor",
        "BayesPrism",
        "survival",
        "Matrix",
        "preprocessCore",
        "cluster",
    ]
    required_packages = {
        "jsonlite",
        "Seurat",
        "SeuratObject",
        "Matrix",
        "survival",
    }
    if manifest:
        if _get(manifest, "workflow.run_scissors", False):
            required_packages.update({"SCISSORS", "cluster"})
        if _get(manifest, "workflow.run_scissor", False):
            required_packages.update({"Scissor", "preprocessCore"})
        if _get(manifest, "workflow.run_deconvolution", False):
            required_packages.add("BayesPrism")
    status = {package: "not_checked (Rscript unavailable)" for package in packages}
    r_version = None
    if rscript_path:
        base = subprocess.run(
            [rscript_path, "-e", "cat(R.version.string)"],
            capture_output=True,
            text=True,
            check=False,
        )
        r_version = (base.stdout or base.stderr).strip() or None
        expression = (
            "pkgs <- c("
            + ",".join(json.dumps(package) for package in packages)
            + "); ok <- vapply(pkgs, requireNamespace, logical(1), quietly=TRUE); "
              "cat(jsonlite::toJSON(as.list(setNames(ok,pkgs)), auto_unbox=TRUE))"
        )
        probe = subprocess.run(
            [rscript_path, "-e", expression],
            capture_output=True,
            text=True,
            check=False,
        )
        if probe.returncode == 0:
            try:
                parsed = json.loads(probe.stdout)
                status = {
                    package: "available" if parsed.get(package) else "missing"
                    for package in packages
                }
            except json.JSONDecodeError:
                pass
    report = {
        "ok": bool(rscript_path)
        and all(
            status.get(package) == "available" for package in required_packages
        ),
        "python": sys.version.split()[0],
        "rscript_requested": rscript,
        "rscript_path": rscript_path,
        "r_version": r_version,
        "packages": status,
        "required_packages": sorted(required_packages),
    }
    print(json.dumps(report, indent=2))
    return 0 if report["ok"] else 1


def _self_test_manifest(root: Path) -> Path:
    rows = "\n".join(
        f"g{index},{index},{index + 1},{index + 2}" for index in range(1, 102)
    )
    (root / "single_cell.rds").write_bytes(b"rds-placeholder")
    (root / "training_bulk.csv").write_text(
        "gene_id,T1,T2,T3\n" + rows + "\n", encoding="utf-8"
    )
    external_rows = "\n".join(
        f"g{index},{index},{index + 1},{index + 2}" for index in range(1, 102)
    )
    (root / "external_bulk.csv").write_text(
        "gene_id,E1,E2,E3\n" + external_rows + "\n", encoding="utf-8"
    )
    (root / "training_phenotype.csv").write_text(
        "sample_id,donor_id,time,status\nT1,PT1,5,1\nT2,PT2,6,0\nT3,PT3,7,1\n",
        encoding="utf-8",
    )
    (root / "external_phenotype.csv").write_text(
        "sample_id,donor_id,time,status\nE1,PE1,5,1\nE2,PE2,6,0\nE3,PE3,7,1\n",
        encoding="utf-8",
    )
    manifest = json.loads(
        (ASSET_DIR / "analysis_manifest.example.json").read_text(encoding="utf-8")
    )
    manifest["analysis_id"] = "self-test"
    manifest["output_dir"] = "run"
    manifest["project"] = {
        "organism": "Homo sapiens",
        "tissue_or_compartment": "synthetic_fixture",
        "assay": "scRNA-seq",
    }
    manifest["inputs"]["single_cell_rds"] = "single_cell.rds"
    manifest["tables"].update(
        {
            "scissor_bulk": "training_bulk.csv",
            "scissor_phenotype": "training_phenotype.csv",
            "external_bulk": "external_bulk.csv",
            "external_phenotype": "external_phenotype.csv",
        }
    )
    manifest["cells"]["discovery_donor_ids"] = ["PT1", "PT2", "PT3"]
    manifest["workflow"]["run_discovery_lodo"] = False
    manifest["workflow"]["run_deconvolution"] = True
    manifest["workflow"]["run_deconvolution_lodo"] = False
    manifest["workflow"]["run_lodo_benchmark"] = False
    manifest["workflow"]["run_external_validation"] = True
    path = root / "manifest.json"
    _atomic_json(path, manifest)
    return path


def cmd_self_test(_: argparse.Namespace) -> int:
    with tempfile.TemporaryDirectory(prefix="ssa-selftest-") as temp:
        root = Path(temp)
        manifest_path = _self_test_manifest(root)
        valid = validate_manifest(manifest_path, check_files=True)
        overlap = json.loads(manifest_path.read_text(encoding="utf-8"))
        overlap["tables"]["external_bulk"] = "training_bulk.csv"
        overlap["tables"]["external_phenotype"] = "training_phenotype.csv"
        overlap_path = root / "overlap.json"
        _atomic_json(overlap_path, overlap)
        overlap_report = validate_manifest(overlap_path, check_files=True)
        source_drift = json.loads(manifest_path.read_text(encoding="utf-8"))
        source_drift["source_lock"]["scissors"] = "0" * 40
        source_drift_path = root / "source_drift.json"
        _atomic_json(source_drift_path, source_drift)
        source_drift_report = validate_manifest(source_drift_path, check_files=True)
        scissors_only = json.loads(manifest_path.read_text(encoding="utf-8"))
        scissors_only.update(
            {
                "analysis_id": "scissors-only",
                "output_dir": "run-scissors",
            }
        )
        scissors_only["workflow"].update(
            {
                "run_scissors": True,
                "run_scissor": False,
                "run_integration": False,
                "run_deconvolution": False,
                "run_lodo_benchmark": False,
                "run_external_validation": False,
            }
        )
        scissors_only_path = root / "scissors_only.json"
        _atomic_json(scissors_only_path, scissors_only)
        scissors_only_report = validate_manifest(scissors_only_path, check_files=True)
        scissor_only = json.loads(manifest_path.read_text(encoding="utf-8"))
        scissor_only.update(
            {
                "analysis_id": "scissor-only",
                "output_dir": "run-scissor",
            }
        )
        scissor_only["workflow"].update(
            {
                "run_scissors": False,
                "run_scissor": True,
                "scissor_reference_mode": "source_object",
                "run_integration": False,
                "run_deconvolution": False,
                "run_lodo_benchmark": False,
                "run_external_validation": False,
            }
        )
        scissor_only_path = root / "scissor_only.json"
        _atomic_json(scissor_only_path, scissor_only)
        scissor_only_report = validate_manifest(scissor_only_path, check_files=True)
        manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
        output_dir = root / "run"
        report = valid
        paths = {key: Path(value) for key, value in report["input_paths"].items()}
        lock_path = _ensure_lock(manifest_path, manifest, output_dir, paths)
        configs = _write_stage_configs(manifest, output_dir, report)
        configs_ok = lock_path.exists() and all(path.exists() for path in configs.values())
        manifest_sha = _sha256(manifest_path)
        meta = {
            "status": "complete",
            "analysis_id": manifest["analysis_id"],
            "manifest_sha256": manifest_sha,
        }
        reference_dir = output_dir / "stages" / "00_reference"
        reference_dir.mkdir(parents=True, exist_ok=True)
        (reference_dir / "reference_object.rds").write_bytes(b"rds")
        _atomic_json(reference_dir / "stage_metadata.json", meta)
        scissors_dir = output_dir / "stages" / "01_scissors"
        scissors_dir.mkdir(parents=True, exist_ok=True)
        (scissors_dir / "scissors_object.rds").write_bytes(b"rds")
        (scissors_dir / "silhouette_scores.csv").write_text(
            "broad_cluster,mean_silhouette\n0,0.2\n1,0.4\n", encoding="utf-8"
        )
        (scissors_dir / "silhouette_cells.tsv").write_text(
            "cell_id\tbroad_cluster\tsilhouette\nc1\t0\t0.2\n", encoding="utf-8"
        )
        (scissors_dir / "scissors_grid_audit.tsv").write_text(
            "candidate_scope\tk\tresolution\tseed\tcluster_count\tsilhouette_score\tcutoff_score\teligible_by_cutoff\tbest_unconstrained\tbest_eligible\tmatches_official_selection\tgrid_order\ttie_count\torder_sensitive\ttie_member_parameters\tselection_status\tselected_by_grid\tselected_k\tselected_resolution\tselected_score\tscore_source\n"
            "cluster:0\t10\t0.2\t312\t2\t0.3\t0.25\tTRUE\tTRUE\tTRUE\tTRUE\t1\t1\tFALSE\tk=10;resolution=0.2\tselected\tTRUE\t10\t0.2\t0.3\tofficial_rerun\n",
            encoding="utf-8",
        )
        (scissors_dir / "scissors_official_selected_trace.tsv").write_text(
            "candidate_scope\tselected_k\tselected_resolution\tselected_score\n"
            "0\t10\t0.2\t0.3\n",
            encoding="utf-8",
        )
        (scissors_dir / "silhouette_barcode_audit.tsv").write_text(
            "cell_id\tpca_row_id\tobject_cluster\tsilhouette_cluster\texpected_silhouette_cluster\tbarcode_match\tcluster_match\n"
            "c1\tc1\t0\t0\t0\tTRUE\tTRUE\n",
            encoding="utf-8",
        )
        (scissors_dir / "fine_states.csv").write_text(
            "cell_id,broad_cluster,cell_type,scissors_state,donor_id\n"
            "c1,0,T cell,state_a,PT1\n",
            encoding="utf-8",
        )
        (scissors_dir / "markers.csv").write_text("gene,cluster\ng1,state_a\n")
        (scissors_dir / "marker_donor_support.tsv").write_text(
            "state\tgene\tdirection\tn_donors_evaluated\tn_donors_supporting\tsupport_fraction\tmedian_effect\tsignature_tier\n"
            "state_a\tg1\tup\t1\t1\t1\t1.2\tdonor_supported\n",
            encoding="utf-8",
        )
        (scissors_dir / "donor_marker_pseudobulk.tsv").write_text(
            "state\tgene\tdirection\tdonor_id\tn_state_cells\tn_other_cells\tstate_mean\tother_mean\teffect\tsupporting\n"
            "state_a\tg1\tup\tPT1\t1\t1\t1.2\t0.2\t1.0\tTRUE\n",
            encoding="utf-8",
        )
        (scissors_dir / "state_marker_annotation.tsv").write_text(
            "state\tgene\tdirection\teffect\tp_adj\tsource\n"
            "state_a\tg1\tup\t1.2\t0.01\tSCISSORS_FindSpecificMarkers\n",
            encoding="utf-8",
        )
        (scissors_dir / "state_donor_summary.tsv").write_text(
            "donor_id\tscissors_state\tn_cells_state_in_donor\nPT1\tstate_a\t1\n"
        )
        (scissors_dir / "scissors_embeddings.tsv").write_text(
            "cell_id\tembedding_name\tembedding_1\tembedding_2\tbroad_cluster\tscissors_state\tdonor_id\n"
            "c1\tumap\t0.1\t0.2\t0\tstate_a\tPT1\n",
            encoding="utf-8",
        )
        (scissors_dir / "signature_definition.tsv").write_text(
            "state\tgene\tdirection\teffect\tp_adj\tsource\n"
            "state_a\tg1\tup\t1.2\t0.01\tSCISSORS_FindSpecificMarkers\n",
            encoding="utf-8",
        )
        (scissors_dir / "stability_summary.csv").write_text(
            "run_name,run_type,seed,adjusted_rand_index,normalized_mutual_info,median_state_jaccard,fraction_states_passing_jaccard\n"
            "seed_412,seed,412,0.8,0.85,0.9,1.0\n",
            encoding="utf-8",
        )
        (scissors_dir / "state_jaccard.csv").write_text(
            "run_name,run_type,seed,baseline_state,comparison_state,baseline_n,comparison_n,jaccard,match_status\n"
            "seed_412,seed,412,state_a,state_a,1,1,0.9,matched\n",
            encoding="utf-8",
        )
        (scissors_dir / "state_jaccard_pairs.csv").write_text(
            "run_name,run_type,seed,baseline_state,comparison_state,baseline_n,comparison_n,jaccard,pair_scope\n"
            "seed_412,seed,412,state_a,state_a,1,1,0.9,all_pairs\n",
            encoding="utf-8",
        )
        (scissors_dir / "state_stability.csv").write_text(
            "baseline_state,n_runs_expected,n_runs_observed,n_runs_matched,n_runs_passing,run_fraction_passing,median_jaccard,q25_jaccard,q75_jaccard,min_jaccard,state_stability_passed\n"
            "state_a,1,1,1,1,1.0,0.9,0.9,0.9,0.9,TRUE\n",
            encoding="utf-8",
        )
        _atomic_json(scissors_dir / "stage_metadata.json", {**meta, "stability_passed": True})

        scissor_dir = output_dir / "stages" / "02_scissor"
        scissor_dir.mkdir(parents=True, exist_ok=True)
        (scissor_dir / "scissor_cell_labels.csv").write_text(
            "cell_id,scissor\nc1,Scissor+\n", encoding="utf-8"
        )
        (scissor_dir / "scissor_coefficients.csv").write_text(
            "cell_id,coefficient\nc1,0.5\n", encoding="utf-8"
        )
        (scissor_dir / "scissor_alpha_trace.tsv").write_text(
            "alpha\tscissor_positive\tscissor_negative\tselected_fraction\tsource\n"
            "0.1\t1\t0\t1.0\tofficial_console\n",
            encoding="utf-8",
        )
        (scissor_dir / "scissor_sample_donor_map.tsv").write_text(
            "sample_id\tdonor_id\nT1\tPT1\nT2\tPT2\nT3\tPT3\n",
            encoding="utf-8",
        )
        _atomic_json(
            scissor_dir / "scissor_donor_cv_audit.json",
            {
                "donor_independence_verified": True,
                "repeated_donors": [],
                "official_lambda_cv_unit": "bulk_sample",
                "official_reliability_cv_unit": "bulk_sample",
            },
        )
        _atomic_json(
            scissor_dir / "barcode_alignment.json",
            {
                "passed": True,
                "saved_x_cell_order_identical": True,
                "coefficient_signs_match_selected_ids": True,
            },
        )
        _atomic_json(
            scissor_dir / "reliability_test.json",
            {
                "performed": True,
                "passed": True,
                "p_value": 0.01,
                "empirical_favorable_count_k": 1,
                "empirical_denominator_n": 100,
            },
        )
        _atomic_json(scissor_dir / "stage_metadata.json", meta)

        integration_dir = output_dir / "stages" / "03_integration"
        integration_dir.mkdir(parents=True, exist_ok=True)
        _atomic_json(integration_dir / "barcode_audit.json", {"passed": True})
        (integration_dir / "state_scissor_counts.tsv").write_text(
            "scissors_state\tscissor\tn_cells\nstate_a\tScissor+\t1\n"
        )
        (integration_dir / "donor_state_summary.tsv").write_text(
            "donor_id\tscissors_state\tpositive_fraction\nPT1\tstate_a\t1\n"
        )
        (integration_dir / "donor_stats.tsv").write_text(
            "scissors_state\tselection_class\teffect\tp_value\tfdr\nstate_a\tpositive_fraction\t0.2\t0.1\t0.1\n"
        )
        _atomic_json(
            integration_dir / "stage_metadata.json",
            {**meta, "donor_test_completed": True},
        )

        deconv_root = output_dir / "stages" / "04_deconvolution"
        for cohort, samples in (
            ("scissor_training", ("T1", "T2", "T3")),
            ("external_validation", ("E1", "E2", "E3")),
        ):
            directory = deconv_root / cohort
            directory.mkdir(parents=True, exist_ok=True)
            rows = "sample_id\tstate_a\tstate_b\n" + "\n".join(
                f"{sample}\t0.6\t0.4" for sample in samples
            ) + "\n"
            (directory / "fractions_state_first.tsv").write_text(rows)
            (directory / "fractions_type_final.tsv").write_text(rows)
            _atomic_json(directory / "deconvolution_metadata.json", meta)
        lodo_dir = deconv_root / "lodo"
        lodo_dir.mkdir(parents=True, exist_ok=True)
        (lodo_dir / "lodo_predictions.tsv").write_text(
            "held_out_donor\tmixture\tstate\ttruth_fraction\tpredicted_fraction\nPT1\t1\tstate_a\t0.6\t0.58\n"
        )
        (lodo_dir / "lodo_metrics.tsv").write_text(
            "state\tobserved_pearson\trmse\tmae\tbias\n"
            "state_a\t0.9\t0.02\t0.01\t0.0\n"
        )
        _atomic_json(lodo_dir / "lodo_summary.json", {"passed": True})
        _atomic_json(lodo_dir / "stage_metadata.json", meta)

        validation_dir = output_dir / "stages" / "05_validation"
        validation_dir.mkdir(parents=True, exist_ok=True)
        (validation_dir / "validation_association.tsv").write_text(
            "state\teffect_measure\teffect\tp_value\tfdr\nstate_a\todds_ratio\t1.2\t0.01\t0.01\n"
        )
        _atomic_json(validation_dir / "validation_stage_metadata.json", meta)
        stage_contract = _stage_check(manifest, output_dir, "all", report)
        evidence = _write_evidence(manifest, output_dir, stage_contract)
        result = {
            "valid_manifest_passes": valid["ok"],
            "overlap_manifest_fails": not overlap_report["ok"],
            "source_drift_fails": not source_drift_report["ok"],
            "scissors_only_passes": scissors_only_report["ok"],
            "scissor_only_passes": scissor_only_report["ok"],
            "lock_and_stage_configs_pass": configs_ok,
            "stage_contract_passes": stage_contract["ok"],
            "evidence_has_external_bulk": evidence["evidence"]["external_bulk"],
            "valid_errors": valid["errors"],
            "overlap_errors": overlap_report["errors"],
            "scissors_only_errors": scissors_only_report["errors"],
            "scissor_only_errors": scissor_only_report["errors"],
            "stage_errors": stage_contract["stages"],
        }
        print(json.dumps(result, indent=2, ensure_ascii=False))
        return 0 if all(
            (
                result["valid_manifest_passes"],
                result["overlap_manifest_fails"],
                result["source_drift_fails"],
                result["scissors_only_passes"],
                result["scissor_only_passes"],
                result["lock_and_stage_configs_pass"],
                result["stage_contract_passes"],
                result["evidence_has_external_bulk"],
            )
        ) else 1


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="command", required=True)
    validate = sub.add_parser("validate")
    validate.add_argument("--manifest", required=True)
    validate.add_argument("--no-files", action="store_true")
    validate.set_defaults(func=cmd_validate)
    init = sub.add_parser("init")
    init.add_argument("--output", required=True)
    init.add_argument("--analysis-id", required=True)
    init.add_argument("--output-dir")
    init.add_argument("--force", action="store_true")
    init.set_defaults(func=cmd_init)
    lock = sub.add_parser("lock")
    lock.add_argument("--manifest", required=True)
    lock.set_defaults(func=cmd_lock)
    prepare = sub.add_parser("prepare")
    prepare.add_argument("--manifest", required=True)
    prepare.set_defaults(func=cmd_prepare)
    run = sub.add_parser("run")
    run.add_argument("--manifest", required=True)
    run.set_defaults(func=cmd_run)
    figures = sub.add_parser("figures")
    figures.add_argument("--manifest", required=True)
    figures.set_defaults(func=cmd_figures)
    grouped_cv = sub.add_parser("grouped-cv")
    grouped_cv.add_argument("--manifest", required=True)
    grouped_cv.set_defaults(func=cmd_grouped_cv)
    check = sub.add_parser("stage-check")
    check.add_argument("--manifest", required=True)
    check.add_argument("--stage", choices=(*STAGES, "all"), default="all")
    check.set_defaults(func=cmd_stage_check)
    doctor = sub.add_parser("doctor")
    doctor.add_argument("--manifest")
    doctor.set_defaults(func=cmd_doctor)
    self_test = sub.add_parser("self-test")
    self_test.set_defaults(func=cmd_self_test)
    return parser


def main() -> int:
    args = build_parser().parse_args()
    try:
        return int(args.func(args))
    except (KeyError, OSError, RuntimeError, TypeError, ValueError) as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 2


if __name__ == "__main__":
    raise SystemExit(main())
