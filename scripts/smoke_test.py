#!/usr/bin/env python3
"""Dependency-free smoke tests for the Python orchestration helpers."""

from __future__ import annotations

import csv
import json
import subprocess
import sys
import tempfile
from pathlib import Path


SCRIPT_DIR = Path(__file__).resolve().parent
TEST_DIR = SCRIPT_DIR.parent / "tests"


def run(command: list[str]) -> subprocess.CompletedProcess[str]:
    result = subprocess.run(command, capture_output=True, text=True, check=False)
    if result.returncode != 0:
        raise RuntimeError(
            f"command failed ({result.returncode}): {' '.join(command)}\n"
            f"{result.stdout}\n{result.stderr}"
        )
    return result


def r_delimiters_balanced(path: Path) -> bool:
    text = path.read_text(encoding="utf-8")
    stack: list[tuple[str, int]] = []
    pairs = {")": "(", "}": "{", "]": "["}
    quote: str | None = None
    escaped = False
    comment = False
    line = 1
    for character in text:
        if character == "\n":
            line += 1
            comment = False
            continue
        if comment:
            continue
        if quote is not None:
            if escaped:
                escaped = False
            elif character == "\\":
                escaped = True
            elif character == quote:
                quote = None
            continue
        if character == "#":
            comment = True
        elif character in {"'", '"'}:
            quote = character
        elif character in "({[":
            stack.append((character, line))
        elif character in ")}]":
            if not stack or stack[-1][0] != pairs[character]:
                return False
            stack.pop()
    return not stack and quote is None


def main() -> int:
    guard = run([sys.executable, str(SCRIPT_DIR / "pipeline_guard.py"), "self-test"])
    guard_result = json.loads(guard.stdout)

    with tempfile.TemporaryDirectory(prefix="ssd-import-test-") as temp:
        root = Path(temp)
        initialized_manifest = root / "analysis_manifest.json"
        run(
            [
                sys.executable,
                str(SCRIPT_DIR / "pipeline_guard.py"),
                "init",
                "--output",
                str(initialized_manifest),
                "--analysis-id",
                "smoke-study",
            ]
        )
        initialized = json.loads(initialized_manifest.read_text(encoding="utf-8"))
        schema = json.loads(
            (SCRIPT_DIR.parent / "assets" / "analysis_manifest.schema.json").read_text(
                encoding="utf-8"
            )
        )
        init_ok = (
            initialized["schema_version"] == "3.0"
            and initialized["analysis_id"] == "smoke-study"
            and schema["properties"]["schema_version"]["const"] == "3.0"
        )
        source = root / "fractions.csv"
        with source.open("w", encoding="utf-8", newline="") as handle:
            writer = csv.writer(handle)
            writer.writerow(["sample_id", "state_a", "state_b"])
            writer.writerow(["V1", "0.7", "0.3"])
            writer.writerow(["V2", "0.2", "0.8"])
        target = root / "stage" / "fractions_state_first.tsv"
        run(
            [
                sys.executable,
                str(SCRIPT_DIR / "import_fractions.py"),
                "--input",
                str(source),
                "--output",
                str(target),
                "--cohort",
                "external_validation",
                "--mode",
                "relative",
            ]
        )
        with target.open("r", encoding="utf-8", newline="") as handle:
            rows = list(csv.DictReader(handle, delimiter="\t"))
        metadata = json.loads(
            (target.parent / "deconvolution_metadata.json").read_text(encoding="utf-8")
        )
        import_ok = (
            len(rows) == 2
            and rows[0]["state_a"] == "0.7"
            and metadata["status"] == "complete"
            and metadata["cohort"] == "external_validation"
        )

        absolute_source = root / "absolute.csv"
        with absolute_source.open("w", encoding="utf-8", newline="") as handle:
            writer = csv.writer(handle)
            writer.writerow(["sample_id", "state_a", "state_b", "RMSE", "P-value"])
            writer.writerow(["E1", "120", "40", "0.04", "0.01"])
        absolute_target = root / "absolute" / "absolute_scores_state_first.tsv"
        run(
            [
                sys.executable,
                str(SCRIPT_DIR / "import_fractions.py"),
                "--input",
                str(absolute_source),
                "--output",
                str(absolute_target),
                "--cohort",
                "external_validation",
                "--mode",
                "absolute",
            ]
        )
        absolute_metadata = json.loads(
            (absolute_target.parent / "deconvolution_metadata.json").read_text(
                encoding="utf-8"
            )
        )
        absolute_ok = (
            absolute_metadata["output_mode"] == "absolute"
            and (absolute_target.parent / "quality_metrics.tsv").exists()
        )

    result = {
        "pipeline_guard_self_test": guard_result,
        "fraction_import": {
            "ok": import_ok,
            "metadata_status": metadata["status"],
            "row_count": len(rows),
        },
        "manifest_initialization": {"ok": init_ok},
        "absolute_import": {
            "ok": absolute_ok,
            "output_mode": absolute_metadata["output_mode"],
        },
    }
    r_syntax = {
        path.name: r_delimiters_balanced(path)
        for path in sorted(SCRIPT_DIR.glob("*.R"))
    }
    result["r_delimiter_balance"] = r_syntax
    r_test_syntax = {
        path.name: r_delimiters_balanced(path)
        for path in sorted(TEST_DIR.glob("*.R"))
    }
    result["r_test_delimiter_balance"] = r_test_syntax
    python_files = sorted(SCRIPT_DIR.glob("*.py"))
    for path in python_files:
        compile(path.read_text(encoding="utf-8"), str(path), "exec")
    result["python_compile"] = {
        path.name: True for path in python_files
    }
    print(json.dumps(result, indent=2, ensure_ascii=False))
    return (
        0
        if guard_result.get("stage_contract_passes")
        and guard_result.get("lock_and_stage_configs_pass")
        and import_ok
        and absolute_ok
        and init_ok
        and all(r_syntax.values())
        and all(r_test_syntax.values())
        and all(result["python_compile"].values())
        else 1
    )


if __name__ == "__main__":
    raise SystemExit(main())
