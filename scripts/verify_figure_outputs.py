#!/usr/bin/env python3
"""Verify figure files, source provenance, and manifest completeness."""

from __future__ import annotations

import argparse
import hashlib
import json
import shutil
import subprocess
import xml.etree.ElementTree as ET
from datetime import datetime, timezone
from pathlib import Path


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--figure-dir", required=True)
    parser.add_argument(
        "--render-review",
        choices=("pending", "passed"),
        default="pending",
        help="Set to passed only after visually inspecting every rendered figure.",
    )
    parser.add_argument("--reviewer")
    args = parser.parse_args()

    figure_dir = Path(args.figure_dir).resolve()
    manifest_path = figure_dir / "figure_manifest.json"
    if not manifest_path.exists():
        raise SystemExit(f"missing figure manifest: {manifest_path}")
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    errors: list[str] = []
    warnings: list[str] = []

    for index, source in enumerate(manifest.get("sources", [])):
        path = Path(source["path"])
        if not path.exists():
            errors.append(f"missing source[{index}]: {path}")
            continue
        source["sha256"] = sha256(path)
        source["size_bytes"] = path.stat().st_size

    for figure in manifest.get("figures", []):
        figure_id = figure.get("id", "<unknown>")
        for key in ("path_pdf", "path_svg"):
            raw = figure.get(key)
            if not raw:
                errors.append(f"{figure_id}: missing {key}")
                continue
            path = Path(raw)
            if not path.exists() or path.stat().st_size == 0:
                errors.append(f"{figure_id}: missing/empty {path}")
                continue
            if key == "path_pdf":
                if not path.read_bytes()[:5] == b"%PDF-":
                    errors.append(f"{figure_id}: {path} is not a PDF")
                if b"/Subtype /Image" in path.read_bytes() and b"/Font" not in path.read_bytes():
                    warnings.append(f"{figure_id}: PDF appears raster-only; inspect vector text")
            else:
                try:
                    root = ET.parse(path).getroot()
                    if not root.tag.lower().endswith("svg"):
                        errors.append(f"{figure_id}: {path} is not SVG")
                except ET.ParseError as exc:
                    errors.append(f"{figure_id}: invalid SVG: {exc}")
        if not str(figure.get("caption", "")).strip():
            errors.append(f"{figure_id}: caption is missing")
        if not figure.get("analysis_unit"):
            errors.append(f"{figure_id}: analysis_unit is missing")
        if not figure.get("n"):
            errors.append(f"{figure_id}: n is missing")
        if not figure.get("data_sources"):
            errors.append(f"{figure_id}: data_sources are missing")
        if args.render_review == "passed" and not args.reviewer:
            errors.append("--reviewer is required when --render-review=passed")

    if not manifest.get("figures"):
        errors.append("no figures were generated")

    if args.render_review == "passed" and not errors:
        for figure in manifest["figures"]:
            figure["render_review"] = "passed"
            figure["visual_reviewer"] = args.reviewer

    manifest["verification"] = {
        "status": "passed" if not errors else "failed",
        "source_hashes_recorded": not any(
            message.startswith("missing source") for message in errors
        ),
        "render_review": args.render_review,
        "reviewer": args.reviewer,
        "warnings": warnings,
        "errors": errors,
        "checked_at_utc": datetime.now(timezone.utc).isoformat(),
    }
    manifest_path.write_text(
        json.dumps(manifest, indent=2, ensure_ascii=False) + "\n", encoding="utf-8"
    )

    pdftoppm = shutil.which("pdftoppm")
    render_note = (
        "pdftoppm available; render each PDF and inspect at final print size"
        if pdftoppm
        else "pdftoppm unavailable; open PDF/SVG in a vector viewer and inspect manually"
    )
    review = {
        "status": args.render_review,
        "reviewer": args.reviewer,
        "instructions": [
            render_note,
            "Check clipping, overlap, unreadable labels, grayscale distinction, and caption-data agreement.",
            "Set --render-review passed only after this inspection.",
        ],
        "errors": errors,
        "warnings": warnings,
    }
    (figure_dir / "render_review.json").write_text(
        json.dumps(review, indent=2, ensure_ascii=False) + "\n", encoding="utf-8"
    )
    print(json.dumps(review, indent=2, ensure_ascii=False))
    return 0 if not errors else 1


if __name__ == "__main__":
    raise SystemExit(main())
