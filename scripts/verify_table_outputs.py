#!/usr/bin/env python3
"""Verify source-traced TSV/LaTeX table outputs."""

from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--table-dir", required=True)
    args = parser.parse_args()
    table_dir = Path(args.table_dir).resolve()
    manifest_path = table_dir / "table_manifest.json"
    if not manifest_path.exists():
        raise SystemExit(f"missing table manifest: {manifest_path}")
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    errors = []
    for table in manifest.get("tables", []):
        for key in ("tsv", "tex"):
            path = Path(table.get(key, ""))
            if not path.exists() or path.stat().st_size == 0:
                errors.append(f"{table.get('id')}: missing/empty {path}")
        source = Path(table.get("source", ""))
        if not source.exists():
            errors.append(f"{table.get('id')}: missing source {source}")
        elif sha256(source) != table.get("source_sha256"):
            errors.append(f"{table.get('id')}: source hash mismatch {source}")
        if not isinstance(table.get("row_count"), int):
            errors.append(f"{table.get('id')}: row_count is not recorded")
    manifest["verification"] = {
        "status": "passed" if not errors else "failed",
        "errors": errors,
    }
    manifest_path.write_text(
        json.dumps(manifest, indent=2, ensure_ascii=False) + "\n",
        encoding="utf-8",
    )
    print(json.dumps(manifest["verification"], indent=2, ensure_ascii=False))
    return 0 if not errors else 1


if __name__ == "__main__":
    raise SystemExit(main())
