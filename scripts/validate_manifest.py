#!/usr/bin/env python3
"""Validate data/manifest.json: schema fields, data_tier labels, and SHA-256 checksums.

Usage (from the repository root):
    python scripts/validate_manifest.py            # validate data/manifest.json
    python scripts/validate_manifest.py --write    # (re)compute sha256/bytes for every entry

Exit status 0 = manifest valid and every checksum matches; 1 = any error.
Standard library only.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
ALLOWED_TIERS = {"raw", "summary", "config", "metadata", "code", "figure"}
REQUIRED_TOP = ("manifest_schema_version", "repository", "generated", "files")
REQUIRED_ENTRY = ("path", "sha256", "bytes", "dataset_version", "data_tier", "description")


def sha256_of(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("manifest", nargs="?", default=str(ROOT / "data" / "manifest.json"))
    ap.add_argument("--write", action="store_true", help="recompute sha256 and bytes in place")
    args = ap.parse_args()

    mpath = Path(args.manifest)
    try:
        manifest = json.loads(mpath.read_text(encoding="utf-8"))
    except Exception as exc:  # noqa: BLE001
        print(f"MANIFEST ERROR: cannot parse {mpath}: {exc}")
        return 1

    errors: list[str] = []
    for key in REQUIRED_TOP:
        if key not in manifest:
            errors.append(f"missing top-level key '{key}'")
    files = manifest.get("files", [])
    if not isinstance(files, list) or not files:
        errors.append("'files' must be a non-empty list")
        files = []

    if args.write:
        for entry in files:
            p = ROOT / entry["path"]
            entry["sha256"] = sha256_of(p)
            entry["bytes"] = p.stat().st_size
        mpath.write_text(json.dumps(manifest, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
        print(f"wrote checksums for {len(files)} entries to {mpath}")

    seen: set[str] = set()
    tiers: dict[str, int] = {}
    for i, entry in enumerate(files):
        for key in REQUIRED_ENTRY:
            if key not in entry:
                errors.append(f"entry {i}: missing '{key}'")
        rel = entry.get("path", f"<entry {i}>")
        if rel in seen:
            errors.append(f"{rel}: duplicate entry")
        seen.add(rel)
        tier = entry.get("data_tier")
        if tier not in ALLOWED_TIERS:
            errors.append(f"{rel}: data_tier '{tier}' not in {sorted(ALLOWED_TIERS)}")
        tiers[tier] = tiers.get(tier, 0) + 1
        p = ROOT / rel
        if not p.is_file():
            errors.append(f"{rel}: file not found")
            continue
        actual = sha256_of(p)
        if actual != entry.get("sha256"):
            errors.append(f"{rel}: sha256 mismatch (manifest {entry.get('sha256')}, actual {actual})")
        if p.stat().st_size != entry.get("bytes"):
            errors.append(f"{rel}: byte size mismatch (manifest {entry.get('bytes')}, actual {p.stat().st_size})")
        print(f"  [{'OK' if actual == entry.get('sha256') else 'FAIL'}] {tier:<8} {rel}  sha256={actual[:16]}...")

    # Every tracked data file under data/ should be listed (manifest itself excluded).
    data_dir = ROOT / "data"
    if data_dir.is_dir():
        for p in sorted(data_dir.rglob("*")):
            if p.is_file():
                rel = p.relative_to(ROOT).as_posix()
                if rel != "data/manifest.json" and rel not in seen and not rel.endswith(".gitkeep"):
                    errors.append(f"{rel}: present under data/ but not listed in manifest")

    if errors:
        print("MANIFEST VALIDATION FAILED:")
        for e in errors:
            print("  - " + e)
        return 1
    tier_str = ", ".join(f"{k}={v}" for k, v in sorted(tiers.items()))
    print(f"MANIFEST OK: {len(files)} files verified ({tier_str}); schema {manifest['manifest_schema_version']}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
