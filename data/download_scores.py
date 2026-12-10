#!/usr/bin/env python
"""Download the paper's ROCS score tables and verify their Git LFS SHA-256 hashes."""
from __future__ import annotations

import argparse
import hashlib
import json
import shutil
import sys
import tempfile
from pathlib import Path
from urllib.request import urlopen

DATA_DIR = Path(__file__).resolve().parent
SCORES_DIR = DATA_DIR / "scores"
DATA_REVISION = "40831e116ad9f23aea55df90f92c4cd84b0ce00f"
PUBLIC_BASE = f"https://media.githubusercontent.com/media/aakankschit/TACTICS-Benchmark/{DATA_REVISION}/libraries"


def matches(path, entry):
    if not path.is_file() or path.stat().st_size != entry["size_bytes"]:
        return False
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest() == entry["sha256"]


def fetch(url, path, entry):
    if matches(path, entry):
        print(f"Verified {path.name}")
        return
    path.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile(dir=path.parent, delete=False) as tmp:
        staged = Path(tmp.name)
    try:
        with urlopen(url, timeout=120) as response, staged.open("wb") as output:
            shutil.copyfileobj(response, output, length=1024 * 1024)
        if not matches(staged, entry):
            raise ValueError("size or SHA-256 differs from the paper dataset")
        staged.replace(path)
        print(f"Downloaded and verified {path.name}")
    finally:
        staged.unlink(missing_ok=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mirror = parser.add_mutually_exclusive_group()
    mirror.add_argument("--source", help="Flat mirror URL, e.g. file:///path/to/scores/")
    mirror.add_argument("--doi", help="Alternative Zenodo deposit DOI for the same files")
    parser.add_argument("--only", help="Comma-separated library IDs (default: all 20)")
    parser.add_argument("--dry-run", action="store_true", help="List files and URLs without downloading")
    args = parser.parse_args()
    manifest = json.loads((DATA_DIR / "score_manifest.json").read_text())
    names = [name.strip() for name in args.only.split(",")] if args.only else list(manifest)
    unknown = set(names) - manifest.keys()
    if unknown:
        parser.error(f"unknown libraries: {sorted(unknown)}")
    base = args.source
    if args.doi:
        record = args.doi.rsplit(".", 1)[-1]
        if not record.isdigit():
            parser.error("--doi requires a numeric Zenodo record ID")
        base = f"https://zenodo.org/records/{record}/files"
    failed = False
    for name in names:
        filename = f"{name}.parquet"
        url = f"{base.rstrip('/')}/{filename}" if base else f"{PUBLIC_BASE}/{name}/scores/{filename}"
        if args.dry_run:
            print(f"{name}  {manifest[name]['size_bytes']:,} bytes  {url}")
            continue
        try:
            fetch(url, SCORES_DIR / filename, manifest[name])
        except (OSError, ValueError) as exc:
            print(f"{filename}: {exc}", file=sys.stderr)
            failed = True
    return int(failed)


if __name__ == "__main__":
    sys.exit(main())
