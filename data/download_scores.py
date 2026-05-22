#!/usr/bin/env python
"""Fetch score parquets for the TACTICS Paper 1 benchmark.

Score parquets total ~3.4 GB across 28 libraries (smallest ~5 MB, largest
~170 MB) and are deposited on Zenodo as a separate artifact from this code
repository. This script downloads them into ../data/scores/.

  After Zenodo deposit:
    python data/download_scores.py

  From a local mirror (useful for development or air-gapped clusters):
    python data/download_scores.py --source file:///path/to/local/scores

  Skip the docking pipeline you don't need:
    python data/download_scores.py --skip hybrid

Configuration
-------------
The Zenodo DOI is hard-coded below as `ZENODO_DOI`. If you forked this repo
or have an updated deposit, override it via:

    python data/download_scores.py --doi 10.5281/zenodo.XXXXXXX

The first thing this script does is check whether the file is already
present and has the expected SHA-256; existing-and-correct files are
skipped (re-running is safe).
"""
from __future__ import annotations

import argparse
import hashlib
import sys
from pathlib import Path
from urllib.parse import urljoin
from urllib.request import urlopen

# -----------------------------------------------------------------------------
# Configuration
# -----------------------------------------------------------------------------
# TODO: replace with the actual Zenodo DOI on manuscript acceptance.
ZENODO_DOI = "10.5281/zenodo.PLACEHOLDER"

# Files to download. Generated from config.LIBRARIES so adding a library
# elsewhere automatically extends this list. SHA-256 sums are filled in by
# the deposit process — leave None for now to skip integrity checking.
EXPECTED_FILES: dict[str, dict] = {
    # lib_id: {"size_mb": int, "sha256": str | None}
    "adenine":                    {"size_mb": 48,  "sha256": None},
    "adenine_hybrid":             {"size_mb": 49,  "sha256": None},
    "amide":                      {"size_mb": 75,  "sha256": None},
    "amide-suzuki":               {"size_mb": 117, "sha256": None},
    "amide_hybrid":               {"size_mb": 79,  "sha256": None},
    "betti":                      {"size_mb": 129, "sha256": None},
    "dobener":                    {"size_mb": 118, "sha256": None},
    "groebke-blackburn-bienayme": {"size_mb": 133, "sha256": None},
    "mannich":                    {"size_mb": 129, "sha256": None},
    "niementowski":               {"size_mb": 131, "sha256": None},
    "orru":                       {"size_mb": 98,  "sha256": None},
    "passerini":                  {"size_mb": 121, "sha256": None},
    "petasis":                    {"size_mb": 112, "sha256": None},
    "poparov":                    {"size_mb": 113, "sha256": None},
    "quinazoline":                {"size_mb": 168, "sha256": None},
    "quinazoline_hybrid":         {"size_mb": 171, "sha256": None},
    "rxn101":                     {"size_mb": 135, "sha256": None},
    "rxn102a":                    {"size_mb": 138, "sha256": None},
    "rxn108b":                    {"size_mb": 139, "sha256": None},
    "rxn111b":                    {"size_mb": 139, "sha256": None},
    "rxn114b":                    {"size_mb": 135, "sha256": None},
    "rxn203":                     {"size_mb": 135, "sha256": None},
    "rxn205":                     {"size_mb": 135, "sha256": None},
    "rxn206":                     {"size_mb": 136, "sha256": None},
    "rxn207":                     {"size_mb": 133, "sha256": None},
    "rxn208":                     {"size_mb": 137, "sha256": None},
    "thrombin":                   {"size_mb": 5,   "sha256": None},
    "thrombin_hybrid":            {"size_mb": 5,   "sha256": None},
}


# -----------------------------------------------------------------------------
# Helpers
# -----------------------------------------------------------------------------

DATA_DIR = Path(__file__).resolve().parent
SCORES_DIR = DATA_DIR / "scores"


def zenodo_base(doi: str) -> str:
    """Build the Zenodo files-download URL from a DOI like 10.5281/zenodo.X."""
    record_id = doi.rsplit(".", 1)[-1]
    return f"https://zenodo.org/records/{record_id}/files/"


def sha256_of(path: Path, chunk: int = 1 << 20) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        while True:
            data = f.read(chunk)
            if not data:
                break
            h.update(data)
    return h.hexdigest()


def download(url: str, out_path: Path) -> None:
    """Stream `url` to `out_path` with a simple progress indicator."""
    print(f"  downloading {url}")
    out_path.parent.mkdir(parents=True, exist_ok=True)
    tmp_path = out_path.with_suffix(out_path.suffix + ".part")
    with urlopen(url) as resp, open(tmp_path, "wb") as f:
        total_bytes = int(resp.headers.get("Content-Length", 0))
        downloaded = 0
        last_pct = -1
        while True:
            chunk = resp.read(1 << 20)
            if not chunk:
                break
            f.write(chunk)
            downloaded += len(chunk)
            if total_bytes > 0:
                pct = int(100 * downloaded / total_bytes)
                if pct != last_pct:
                    print(f"    {pct}%", end="\r", flush=True)
                    last_pct = pct
    tmp_path.rename(out_path)
    if total_bytes > 0:
        print()  # final newline after progress


# -----------------------------------------------------------------------------
# Main
# -----------------------------------------------------------------------------

def main():
    parser = argparse.ArgumentParser(description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument(
        "--source", type=str, default=None,
        help="Override base URL. file:///path/to/scores/ for local copies; "
             "if unset, derives from --doi.",
    )
    parser.add_argument(
        "--doi", type=str, default=ZENODO_DOI,
        help=f"Zenodo DOI (default {ZENODO_DOI}).",
    )
    parser.add_argument(
        "--skip", type=str, default=None,
        choices=["hybrid", "fred", "rocs", "docking"],
        help="Skip a class of libraries (saves bandwidth).",
    )
    parser.add_argument(
        "--only", type=str, default=None,
        help="Comma-separated lib_ids to download (default: all).",
    )
    parser.add_argument(
        "--dry-run", action="store_true",
        help="Print what would be downloaded, then exit.",
    )
    args = parser.parse_args()

    if args.source:
        base_url = args.source if args.source.endswith("/") else args.source + "/"
    else:
        if "PLACEHOLDER" in args.doi:
            print(f"ERROR: Zenodo DOI is a placeholder ({args.doi}).")
            print("  Either update ZENODO_DOI in this script after the deposit is")
            print("  created, or pass --source <URL> to use a local mirror.")
            sys.exit(1)
        base_url = zenodo_base(args.doi)

    # Filter the file list.
    files = dict(EXPECTED_FILES)
    if args.skip:
        before = len(files)
        if args.skip == "hybrid":
            files = {k: v for k, v in files.items() if not k.endswith("_hybrid")}
        elif args.skip == "fred":
            # FRED = the 4 base docking libraries (adenine/thrombin/amide/quinazoline)
            FRED = {"adenine", "thrombin", "amide", "quinazoline"}
            files = {k: v for k, v in files.items() if k not in FRED}
        elif args.skip == "docking":
            # All 8 docking libs (FRED + HYBRID).
            files = {k: v for k, v in files.items()
                     if not (k.startswith(("adenine", "thrombin", "amide", "quinazoline"))
                             and k != "amide-suzuki")}
        elif args.skip == "rocs":
            # 20 ROCS = everything except docking.
            DOCKING = {"adenine", "thrombin", "amide", "quinazoline",
                       "adenine_hybrid", "thrombin_hybrid", "amide_hybrid",
                       "quinazoline_hybrid"}
            files = {k: v for k, v in files.items() if k in DOCKING}
        print(f"  --skip {args.skip}: {before} -> {len(files)} files")
    if args.only:
        wanted = set(args.only.split(","))
        files = {k: v for k, v in files.items() if k in wanted}

    total_mb = sum(v["size_mb"] for v in files.values())
    print("=" * 70)
    print("TACTICS Paper 1 — score-data downloader")
    print("=" * 70)
    print(f"  Source:      {base_url}")
    print(f"  Destination: {SCORES_DIR}")
    print(f"  {len(files)} files, ~{total_mb:,} MB total")
    print()

    if args.dry_run:
        for lib_id, meta in files.items():
            print(f"  {lib_id:35s}  {meta['size_mb']:>5d} MB")
        return

    n_ok = n_skipped = n_failed = 0
    for lib_id, meta in files.items():
        url = urljoin(base_url, f"{lib_id}.parquet")
        out_path = SCORES_DIR / f"{lib_id}.parquet"

        # Skip if present and either size-matched or sha-matched.
        if out_path.exists():
            on_disk_mb = out_path.stat().st_size // (1024 ** 2)
            if meta["sha256"] is not None and sha256_of(out_path) == meta["sha256"]:
                print(f"  ✓ {lib_id} ({on_disk_mb} MB, sha256 matches)")
                n_skipped += 1
                continue
            # No checksum available; trust if size is roughly right.
            if meta["sha256"] is None and abs(on_disk_mb - meta["size_mb"]) <= 1:
                print(f"  ✓ {lib_id} ({on_disk_mb} MB, size matches; no sha256)")
                n_skipped += 1
                continue

        try:
            download(url, out_path)
            n_ok += 1
            if meta["sha256"] is not None:
                got = sha256_of(out_path)
                if got != meta["sha256"]:
                    print(f"    WARNING: sha256 mismatch for {lib_id}")
                    print(f"      expected: {meta['sha256']}")
                    print(f"      got:      {got}")
        except Exception as e:
            print(f"  ✗ {lib_id}: {e}")
            n_failed += 1

    print(f"\n  Downloaded: {n_ok}  |  Skipped (already-present): {n_skipped}  |  Failed: {n_failed}")
    if n_failed:
        print("  Re-run this script to retry failed downloads.")
        sys.exit(2)


if __name__ == "__main__":
    main()
