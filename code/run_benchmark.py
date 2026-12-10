#!/usr/bin/env python
"""TACTICS Paper 1 — single-node multiprocess benchmark runner.

Reproducibility entry point. Reads the library set from `config.py`, runs every
(library × query × method × replicate) trial through `_worker.run_full_trial`
using a ProcessPoolExecutor, and writes raw search + diagnostics + posteriors
parquets plus a manifest under `--output-dir`.

This runner is intentionally cluster-agnostic: it does not shard, it does not
stage data, it does not generate Slurm scripts. Submit it however your cluster
requires (`python run_benchmark.py --workers 32 ...`), or just run it locally
if you have the cores.

Usage
-----
    # 1. Estimate runtime first
    python run_benchmark.py --estimate

    # 2. Run the full benchmark
    python run_benchmark.py --workers 32 --output-dir ../outputs/run1

    # 3. Resumable — re-run with --skip-existing if killed by wall time
    python run_benchmark.py --workers 32 --output-dir ../outputs/run1 \\
        --skip-existing

    # 4. 1% budget (half-budget union experiment)
    python run_benchmark.py --workers 32 --output-dir ../outputs/run1pct \\
        --budget-fraction 0.01

    # 5. Subset of libraries / methods
    python run_benchmark.py --workers 16 --output-dir ../outputs/test \\
        --libraries rxn206,adenine --methods 'TT-TS' --replicates 3

Outputs
-------
    {output-dir}/
    ├── search/{library_id}/{library_id}.parquet
    ├── diagnostics/{library_id}/{library_id}.parquet
    ├── posteriors/{library_id}/{library_id}.parquet  (unless --skip-posteriors)
    ├── manifest.parquet                              (one row per trial)
    └── metadata.json                                 (config used)
"""
from __future__ import annotations

import argparse
import gc
import json
import logging
import multiprocessing
import os
import sys
import time
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

import numpy as np
import polars as pl
from tqdm import tqdm

# Make `config` and `_worker` importable.
CODE_DIR = Path(__file__).resolve().parent
sys.path.insert(0, str(CODE_DIR))

import config
from _worker import run_full_trial


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------

def default_workers() -> int:
    """Auto-detect a sensible worker count."""
    slurm_cpus = (
        os.environ.get("SLURM_CPUS_PER_TASK")
        or os.environ.get("SLURM_NTASKS")
    )
    if slurm_cpus:
        return min(max(1, int(slurm_cpus) - 2), 48)
    return min(os.cpu_count() or 1, 8)


def _filter_libraries(libraries: list[str], args) -> list[str]:
    """Apply --libraries / --exclude-libraries / --scoring-type filters."""
    libs = list(libraries)
    if args.libraries:
        requested = set(args.libraries.split(","))
        unknown = requested - set(libraries)
        if unknown:
            print(f"  WARNING: unknown libraries ignored: {sorted(unknown)}")
        libs = sorted(requested & set(libraries))
    if args.exclude_libraries:
        excluded = set(args.exclude_libraries.split(","))
        libs = [l for l in libs if l not in excluded]
    if args.scoring_type and args.scoring_type != "all":
        want_minimize = args.scoring_type == "docking"
        libs = [
            l for l in libs
            if config.get_library(l).is_minimize == want_minimize
        ]
    return libs


def _flush_buffers(
    buffers: dict, lib_id: str, output_dir: Path, write_mode: str = "append",
) -> None:
    """Concat per-library buffer and write/append to output parquet.

    `write_mode`: "append" concatenates with any existing file (used during
    --skip-existing resumption). "overwrite" replaces.
    """
    for tier in ("search", "diagnostics", "posteriors"):
        frames = buffers[tier].pop(lib_id, [])
        if not frames:
            continue
        tier_dir = output_dir / tier / lib_id
        tier_dir.mkdir(parents=True, exist_ok=True)
        out_path = tier_dir / f"{lib_id}.parquet"
        new_df = pl.concat(frames, how="diagonal")
        if write_mode == "append" and out_path.exists():
            old_df = pl.read_parquet(out_path)
            new_df = pl.concat([old_df, new_df], how="diagonal")
        new_df.write_parquet(out_path, compression="zstd", compression_level=3)
        del new_df
    gc.collect()


def _load_existing_manifest(output_dir: Path) -> pl.DataFrame:
    """Read the manifest from a prior run for --skip-existing support."""
    manifest_path = output_dir / "manifest.parquet"
    if not manifest_path.exists():
        return pl.DataFrame()
    return pl.read_parquet(manifest_path)


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

def main():
    parser = argparse.ArgumentParser(
        description="TACTICS Paper 1 benchmark runner (single-node multiprocess).",
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )

    # Mode
    parser.add_argument(
        "--estimate", action="store_true",
        help="Print resource estimate and exit (no benchmark run).",
    )

    # Library / method selection
    parser.add_argument(
        "--libraries", type=str, default=None,
        help="Comma-separated library IDs (default: all in config.LIBRARIES).",
    )
    parser.add_argument(
        "--exclude-libraries", type=str, default=None,
        help="Comma-separated library IDs to skip.",
    )
    parser.add_argument(
        "--scoring-type", choices=["docking", "rocs", "all"], default="all",
        help="Filter by scoring type.",
    )
    parser.add_argument(
        "--methods", type=str, default=None,
        help="Comma-separated method-name substrings (e.g. 'TT-TS,RWS').",
    )

    # Experimental knobs
    parser.add_argument("--replicates", type=int, default=20)
    parser.add_argument(
        "--batch-size", type=int, default=100,
        help="TACTICS batch size (default 100). Legacy methods always use 1.",
    )
    parser.add_argument(
        "--budget-fraction", type=float, default=0.02,
        help="Fraction of library to evaluate (default 0.02 = 2%%). "
             "Set to 0.01 for the half-budget union experiment.",
    )
    parser.add_argument(
        "--queries-per-lib", type=int, default=0,
        help="0 = all queries (default; ROCS = 109).",
    )

    # Execution
    parser.add_argument(
        "--workers", type=int, default=default_workers(),
        help="Number of worker processes (default: auto-detect).",
    )
    parser.add_argument(
        "--output-dir", type=str, default="../outputs/run",
        help="Output directory (default: ../outputs/run/).",
    )
    parser.add_argument(
        "--data-dir", type=str, default=None,
        help="Override data directory (default: ../data/ or $TACTICS_DATA_DIR).",
    )
    parser.add_argument(
        "--skip-existing", action="store_true",
        help="Skip trials already present in {output-dir}/manifest.parquet "
             "(safe to re-run after a wall-time kill).",
    )
    parser.add_argument(
        "--flush-every", type=int, default=200,
        help="Flush buffered trial results to disk every N trials per library.",
    )
    parser.add_argument(
        "--skip-posteriors", action="store_true",
        help="Don't save posterior landscapes (saves disk for large libraries).",
    )
    parser.add_argument(
        "--timeout", type=int, default=600,
        help="Per-trial timeout in seconds (default 600).",
    )

    args = parser.parse_args()

    # ── Resolve data dirs ──────────────────────────────────────────────
    data_dir = Path(args.data_dir) if args.data_dir else None
    scores_dir, reagents_dir, reactions_csv = config.resolve_data_dirs(data_dir)

    if not reactions_csv.exists():
        print(f"ERROR: reactions.csv missing at {reactions_csv}")
        sys.exit(1)
    if not scores_dir.is_dir():
        print(f"ERROR: scores dir missing at {scores_dir}")
        print(f"  Run `python ../data/download_scores.py` first.")
        sys.exit(1)

    reaction_smarts = config.load_reaction_smarts(reactions_csv)
    available = config.discover_libraries(scores_dir, reagents_dir)
    libraries = _filter_libraries(available, args)

    # Build & filter methods (note: same method names across both modes).
    methods_max = config.filter_methods(
        config.build_methods("maximize", batch_size=args.batch_size), args.methods,
    )
    methods_min = config.filter_methods(
        config.build_methods("minimize", batch_size=args.batch_size), args.methods,
    )
    method_names = set(methods_max) | set(methods_min)

    # ── Estimate mode ──────────────────────────────────────────────────
    if args.estimate:
        est = config.estimate_resources(
            libraries, methods_max, replicates=args.replicates,
            queries_per_lib=args.queries_per_lib,
            budget_fraction=args.budget_fraction,
        )
        print("=" * 70)
        print("TACTICS Paper 1 — Resource Estimate")
        print("=" * 70)
        print(f"  Libraries:        {len(libraries)}")
        print(f"  Methods:          {len(method_names)} — {sorted(method_names)}")
        print(f"  Replicates:       {args.replicates}")
        print(f"  Batch size:       {args.batch_size}")
        print(f"  Budget fraction:  {args.budget_fraction*100:.1f}%")
        print(f"  Total trials:     {est.n_trials:,}")
        print(f"  Total CPU cost:   {est.total_cpu_sec / 3600:.1f} CPU-hours")
        print()
        print("  Single-node wall time at various core counts:")
        for c, h in est.wall_hours_at_cores.items():
            print(f"    {c:>3d} cores: ~{h:.1f} h")
        return

    # ── Run mode ───────────────────────────────────────────────────────
    output_dir = Path(args.output_dir).resolve()
    output_dir.mkdir(parents=True, exist_ok=True)

    print("=" * 70)
    print("TACTICS Paper 1 benchmark runner")
    print("=" * 70)
    print(f"  Data:             {scores_dir.parent}")
    print(f"  Output:           {output_dir}")
    print(f"  Workers:          {args.workers}")
    print(f"  Libraries:        {len(libraries)} ({', '.join(libraries[:6])}"
          f"{', …' if len(libraries) > 6 else ''})")
    print(f"  Methods:          {len(method_names)}")
    print(f"  Replicates:       {args.replicates}")
    print(f"  Budget fraction:  {args.budget_fraction*100:.1f}%")
    print(f"  Save posteriors:  {not args.skip_posteriors}")
    print(f"  Skip existing:    {args.skip_existing}")
    print()

    # ── Resolve every library and build the task list ──────────────────
    resolved: dict[str, config.ResolvedLibrary] = {}
    score_path_map: dict[tuple, Path] = {}
    tasks: list[dict] = []

    tmp_queries_dir = output_dir / "_tmp_queries"
    tmp_queries_dir.mkdir(exist_ok=True)

    for lib_id in libraries:
        try:
            rlib = config.resolve_library(
                lib_id, scores_dir, reagents_dir, reaction_smarts,
            )
        except (FileNotFoundError, KeyError) as e:
            print(f"  SKIP {lib_id}: {e}")
            continue
        resolved[lib_id] = rlib

        # Load the score parquet to determine whether ROCS (per-query columns)
        # or docking (single "Scores" column).
        score_df = pl.read_parquet(rlib.score_path)
        query_cols = sorted(c for c in score_df.columns if c.startswith("query_"))

        if query_cols:
            if args.queries_per_lib > 0:
                query_cols = query_cols[:args.queries_per_lib]
            for query_id in query_cols:
                # Worker reads a per-query score parquet — slice once.
                qpath = tmp_queries_dir / f"{lib_id}_{query_id}.parquet"
                score_df.select([
                    pl.col("Name").alias("Product_Code"),
                    pl.col(query_id).alias("Scores"),
                ]).write_parquet(qpath)
                score_path_map[(lib_id, query_id)] = qpath
                tasks.append({
                    "library_id": lib_id, "query_id": query_id,
                    "n_components": rlib.n_components,
                })
        else:
            qpath = tmp_queries_dir / f"{lib_id}_docking.parquet"
            score_df.write_parquet(qpath)
            score_path_map[(lib_id, "docking")] = qpath
            tasks.append({
                "library_id": lib_id, "query_id": "docking",
                "n_components": rlib.n_components,
            })

        print(
            f"  {lib_id:30s}  {len(score_df):>12,} products  "
            f"{rlib.n_components}-comp  "
            f"{'docking' if rlib.spec.is_minimize else f'{len(query_cols) or 1} queries'}"
        )
        del score_df

    if not tasks:
        print("\n  No tasks to run. Exiting.")
        return

    # ── Build the trial-arg list ───────────────────────────────────────
    existing_keys: set[tuple] = set()
    existing_manifest = pl.DataFrame()
    if args.skip_existing:
        existing_manifest = _load_existing_manifest(output_dir)
        if len(existing_manifest) > 0:
            for row in existing_manifest.iter_rows(named=True):
                existing_keys.add(
                    (row["library_id"], row["query_id"],
                     row["method"], row["replicate"])
                )
            print(f"\n  Found {len(existing_keys):,} existing trials (will skip)")

    trial_args: list[tuple] = []
    skipped = 0
    for task in tasks:
        lib_id, query_id = task["library_id"], task["query_id"]
        rlib = resolved[lib_id]
        lib_methods = methods_min if rlib.spec.is_minimize else methods_max
        total_budget = config.compute_budget(
            rlib.reagent_counts, rlib.num_products, fraction=args.budget_fraction,
        )
        for method_name, mcfg in lib_methods.items():
            for rep in range(args.replicates):
                if (lib_id, query_id, method_name, rep) in existing_keys:
                    skipped += 1
                    continue
                trial_args.append((
                    lib_id, query_id, method_name, mcfg["type"],
                    mcfg["strategy"],
                    rep, task["n_components"], 0.0,
                    str(score_path_map[(lib_id, query_id)]),
                    list(map(str, rlib.reagent_files)),
                    rlib.smarts, total_budget,
                    list(rlib.reagent_counts),
                    mcfg["use_boltzmann"],
                    mcfg["batch_size"],
                    mcfg["warmup_config"],
                ))

    n_total = len(trial_args)
    print(f"\n  {n_total:,} trials to run "
          f"({skipped:,} skipped as already-present)" if skipped else f"\n  {n_total:,} trials to run")
    if n_total == 0:
        return

    # ── Execute ────────────────────────────────────────────────────────
    for var in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS",
                "NUMEXPR_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
        os.environ[var] = "1"

    # Shuffle so workers don't pile up on the same library at the same time.
    np.random.default_rng(seed=0).shuffle(trial_args)

    logging.disable(logging.INFO)
    mp_ctx = multiprocessing.get_context(
        "spawn" if sys.platform in {"darwin", "win32"} else "forkserver"
    )

    buffers = {
        "search": defaultdict(list),
        "diagnostics": defaultdict(list),
        "posteriors": defaultdict(list),
    }
    buffer_counts: dict[str, int] = defaultdict(int)
    manifest_rows: list[dict] = []
    n_errors = 0
    run_start = time.time()

    with ProcessPoolExecutor(max_workers=args.workers, mp_context=mp_ctx) as ex:
        futures = {ex.submit(run_full_trial, *a): a for a in trial_args}
        with tqdm(total=n_total, desc="Benchmark", unit="trial") as pbar:
            for fut in as_completed(futures):
                a = futures[fut]
                lib_id = a[0]
                try:
                    result = fut.result(timeout=args.timeout)
                except (TimeoutError, Exception) as exc:
                    tag = "TIMEOUT" if isinstance(exc, TimeoutError) else "ERROR"
                    print(f"[{tag}] {a[0]}/{a[1]}/{a[2]}/rep{a[5]}: {exc}",
                          file=sys.stderr, flush=True)
                    result = {
                        "manifest": {
                            "library_id": a[0], "query_id": a[1],
                            "method": a[2], "replicate": a[5],
                            "n_evaluated": 0, "best_score": float("nan"),
                            "n_components": a[6], "entropy_imbalance": a[7],
                            "elapsed_seconds": 0.0,
                        },
                        "search_df": pl.DataFrame(
                            schema={"score": pl.Float64, "Name": pl.Utf8,
                                    "phase": pl.Utf8}
                        ),
                        "diagnostics_df": pl.DataFrame(),
                        "posteriors_df": pl.DataFrame(),
                    }
                    n_errors += 1

                manifest_rows.append(result["manifest"])
                identity = {
                    "library_id": result["manifest"]["library_id"],
                    "query_id":   result["manifest"]["query_id"],
                    "method":     result["manifest"]["method"],
                    "replicate":  result["manifest"]["replicate"],
                }
                identity_exprs = [pl.lit(v).alias(k) for k, v in identity.items()]

                for tier, df_key in (
                    ("search", "search_df"),
                    ("diagnostics", "diagnostics_df"),
                    ("posteriors", "posteriors_df"),
                ):
                    if tier == "posteriors" and args.skip_posteriors:
                        continue
                    df = result[df_key]
                    if len(df) > 0:
                        buffers[tier][lib_id].append(df.with_columns(identity_exprs))

                buffer_counts[lib_id] += 1
                if buffer_counts[lib_id] >= args.flush_every:
                    _flush_buffers(buffers, lib_id, output_dir, write_mode="append")
                    buffer_counts[lib_id] = 0
                pbar.update(1)

    # Final flush
    for lib_id in list(buffer_counts):
        if buffer_counts[lib_id] > 0:
            _flush_buffers(buffers, lib_id, output_dir, write_mode="append")
    logging.disable(logging.NOTSET)

    # ── Save manifest and metadata ─────────────────────────────────────
    manifest_df = pl.DataFrame(manifest_rows)
    if args.skip_existing and len(existing_manifest) > 0:
        for col in manifest_df.columns:
            if col not in existing_manifest.columns:
                existing_manifest = existing_manifest.with_columns(
                    pl.lit(None).alias(col)
                )
        for col in existing_manifest.columns:
            if col not in manifest_df.columns:
                manifest_df = manifest_df.with_columns(pl.lit(None).alias(col))
        manifest_df = pl.concat([existing_manifest, manifest_df])
    manifest_df = manifest_df.unique(
        subset=["library_id", "query_id", "method", "replicate"], keep="last",
    )
    manifest_df.write_parquet(output_dir / "manifest.parquet")

    metadata = {
        "libraries": libraries,
        "methods": sorted(method_names),
        "replicates": args.replicates,
        "batch_size": args.batch_size,
        "budget_fraction": args.budget_fraction,
        "queries_per_lib": args.queries_per_lib,
        "workers": args.workers,
        "skip_posteriors": args.skip_posteriors,
        "total_trials": len(manifest_df),
        "new_trials": n_total,
        "errors": n_errors,
        "elapsed_seconds": round(time.time() - run_start, 1),
        "timestamp": time.strftime("%Y-%m-%d %H:%M:%S"),
    }
    (output_dir / "metadata.json").write_text(json.dumps(metadata, indent=2, default=str))

    # Clean per-query temp parquets
    for f in tmp_queries_dir.glob("*.parquet"):
        f.unlink()
    try:
        tmp_queries_dir.rmdir()
    except OSError:
        pass

    elapsed = time.time() - run_start
    print(f"\n{'=' * 70}")
    print(f"Done: {n_total:,} new trials in {elapsed/60:.1f} min "
          f"({elapsed/3600:.2f} h) — {n_errors} errors")
    print(f"  Manifest: {len(manifest_df):,} total trials")
    print(f"  Output:   {output_dir}")
    print("=" * 70)


if __name__ == "__main__":
    main()
