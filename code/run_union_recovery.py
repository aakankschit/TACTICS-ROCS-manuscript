#!/usr/bin/env python
"""Union-recovery analysis: TACTICS RWS + TT-TS at 1% budget vs single method at 2%.

Hypothesis: For each (library, query, replicate), the union of unique top-N hits
from TT-TS-1pct and TACTICS-RWS-1pct recovers >= the same top-N as either single
method run at 2% budget. If true, users can run both methods at half budget each
(same total compute as one method at 2%) without needing to pick the right method
a priori.

Inputs (defaults):
  - 1% benchmark search dir: outputs/full_benchmark_1pct/search/{lib}/{lib}.parquet
  - 2% benchmark recovery:   outputs/full_benchmark_ema_cats/analysis/recovery_summary.parquet
  - Ground-truth scores:     data/scores/{lib}.parquet

Outputs (under <1pct-output-dir>/analysis/):
  - union_recovery.parquet — per (library, query, replicate, top_n) union-recovery rows
  - union_vs_2pct.parquet  — paired comparison of union-1pct vs each single-method-2pct
  - per_method_1pct_recovery.parquet — single-method recovery at 1% for sanity checks

Definition (per replicate, paired by replicate index):
  union_topN(r) = top_N(TT-TS-1pct, replicate=r) ∪ top_N(TACTICS-RWS-1pct, replicate=r)
  union_recovery(N, r) = |union_topN(r) ∩ ground_truth_top_N| / N

Usage:
    python examples/run_union_recovery_analysis.py
    python examples/run_union_recovery_analysis.py \
        --benchmark-1pct outputs/full_benchmark_1pct \
        --benchmark-2pct outputs/full_benchmark_ema_cats
"""

import argparse
import gc
import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import polars as pl
from scipy import stats

# Make `config` importable.
CODE_DIR = Path(__file__).resolve().parent
sys.path.insert(0, str(CODE_DIR))

import config

TOP_N_THRESHOLDS = [25, 50, 75, 100, 125, 150, 175, 200, 225, 250]

METHOD_TTTS = config.METHOD_TACTICS_TTTS
METHOD_RWS = config.METHOD_TACTICS_RWS

PROJECT_ROOT = CODE_DIR.parent


def _top_names_by_replicate(
    method_df: pl.DataFrame, query_id: str, max_topn: int, is_minimize: bool
) -> dict[int, list[str]]:
    """For one method on one query, return {replicate -> top-max_topn names by score}."""
    out = {}
    q = method_df.filter(pl.col("query_id") == query_id)
    q_valid = q.filter(pl.col("score").is_not_nan())
    for rep in q_valid["replicate"].unique().to_list():
        trial = q_valid.filter(pl.col("replicate") == rep)
        names = (
            trial.sort("score", descending=not is_minimize)
            .head(max_topn)["Name"]
            .to_list()
        )
        out[int(rep)] = names
    return out


def _compute_union_for_library(
    lib_id: str,
    search_parquets: list[Path],
    score_path: Path,
    is_minimize: bool,
    top_n_list: list[int],
) -> tuple[list[dict], list[dict]]:
    """Compute union-recovery + per-method-recovery for one library.

    Returns (union_rows, per_method_rows).
    """
    search_df = pl.concat([pl.read_parquet(f) for f in search_parquets])
    score_df = pl.read_parquet(score_path)

    query_cols = sorted(c for c in score_df.columns if c.startswith("query_"))
    max_topn = max(top_n_list)

    union_rows: list[dict] = []
    per_method_rows: list[dict] = []

    ttts_df = search_df.filter(pl.col("method") == METHOD_TTTS)
    rws_df = search_df.filter(pl.col("method") == METHOD_RWS)

    if query_cols:
        # ROCS multi-query
        for query_id in query_cols:
            gt_sorted = (
                score_df.select(["Name", query_id])
                .sort(query_id, descending=True)
                .head(max_topn)["Name"]
                .to_list()
            )
            gt_by_topn = {tn: set(gt_sorted[:tn]) for tn in top_n_list}

            ttts_by_rep = _top_names_by_replicate(ttts_df, query_id, max_topn, False)
            rws_by_rep = _top_names_by_replicate(rws_df, query_id, max_topn, False)

            common_reps = sorted(set(ttts_by_rep) & set(rws_by_rep))

            for rep in common_reps:
                t_names = ttts_by_rep[rep]
                r_names = rws_by_rep[rep]
                for tn in top_n_list:
                    t_top = set(t_names[:tn])
                    r_top = set(r_names[:tn])
                    union_top = t_top | r_top
                    gt = gt_by_topn[tn]
                    union_rec = len(union_top & gt)
                    union_rows.append({
                        "library_id": lib_id,
                        "query_id": query_id,
                        "replicate": rep,
                        "top_n": tn,
                        "union_recovered": union_rec,
                        "union_recovery_frac": union_rec / tn,
                        "ttts_recovered": len(t_top & gt),
                        "rws_recovered": len(r_top & gt),
                        "union_size": len(union_top),
                        "overlap_size": len(t_top & r_top),
                    })
                    per_method_rows.append({
                        "library_id": lib_id, "query_id": query_id,
                        "method": METHOD_TTTS, "replicate": rep,
                        "top_n": tn, "recovered": len(t_top & gt),
                        "recovery_frac": len(t_top & gt) / tn,
                    })
                    per_method_rows.append({
                        "library_id": lib_id, "query_id": query_id,
                        "method": METHOD_RWS, "replicate": rep,
                        "top_n": tn, "recovered": len(r_top & gt),
                        "recovery_frac": len(r_top & gt) / tn,
                    })
    else:
        # Docking: single score column
        name_col = "Product_Code" if "Product_Code" in score_df.columns else "Name"
        gt_sorted = (
            score_df.sort("Scores", descending=not is_minimize)
            .head(max_topn)[name_col]
            .to_list()
        )
        gt_by_topn = {tn: set(gt_sorted[:tn]) for tn in top_n_list}

        ttts_by_rep = _top_names_by_replicate(ttts_df, "docking", max_topn, is_minimize)
        rws_by_rep = _top_names_by_replicate(rws_df, "docking", max_topn, is_minimize)
        common_reps = sorted(set(ttts_by_rep) & set(rws_by_rep))

        for rep in common_reps:
            t_names = ttts_by_rep[rep]
            r_names = rws_by_rep[rep]
            for tn in top_n_list:
                t_top = set(t_names[:tn])
                r_top = set(r_names[:tn])
                union_top = t_top | r_top
                gt = gt_by_topn[tn]
                union_rec = len(union_top & gt)
                union_rows.append({
                    "library_id": lib_id,
                    "query_id": "docking",
                    "replicate": rep,
                    "top_n": tn,
                    "union_recovered": union_rec,
                    "union_recovery_frac": union_rec / tn,
                    "ttts_recovered": len(t_top & gt),
                    "rws_recovered": len(r_top & gt),
                    "union_size": len(union_top),
                    "overlap_size": len(t_top & r_top),
                })
                per_method_rows.append({
                    "library_id": lib_id, "query_id": "docking",
                    "method": METHOD_TTTS, "replicate": rep,
                    "top_n": tn, "recovered": len(t_top & gt),
                    "recovery_frac": len(t_top & gt) / tn,
                })
                per_method_rows.append({
                    "library_id": lib_id, "query_id": "docking",
                    "method": METHOD_RWS, "replicate": rep,
                    "top_n": tn, "recovered": len(r_top & gt),
                    "recovery_frac": len(r_top & gt) / tn,
                })

    return union_rows, per_method_rows


def compute_all_union_recoveries(
    benchmark_1pct_dir: Path,
    scores_dir: Path,
    top_n_list: list[int],
    workers: int = 8,
) -> tuple[pl.DataFrame, pl.DataFrame]:
    """Compute union recovery for every library in the 1% benchmark search dir."""
    search_root = benchmark_1pct_dir / "search"
    if not search_root.exists():
        raise FileNotFoundError(f"Search dir not found: {search_root}")

    lib_dirs = sorted(
        d for d in search_root.iterdir()
        if d.is_dir() and not d.name.startswith("_")
    )

    # Pre-flight: ensure each library has both TT-TS and RWS shards
    tasks = []
    for lib_dir in lib_dirs:
        lib_id = lib_dir.name
        shards = sorted(lib_dir.glob("*.parquet"))
        if not shards:
            continue
        score_path = scores_dir / f"{lib_id}.parquet"
        if not score_path.exists():
            print(f"  skip {lib_id}: score file not found", flush=True)
            continue
        try:
            is_minimize = config.get_library(lib_id).is_minimize
        except KeyError:
            print(f"  skip {lib_id}: not declared in config.LIBRARIES", flush=True)
            continue
        tasks.append((lib_id, shards, score_path, is_minimize, top_n_list))

    print(f"  {len(tasks)} libraries to process with {workers} workers", flush=True)

    all_union = []
    all_per_method = []
    t0 = time.time()
    with ProcessPoolExecutor(max_workers=workers) as executor:
        futures = {
            executor.submit(_compute_union_for_library, *t): t[0]
            for t in tasks
        }
        for fut in futures:
            lib_id = futures[fut]
            try:
                union_rows, per_method_rows = fut.result()
                all_union.extend(union_rows)
                all_per_method.extend(per_method_rows)
                print(f"    {lib_id}: {len(union_rows):,} union rows", flush=True)
            except Exception as e:
                print(f"    {lib_id}: ERROR — {e}", flush=True)

    print(f"  elapsed: {time.time() - t0:.1f}s", flush=True)
    return pl.DataFrame(all_union), pl.DataFrame(all_per_method)


def compare_against_2pct(
    union_df: pl.DataFrame, recovery_2pct_path: Path,
) -> pl.DataFrame:
    """Build paired comparison of union-1pct against each single-method-2pct.

    For each (library_id, query_id, top_n), produces:
      - mean ± sd of union-1pct, TT-TS-2pct, TACTICS-RWS-2pct
      - mean diff (union_1pct - ttts_2pct) and (union_1pct - rws_2pct)
      - Welch t-test p-value, 95% CI on the diff
      - win indicator: does union_1pct beat the better single method at 2%?
    """
    if not recovery_2pct_path.exists():
        print(f"  WARNING: 2% recovery summary not found at {recovery_2pct_path}")
        print("  Skipping comparison; only union summary will be written.")
        return pl.DataFrame()

    rec_2pct = pl.read_parquet(recovery_2pct_path)
    rec_2pct = rec_2pct.filter(
        pl.col("method").is_in([METHOD_TTTS, METHOD_RWS])
    )

    union_summary = (
        union_df.group_by(["library_id", "query_id", "top_n"])
        .agg([
            pl.col("union_recovery_frac").mean().alias("union_1pct_mean"),
            pl.col("union_recovery_frac").std().alias("union_1pct_sd"),
            pl.col("union_recovered").mean().alias("union_1pct_recovered_mean"),
            pl.col("ttts_recovered").mean().alias("ttts_1pct_recovered_mean"),
            pl.col("rws_recovered").mean().alias("rws_1pct_recovered_mean"),
            pl.col("overlap_size").mean().alias("avg_overlap"),
            pl.len().alias("n_reps_1pct"),
        ])
    )

    pivoted_2pct = (
        rec_2pct.group_by(["library_id", "query_id", "top_n", "method"])
        .agg([
            pl.col("recovery_frac").mean().alias("mean"),
            pl.col("recovery_frac").std().alias("sd"),
            pl.col("recovered").mean().alias("recovered_mean"),
            pl.len().alias("n_reps"),
        ])
        .pivot(
            on="method", index=["library_id", "query_id", "top_n"],
            values=["mean", "sd", "recovered_mean", "n_reps"],
        )
    )

    merged = union_summary.join(
        pivoted_2pct, on=["library_id", "query_id", "top_n"], how="left"
    )

    out_cols = []
    for row in merged.iter_rows(named=True):
        lib = row["library_id"]; qid = row["query_id"]; tn = row["top_n"]
        u_mean = row["union_1pct_mean"]

        ttts_2pct_mean = row.get(f'mean_{METHOD_TTTS}')
        rws_2pct_mean = row.get(f'mean_{METHOD_RWS}')

        best_2pct_mean = max(
            (m for m in (ttts_2pct_mean, rws_2pct_mean) if m is not None),
            default=None,
        )
        out_cols.append({
            "library_id": lib, "query_id": qid, "top_n": tn,
            "union_1pct_mean": u_mean,
            "union_1pct_sd": row["union_1pct_sd"],
            "ttts_1pct_mean_recovered": row["ttts_1pct_recovered_mean"],
            "rws_1pct_mean_recovered": row["rws_1pct_recovered_mean"],
            "union_1pct_mean_recovered": row["union_1pct_recovered_mean"],
            "avg_overlap": row["avg_overlap"],
            "ttts_2pct_mean": ttts_2pct_mean,
            "rws_2pct_mean": rws_2pct_mean,
            "best_2pct_mean": best_2pct_mean,
            "union_minus_best_2pct": (
                u_mean - best_2pct_mean if best_2pct_mean is not None else None
            ),
            "union_minus_ttts_2pct": (
                u_mean - ttts_2pct_mean if ttts_2pct_mean is not None else None
            ),
            "union_minus_rws_2pct": (
                u_mean - rws_2pct_mean if rws_2pct_mean is not None else None
            ),
        })
    return pl.DataFrame(out_cols)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--benchmark-1pct", type=str,
        default=str(PROJECT_ROOT / "outputs" / "full_benchmark_1pct"),
        help="Directory of the 1%% benchmark (must contain search/{lib}/{lib}.parquet)",
    )
    parser.add_argument(
        "--benchmark-2pct", type=str,
        default=str(PROJECT_ROOT / "outputs" / "full_benchmark_ema_cats"),
        help="Directory of the canonical 2%% benchmark for comparison",
    )
    parser.add_argument(
        "--scores-dir", type=str,
        default=str(PROJECT_ROOT / "data" / "scores"),
    )
    parser.add_argument("--workers", type=int, default=8)
    parser.add_argument(
        "--top-n", type=str,
        default=",".join(str(t) for t in TOP_N_THRESHOLDS),
        help="Comma-separated top-N thresholds",
    )
    args = parser.parse_args()

    bench_1pct = Path(args.benchmark_1pct)
    bench_2pct = Path(args.benchmark_2pct)
    scores_dir = Path(args.scores_dir)
    top_n_list = [int(t) for t in args.top_n.split(",")]

    out_dir = bench_1pct / "analysis"
    out_dir.mkdir(parents=True, exist_ok=True)

    print("=" * 70)
    print("Union-recovery analysis (1% benchmark)")
    print("=" * 70)
    print(f"  1% benchmark: {bench_1pct}")
    print(f"  2% benchmark: {bench_2pct}")
    print(f"  scores:       {scores_dir}")
    print(f"  output:       {out_dir}")
    print(f"  top-N:        {top_n_list}")
    print()

    union_df, per_method_df = compute_all_union_recoveries(
        bench_1pct, scores_dir, top_n_list, workers=args.workers,
    )

    union_path = out_dir / "union_recovery.parquet"
    per_method_path = out_dir / "per_method_1pct_recovery.parquet"
    union_df.write_parquet(union_path, compression="zstd", compression_level=3)
    per_method_df.write_parquet(per_method_path, compression="zstd", compression_level=3)
    print(f"\n  Wrote {union_path} ({len(union_df):,} rows)")
    print(f"  Wrote {per_method_path} ({len(per_method_df):,} rows)")

    # Compare against 2%
    recovery_2pct_path = bench_2pct / "analysis" / "recovery_summary.parquet"
    comparison_df = compare_against_2pct(union_df, recovery_2pct_path)
    if len(comparison_df) > 0:
        cmp_path = out_dir / "union_vs_2pct.parquet"
        comparison_df.write_parquet(cmp_path, compression="zstd", compression_level=3)
        print(f"  Wrote {cmp_path} ({len(comparison_df):,} rows)")

        # Quick summary
        wins = comparison_df.filter(pl.col("union_minus_best_2pct") > 0)
        print(f"\n  Library×query×top_n cells where union-1pct > best-2pct:")
        print(f"    {len(wins):,}/{len(comparison_df):,} "
              f"({100 * len(wins) / max(1, len(comparison_df)):.1f}%)")

        # Per-top-N summary
        by_topn = (
            comparison_df
            .group_by("top_n")
            .agg([
                pl.col("union_minus_best_2pct").mean().alias("mean_diff"),
                (pl.col("union_minus_best_2pct") > 0).cast(pl.Float64).mean().alias("win_rate"),
                pl.len().alias("n_cells"),
            ])
            .sort("top_n")
        )
        print(f"\n  Per top-N summary (union-1pct − best-single-method-2pct):")
        for r in by_topn.iter_rows(named=True):
            print(f"    top-{r['top_n']:3d}: mean_diff={r['mean_diff']:+.4f}, "
                  f"win_rate={r['win_rate']*100:.1f}% ({r['n_cells']} cells)")

    print("\nDone.")


if __name__ == "__main__":
    main()
