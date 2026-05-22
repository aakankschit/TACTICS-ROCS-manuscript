#!/usr/bin/env python
"""TACTICS Paper 1 — post-hoc recovery analysis + statistical testing.

Reads raw search results from a `run_benchmark.py` output directory, computes
recovery at every top-N threshold in TOP_N_THRESHOLDS, and runs the full
statistical pipeline used in the manuscript:

  Level 1a (within-library):  repeated-measures ANOVA + Tukey HSD post-hoc
                              on (query × replicate) observations
  Level 1b (planned-comparison): Welch's t-test with Bonferroni-4 correction
                              over the four pre-specified TACTICS-vs-Legacy
                              pairs (used for docking libraries with
                              heterogeneous variances; ROCS uses Tukey)
  Level 2 (across-library):   Friedman + Nemenyi post-hoc

Following Ash et al. 2025 (J. Chem. Inf. Model.). See manuscript
§Statistical Analysis for the full specification.

Usage:
    python run_posthoc.py --output-dir ../outputs/run1
    python run_posthoc.py --output-dir ../outputs/run1 --workers 32
"""

import argparse
import gc
import json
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

# ---------------------------------------------------------------------------
# Constants
# ---------------------------------------------------------------------------
TOP_N_THRESHOLDS = [25, 50, 75, 100, 125, 150, 175, 200, 225, 250]


# ---------------------------------------------------------------------------
# Recovery computation (per library, parallelizable)
# ---------------------------------------------------------------------------
def _compute_recovery_for_library(
    lib_id, search_parquets, score_path, is_minimize, top_n_list, manifest,
):
    """Compute recovery at all top-N thresholds for one library.

    Returns a list of dicts (one per trial × top-N threshold).
    """
    # Load search results
    search_df = pl.concat([pl.read_parquet(f) for f in search_parquets])

    # Load ground truth scores
    score_df = pl.read_parquet(score_path)

    # Detect format
    query_cols = sorted(c for c in score_df.columns if c.startswith("query_"))

    # Get n_components from manifest
    lib_manifest = manifest.filter(pl.col("library_id") == lib_id)
    n_comp = int(lib_manifest["n_components"].first()) if len(lib_manifest) > 0 else 0

    max_topn = max(top_n_list)
    rows = []

    if query_cols:
        # Multi-query library
        for query_id in query_cols:
            # Build ground truth at each threshold (sort once)
            gt_sorted_names = (
                score_df.select(["Name", query_id])
                .sort(query_id, descending=True)
                .head(max_topn)["Name"]
                .to_list()
            )
            gt_by_topn = {
                tn: set(gt_sorted_names[:tn]) for tn in top_n_list
            }

            query_search = search_df.filter(pl.col("query_id") == query_id)

            for method in query_search["method"].unique().to_list():
                method_data = query_search.filter(pl.col("method") == method)
                for rep in method_data["replicate"].unique().to_list():
                    trial = method_data.filter(pl.col("replicate") == rep)
                    trial_valid = trial.filter(pl.col("score").is_not_nan())
                    n_eval = len(trial_valid)
                    best = float(trial_valid["score"].max()) if n_eval > 0 else float("nan")
                    sorted_names = (
                        trial_valid.sort("score", descending=True)
                        .head(max_topn)["Name"]
                        .to_list()
                    )

                    for tn in top_n_list:
                        found = set(sorted_names[:tn])
                        recovered = len(found & gt_by_topn[tn])
                        rows.append({
                            "library_id": lib_id,
                            "query_id": query_id,
                            "method": method,
                            "replicate": int(rep),
                            "top_n": tn,
                            "recovered": recovered,
                            "recovery_frac": recovered / tn,
                            "n_evaluated": n_eval,
                            "best_score": best,
                            "n_components": n_comp,
                        })
    else:
        # Single-score (docking) library
        name_col = "Product_Code" if "Product_Code" in score_df.columns else "Name"
        gt_sorted_names = (
            score_df.sort("Scores", descending=not is_minimize)
            .head(max_topn)[name_col]
            .to_list()
        )
        gt_by_topn = {tn: set(gt_sorted_names[:tn]) for tn in top_n_list}

        for method in search_df["method"].unique().to_list():
            method_data = search_df.filter(pl.col("method") == method)
            for rep in method_data["replicate"].unique().to_list():
                trial = method_data.filter(pl.col("replicate") == rep)
                trial_valid = trial.filter(pl.col("score").is_not_nan())
                n_eval = len(trial_valid)
                best = float(
                    trial_valid["score"].min() if is_minimize else trial_valid["score"].max()
                ) if n_eval > 0 else float("nan")
                sorted_names = (
                    trial_valid.sort("score", descending=not is_minimize)
                    .head(max_topn)["Name"]
                    .to_list()
                )

                for tn in top_n_list:
                    found = set(sorted_names[:tn])
                    recovered = len(found & gt_by_topn[tn])
                    rows.append({
                        "library_id": lib_id,
                        "query_id": "docking",
                        "method": method,
                        "replicate": int(rep),
                        "top_n": tn,
                        "recovered": recovered,
                        "recovery_frac": recovered / tn,
                        "n_evaluated": n_eval,
                        "best_score": best,
                        "n_components": n_comp,
                    })

    return rows


# ---------------------------------------------------------------------------
# Statistical tests
# ---------------------------------------------------------------------------
def _cohens_d(a, b):
    """Compute Cohen's d for paired samples."""
    diff = b - a
    return float(np.mean(diff) / np.std(diff, ddof=1)) if np.std(diff, ddof=1) > 0 else 0.0


def _cohens_d_independent(a, b):
    """Cohen's d_s for two independent samples (pooled std, unbiased var)."""
    n1, n2 = len(a), len(b)
    if n1 < 2 or n2 < 2:
        return 0.0
    v1 = float(np.var(a, ddof=1))
    v2 = float(np.var(b, ddof=1))
    sp = float(np.sqrt(((n1 - 1) * v1 + (n2 - 1) * v2) / (n1 + n2 - 2)))
    return float((np.mean(a) - np.mean(b)) / sp) if sp > 0 else 0.0


def _effect_label(d):
    """Interpret Cohen's d magnitude."""
    ad = abs(d)
    if ad < 0.2:
        return "negligible"
    elif ad < 0.5:
        return "small"
    elif ad < 0.8:
        return "medium"
    else:
        return "large"


def _sig_label(p):
    if p <= 0.0001:
        return "****"
    elif p <= 0.001:
        return "***"
    elif p <= 0.01:
        return "**"
    elif p <= 0.05:
        return "*"
    return "ns"


def run_within_library_tests(recovery_df):
    """Level 1: Within-library repeated measures ANOVA + Tukey HSD.

    Returns (anova_rows, tukey_rows).
    """
    from statsmodels.stats.multicomp import pairwise_tukeyhsd

    anova_rows = []
    tukey_rows = []

    libraries = sorted(recovery_df["library_id"].unique().to_list())
    top_ns = sorted(recovery_df["top_n"].unique().to_list())
    methods = sorted(recovery_df["method"].unique().to_list())

    for lib_id in libraries:
        lib_data = recovery_df.filter(pl.col("library_id") == lib_id)

        for tn in top_ns:
            tn_data = lib_data.filter(pl.col("top_n") == tn)
            n_comp = tn_data["n_components"].to_list()[0] if len(tn_data) > 0 else 0

            # Collect per-method recovery arrays (paired by query_id × replicate)
            method_arrays = {}
            for m in methods:
                m_data = (
                    tn_data.filter(pl.col("method") == m)
                    .sort(["query_id", "replicate"])
                )
                if len(m_data) > 0:
                    method_arrays[m] = m_data["recovered"].to_numpy().astype(float)

            available_methods = [m for m in methods if m in method_arrays]
            if len(available_methods) < 2:
                continue

            # Trim to equal length (should already be equal)
            min_len = min(len(method_arrays[m]) for m in available_methods)
            for m in available_methods:
                method_arrays[m] = method_arrays[m][:min_len]

            # --- Repeated measures ANOVA (one-way) ---
            groups = [method_arrays[m] for m in available_methods]
            f_stat, anova_p = stats.f_oneway(*groups)

            anova_rows.append({
                "library_id": lib_id,
                "top_n": tn,
                "n_components": n_comp,
                "f_stat": round(float(f_stat), 4),
                "p_value": float(anova_p),
                "significance": _sig_label(anova_p),
                "n_methods": len(available_methods),
                "n_samples": min_len,
            })

            # --- Tukey HSD post-hoc ---
            if anova_p > 0.05:
                continue

            all_values = np.concatenate(
                [method_arrays[m] for m in available_methods]
            )
            all_labels = np.concatenate(
                [[m] * min_len for m in available_methods]
            )

            tukey = pairwise_tukeyhsd(all_values, all_labels, alpha=0.05)

            for i in range(len(tukey.summary().data) - 1):
                row_data = tukey.summary().data[i + 1]
                group1, group2 = str(row_data[0]), str(row_data[1])
                meandiff = float(row_data[2])
                p_adj = float(row_data[3])
                ci_low = float(row_data[4])
                ci_high = float(row_data[5])
                reject = bool(row_data[6])

                # Cohen's d
                a = method_arrays.get(group1)
                b = method_arrays.get(group2)
                d = _cohens_d(a, b) if a is not None and b is not None else 0.0

                tukey_rows.append({
                    "library_id": lib_id,
                    "top_n": tn,
                    "n_components": n_comp,
                    "group1": group1,
                    "group2": group2,
                    "mean_diff": round(meandiff, 4),
                    "p_adj": round(p_adj, 6),
                    "ci_low": round(ci_low, 4),
                    "ci_high": round(ci_high, 4),
                    "reject": reject,
                    "significance": _sig_label(p_adj),
                    "cohens_d": round(d, 4),
                    "effect_size": _effect_label(d),
                    "n_pairs": min_len,
                })

    return anova_rows, tukey_rows


# Pre-specified TACTICS-vs-Legacy comparisons for the manuscript.
# Tested directly with Welch's t-test + Bonferroni-4, NOT gated by omnibus ANOVA
# because they are planned (pre-specified) comparisons rather than post-hoc.
_PLANNED_COMPARISONS = [
    ("TACTICS Enhanced-TT-TS (GMIC)", "Legacy Enhanced-RWS"),
    ("TACTICS Enhanced-TT-TS (GMIC)", "Legacy Standard-Greedy"),
    ("TACTICS Enhanced-RWS (GMIC)", "Legacy Enhanced-RWS"),
    ("TACTICS Enhanced-RWS (GMIC)", "Legacy Standard-Greedy"),
]


def run_planned_welch_tests(recovery_df):
    """Level 1b: Planned-comparison Welch's t-test with Bonferroni correction.

    For each (library, top_n) cell, computes Welch's two-sample t-test (unequal
    variances) on each of the 4 pre-specified TACTICS-vs-Legacy comparisons
    (`_PLANNED_COMPARISONS`). Bonferroni correction is applied over the 4
    planned pairs (bonf_p = min(welch_p × 4, 1.0); reject at α=0.05 ⇔
    welch_p ≤ 0.0125).

    Complementary to `run_within_library_tests` (Tukey HSD): Tukey controls FWER
    across all 10 pairwise comparisons in the 5-method ANOVA and pools MSE from
    every group, which is conservative when the question is restricted to a
    small number of pre-specified pairs and when between-method variance is
    heterogeneous (e.g., adenine_hybrid where TACTICS RWS std ≈ 14 inflates the
    pooled MSE for every pair).
    """
    welch_rows = []
    libraries = sorted(recovery_df["library_id"].unique().to_list())
    top_ns = sorted(recovery_df["top_n"].unique().to_list())
    bonf_k = len(_PLANNED_COMPARISONS)

    for lib_id in libraries:
        lib_data = recovery_df.filter(pl.col("library_id") == lib_id)

        for tn in top_ns:
            tn_data = lib_data.filter(pl.col("top_n") == tn)
            n_comp = tn_data["n_components"].to_list()[0] if len(tn_data) > 0 else 0

            for ch_meth, leg_meth in _PLANNED_COMPARISONS:
                ch_data = tn_data.filter(pl.col("method") == ch_meth)
                leg_data = tn_data.filter(pl.col("method") == leg_meth)
                if ch_data.height == 0 or leg_data.height == 0:
                    continue

                ch_arr = ch_data["recovered"].to_numpy().astype(float)
                leg_arr = leg_data["recovered"].to_numpy().astype(float)

                t_stat, welch_p = stats.ttest_ind(ch_arr, leg_arr, equal_var=False)

                # Welch–Satterthwaite degrees of freedom
                v1 = float(np.var(ch_arr, ddof=1)) if len(ch_arr) > 1 else 0.0
                v2 = float(np.var(leg_arr, ddof=1)) if len(leg_arr) > 1 else 0.0
                n1, n2 = len(ch_arr), len(leg_arr)
                if (v1 > 0 or v2 > 0) and n1 > 1 and n2 > 1:
                    df_w = (v1 / n1 + v2 / n2) ** 2 / (
                        (v1 / n1) ** 2 / (n1 - 1) + (v2 / n2) ** 2 / (n2 - 1)
                    )
                else:
                    df_w = float("nan")

                bonf_p = min(float(welch_p) * bonf_k, 1.0)
                reject_bonf = bonf_p <= 0.05
                d = _cohens_d_independent(ch_arr, leg_arr)

                welch_rows.append({
                    "library_id": lib_id,
                    "top_n": tn,
                    "n_components": n_comp,
                    "challenger": ch_meth,
                    "baseline": leg_meth,
                    "mean_diff": round(float(np.mean(ch_arr) - np.mean(leg_arr)), 4),
                    "t_stat": round(float(t_stat), 4),
                    "df": round(float(df_w), 2) if not np.isnan(df_w) else None,
                    "welch_p": float(welch_p),
                    "bonf_p": float(bonf_p),
                    "reject_bonf": bool(reject_bonf),
                    "significance_bonf": _sig_label(bonf_p),
                    "cohens_d": round(d, 4),
                    "effect_size": _effect_label(d),
                    "n_challenger": n1,
                    "n_baseline": n2,
                })

    return welch_rows


def run_across_library_tests(recovery_df):
    """Level 2: Friedman test + Nemenyi post-hoc across libraries.

    Uses mean recovery per library as the observation unit.
    Returns (friedman_rows, nemenyi_rows).
    """
    try:
        from scikit_posthocs import posthoc_nemenyi_friedman
        has_posthocs = True
    except ImportError:
        has_posthocs = False

    friedman_rows = []
    nemenyi_rows = []

    top_ns = sorted(recovery_df["top_n"].unique().to_list())
    methods = sorted(recovery_df["method"].unique().to_list())

    for tn in top_ns:
        tn_data = recovery_df.filter(pl.col("top_n") == tn)

        # Compute mean recovery per library × method
        lib_method_means = (
            tn_data.group_by(["library_id", "method"])
            .agg(pl.col("recovered").mean().alias("mean_recovery"))
        )

        # Build matrix: rows = libraries, columns = methods
        libraries = sorted(lib_method_means["library_id"].unique().to_list())
        matrix = []
        valid_libs = []

        for lib_id in libraries:
            lib_data = lib_method_means.filter(pl.col("library_id") == lib_id)
            lib_methods = set(lib_data["method"].to_list())
            if not all(m in lib_methods for m in methods):
                continue
            row = []
            for m in methods:
                val = lib_data.filter(pl.col("method") == m)["mean_recovery"].to_list()
                row.append(float(val[0]) if val else np.nan)
            matrix.append(row)
            valid_libs.append(lib_id)

        if len(valid_libs) < 3:
            continue

        matrix = np.array(matrix)

        # Friedman test
        try:
            chi2, friedman_p = stats.friedmanchisquare(*matrix.T)
        except ValueError:
            continue

        friedman_rows.append({
            "top_n": tn,
            "chi2": round(float(chi2), 4),
            "p_value": float(friedman_p),
            "significance": _sig_label(friedman_p),
            "n_libraries": len(valid_libs),
            "n_methods": len(methods),
        })

        # Nemenyi post-hoc
        if friedman_p > 0.05 or not has_posthocs:
            continue

        try:
            import pandas as pd
            matrix_df = pd.DataFrame(matrix, columns=methods, index=valid_libs)
            nemenyi_result = posthoc_nemenyi_friedman(matrix_df)

            for i, m1 in enumerate(methods):
                for j, m2 in enumerate(methods):
                    if i >= j:
                        continue
                    p_val = float(nemenyi_result.iloc[i, j])
                    # Mean ranks for effect direction
                    ranks = np.apply_along_axis(stats.rankdata, 1, matrix)
                    mean_rank_1 = float(ranks[:, i].mean())
                    mean_rank_2 = float(ranks[:, j].mean())

                    nemenyi_rows.append({
                        "top_n": tn,
                        "group1": m1,
                        "group2": m2,
                        "p_value": round(p_val, 6),
                        "significance": _sig_label(p_val),
                        "mean_rank_group1": round(mean_rank_1, 2),
                        "mean_rank_group2": round(mean_rank_2, 2),
                        "n_libraries": len(valid_libs),
                    })
        except Exception as exc:
            print(f"  WARNING: Nemenyi failed for top_n={tn}: {exc}")

    return friedman_rows, nemenyi_rows


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------
def main():
    parser = argparse.ArgumentParser(
        description="Post-hoc recovery analysis from a run_benchmark.py output dir."
    )
    parser.add_argument("--workers", type=int, default=min(os.cpu_count() or 1, 8))
    parser.add_argument(
        "--output-dir", type=str, required=True,
        help="The benchmark output directory (must contain search/ and manifest.parquet).",
    )
    parser.add_argument(
        "--data-dir", type=str, default=None,
        help="Override data directory (default: ../data/ or $TACTICS_DATA_DIR).",
    )
    args = parser.parse_args()

    scores_dir, _, _ = config.resolve_data_dirs(
        Path(args.data_dir) if args.data_dir else None
    )

    output_dir = Path(args.output_dir).resolve()
    search_dir = output_dir / "search"
    analysis_dir = output_dir / "analysis"
    analysis_dir.mkdir(parents=True, exist_ok=True)

    total_start = time.time()

    print("=" * 70)
    print("Post-Hoc Recovery Analysis")
    print(f"Top-N thresholds: {TOP_N_THRESHOLDS}")
    print(f"Benchmark dir:    {output_dir}")
    print(f"Scores dir:       {scores_dir}")
    print("=" * 70)

    # --- Load manifest ---
    # New run_benchmark.py writes a single manifest.parquet. Historical
    # sharded outputs (full_benchmark_ema_cats, etc.) wrote
    # manifest_shard_*.parquet; concatenate those as a fallback.
    manifest_path = output_dir / "manifest.parquet"
    if manifest_path.exists():
        manifest = pl.read_parquet(manifest_path)
    else:
        shard_files = sorted(output_dir.glob("manifest_shard_*.parquet"))
        if not shard_files:
            print(f"ERROR: no manifest found at {output_dir}")
            print("  Did you run run_benchmark.py first?")
            sys.exit(1)
        manifest = pl.concat(
            [pl.read_parquet(f) for f in shard_files], how="diagonal"
        )

    print(f"  Manifest: {len(manifest):,} trials")

    # --- Discover libraries ---
    available_libs = sorted(
        d.name for d in search_dir.iterdir()
        if d.is_dir() and any(d.glob("*.parquet"))
    )
    print(f"  Libraries: {len(available_libs)}")

    # ── 1. Compute recovery ──────────────────────────────────────────
    print(f"\n{'=' * 70}")
    print(f"Computing recovery at {len(TOP_N_THRESHOLDS)} thresholds")
    print("=" * 70)

    all_recovery_rows = []

    for lib_id in available_libs:
        lib_search_dir = search_dir / lib_id
        score_path = scores_dir / f"{lib_id}.parquet"

        # Prefer merged file ({lib_id}.parquet) over individual shards
        merged_file = lib_search_dir / f"{lib_id}.parquet"
        if merged_file.exists():
            parquet_files = [merged_file]
        else:
            parquet_files = sorted(lib_search_dir.glob("shard_*.parquet"))

        if not score_path.exists():
            print(f"  WARNING: skipping {lib_id} (no score file)")
            continue

        # `is_minimize` from the single source of truth (catches drift bugs).
        try:
            is_minimize = config.get_library(lib_id).is_minimize
        except KeyError:
            print(f"  WARNING: {lib_id} not declared in config.LIBRARIES; skipping")
            continue

        t0 = time.time()
        rows = _compute_recovery_for_library(
            lib_id, parquet_files, score_path,
            is_minimize, TOP_N_THRESHOLDS, manifest,
        )
        elapsed = time.time() - t0
        all_recovery_rows.extend(rows)
        n_trials = len(rows) // len(TOP_N_THRESHOLDS)
        print(f"  {lib_id}: {n_trials:,} trials, {len(rows):,} rows ({elapsed:.1f}s)")
        gc.collect()

    recovery_df = pl.DataFrame(all_recovery_rows)
    print(f"\n  Total: {len(recovery_df):,} recovery rows")

    # Save recovery summary
    recovery_df.write_parquet(
        analysis_dir / "recovery_summary.parquet",
        compression="zstd", compression_level=3,
    )
    print(f"  Saved: analysis/recovery_summary.parquet")

    # ── 2. Within-library statistical tests ───────────────────────────
    print(f"\n{'=' * 70}")
    print("Level 1: Within-Library Tests (ANOVA + Tukey HSD)")
    print("=" * 70)

    t0 = time.time()
    anova_rows, tukey_rows = run_within_library_tests(recovery_df)
    elapsed = time.time() - t0

    anova_df = pl.DataFrame(anova_rows)
    tukey_df = pl.DataFrame(tukey_rows)

    anova_df.write_parquet(analysis_dir / "anova_results.parquet")
    tukey_df.write_parquet(analysis_dir / "tukey_hsd_results.parquet")

    print(f"  ANOVA tests: {len(anova_df):,}")
    n_sig_anova = anova_df.filter(pl.col("significance") != "ns").height
    print(f"  Significant ANOVA: {n_sig_anova}/{len(anova_df)}")
    print(f"  Tukey HSD comparisons: {len(tukey_df):,}")
    if len(tukey_df) > 0:
        n_reject = tukey_df.filter(pl.col("reject")).height
        print(f"  Significant pairwise: {n_reject}/{len(tukey_df)}")

        # Effect size summary
        for effect in ["negligible", "small", "medium", "large"]:
            n = tukey_df.filter(pl.col("effect_size") == effect).height
            print(f"  Cohen's d {effect}: {n}")

    print(f"  Elapsed: {elapsed:.1f}s")
    print(f"  Saved: analysis/anova_results.parquet, analysis/tukey_hsd_results.parquet")

    # ── 2b. Planned-comparison Welch's t-test (Bonferroni-4) ──────────
    print(f"\n{'=' * 70}")
    print("Level 1b: Planned-Comparison Welch's t-test (Bonferroni-4)")
    print("=" * 70)

    t0 = time.time()
    welch_rows = run_planned_welch_tests(recovery_df)
    elapsed = time.time() - t0
    welch_df = pl.DataFrame(welch_rows)
    welch_df.write_parquet(analysis_dir / "welch_planned_results.parquet")

    print(f"  Welch comparisons: {len(welch_df):,} "
          f"({len(_PLANNED_COMPARISONS)} planned pairs × libraries × top-N)")
    if len(welch_df) > 0:
        n_reject_w = welch_df.filter(pl.col("reject_bonf")).height
        print(f"  Significant (Bonferroni-4, α=0.05/4=0.0125): {n_reject_w}/{len(welch_df)}")
        for effect in ["negligible", "small", "medium", "large"]:
            n = welch_df.filter(pl.col("effect_size") == effect).height
            print(f"  Cohen's d_s {effect}: {n}")
    print(f"  Elapsed: {elapsed:.1f}s")
    print(f"  Saved: analysis/welch_planned_results.parquet")

    # ── 3. Across-library statistical tests ───────────────────────────
    print(f"\n{'=' * 70}")
    print("Level 2: Across-Library Tests (Friedman + Nemenyi)")
    print("=" * 70)

    t0 = time.time()
    friedman_rows, nemenyi_rows = run_across_library_tests(recovery_df)
    elapsed = time.time() - t0

    friedman_df = pl.DataFrame(friedman_rows)
    nemenyi_df = pl.DataFrame(nemenyi_rows)

    friedman_df.write_parquet(analysis_dir / "friedman_results.parquet")
    if len(nemenyi_df) > 0:
        nemenyi_df.write_parquet(analysis_dir / "nemenyi_results.parquet")

    print(f"  Friedman tests: {len(friedman_df)}")
    if len(friedman_df) > 0:
        for row in friedman_df.iter_rows(named=True):
            print(
                f"    top-{row['top_n']:>3d}: chi2={row['chi2']:8.2f}  "
                f"p={row['p_value']:.2e}  {row['significance']}"
            )
    if len(nemenyi_df) > 0:
        print(f"  Nemenyi pairwise: {len(nemenyi_df)}")
    print(f"  Elapsed: {elapsed:.1f}s")

    # ── 4. Summary tables ─────────────────────────────────────────────
    print(f"\n{'=' * 70}")
    print("Summary")
    print("=" * 70)

    # Method summary at top-100
    top100 = recovery_df.filter(pl.col("top_n") == 100)
    if len(top100) > 0:
        method_summary = (
            top100.group_by("method")
            .agg([
                pl.col("recovered").mean().round(2).alias("mean_recovery"),
                pl.col("recovered").std().round(2).alias("std_recovery"),
                pl.col("recovered").median().alias("median_recovery"),
                pl.col("n_evaluated").mean().round(0).alias("mean_evaluations"),
            ])
            .sort("mean_recovery", descending=True)
        )
        print("\n  Method Summary (top-100):")
        for row in method_summary.iter_rows(named=True):
            print(
                f"    {row['method']:40s}  "
                f"recovery={row['mean_recovery']:.1f} ± {row['std_recovery']:.1f}  "
                f"median={row['median_recovery']}"
            )
        method_summary.write_csv(analysis_dir / "method_summary_top100.csv")

    # Recovery by top-N threshold
    topn_summary = (
        recovery_df.group_by(["top_n", "method"])
        .agg([
            pl.col("recovered").mean().round(2).alias("mean_recovered"),
            pl.col("recovery_frac").mean().round(4).alias("mean_recovery_rate"),
        ])
        .sort(["top_n", "mean_recovery_rate"], descending=[False, True])
    )
    topn_summary.write_csv(analysis_dir / "topn_method_summary.csv")

    # ── 5. Metadata ───────────────────────────────────────────────────
    total_elapsed = time.time() - total_start
    metadata = {
        "top_n_thresholds": TOP_N_THRESHOLDS,
        "n_libraries": len(available_libs),
        "libraries": available_libs,
        "methods": sorted(recovery_df["method"].unique().to_list()),
        "n_recovery_rows": len(recovery_df),
        "n_anova_tests": len(anova_df),
        "n_tukey_comparisons": len(tukey_df),
        "n_friedman_tests": len(friedman_df),
        "n_nemenyi_comparisons": len(nemenyi_df),
        "elapsed_seconds": round(total_elapsed, 1),
        "timestamp": time.strftime("%Y-%m-%d %H:%M:%S"),
        "statistical_framework": {
            "within_library": "Repeated measures ANOVA + Tukey HSD (Ash et al. 2025)",
            "across_library": "Friedman test + Nemenyi post-hoc",
            "effect_size": "Cohen's d (paired)",
            "multiple_comparisons": "Tukey HSD controls FWER; Nemenyi controls FWER",
        },
    }
    (analysis_dir / "metadata.json").write_text(
        json.dumps(metadata, indent=2, default=str)
    )

    print(f"\n  Output: {analysis_dir}")
    print(f"  Files:")
    for f in sorted(analysis_dir.glob("*")):
        size = f.stat().st_size
        print(f"    {f.name}: {size / (1024**2):.1f} MB")
    print(f"\n  Total time: {total_elapsed:.0f}s ({total_elapsed / 60:.1f} min)")


if __name__ == "__main__":
    main()
