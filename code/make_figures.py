#!/usr/bin/env python
"""TACTICS Paper 1 — figure regeneration from posthoc outputs.

Reads `recovery_summary.parquet` (produced by `run_posthoc.py`) and writes
publication-quality PDFs into the manuscript's `../figures/` directory.

This is the headless / non-marimo counterpart to `tutorials/manuscript_plots.py`
in the TACTICS engine repo. Each manuscript figure is produced by a single
function; the CLI invokes them all sequentially.

Usage
-----
    # All figures
    python make_figures.py --output-dir ../outputs/run1

    # One figure by name
    python make_figures.py --output-dir ../outputs/run1 \\
        --figures-dir ../figures --only fig-rocs-recovery-topn

    # Override figures directory
    python make_figures.py --output-dir ../outputs/run1 \\
        --figures-dir ../my-figs

Outputs
-------
    {figures-dir}/
    ├── fig-rocs-recovery-topn.pdf            (Results §Headline / Top-N sensitivity)
    ├── fig-docking-recovery-topn-fred.pdf    (Results §Headline, FRED docking)
    ├── fig-docking-recovery-topn-hybrid.pdf  (Results §Cross-pipeline, HYBRID)
    ├── fig-per-library-{lib_id}.pdf          (per-library top-N curves)
    ├── fig-zhao5-extended-{pair}.pdf         (Discussion §ROCS top-N decay)
    └── fig-headline-per-library-delta.pdf    (Results §Headline, Δ-bars)

The set above is the *minimum* needed for the manuscript's drafted sections
(§Headline empirical claim, §Cross-docking-pipeline validation, §Top-N
sensitivity, §TACTICS as efficient learning, §ROCS top-N decay). Additional
figures (SAR posterior-separation, Tukey CI plots) live as TODO functions
near the bottom of this file — port them from
`tutorials/manuscript_plots.py` in the engine repo when needed.
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import polars as pl

# Make `config` importable.
CODE_DIR = Path(__file__).resolve().parent
sys.path.insert(0, str(CODE_DIR))

import config


# =============================================================================
# Style / palette (matches the marimo notebook so figures are visually
# consistent with the prior exploratory analysis)
# =============================================================================

METHOD_COLORS = {
    config.METHOD_TACTICS_TTTS:   "#E45756",
    config.METHOD_TACTICS_RWS:    "#4C78A8",
    config.METHOD_TACTICS_GREEDY: "#F28E2B",
    config.METHOD_LEGACY_TS:      "#76B7B2",
    config.METHOD_LEGACY_RWS:     "#B07AA1",
}
METHOD_MARKERS = {
    config.METHOD_TACTICS_TTTS:   "D",
    config.METHOD_TACTICS_RWS:    "o",
    config.METHOD_TACTICS_GREEDY: "P",
    config.METHOD_LEGACY_TS:      "s",
    config.METHOD_LEGACY_RWS:     "^",
}
METHOD_ORDER = [
    config.METHOD_TACTICS_TTTS,
    config.METHOD_TACTICS_RWS,
    config.METHOD_TACTICS_GREEDY,
    config.METHOD_LEGACY_TS,
    config.METHOD_LEGACY_RWS,
]

# Libraries used in cross-pipeline panels — the FRED/HYBRID pairs.
FRED_DOCKING_LIBS = ["adenine", "thrombin", "amide", "quinazoline"]
HYBRID_DOCKING_LIBS = [f"{lib}_hybrid" for lib in FRED_DOCKING_LIBS]
ALL_DOCKING_LIBS = FRED_DOCKING_LIBS + HYBRID_DOCKING_LIBS


# =============================================================================
# Plot helpers
# =============================================================================

def _save(fig, path: Path) -> None:
    """Save with consistent settings and print confirmation."""
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, format="pdf", bbox_inches="tight", dpi=300,
                facecolor="white")
    plt.close(fig)
    print(f"  wrote {path}")


def _plot_recovery_curves(
    ax, agg: pl.DataFrame, methods: list[str], title: str,
    show_legend: bool = False,
):
    """Common recovery-vs-top-N curve plotter (one panel)."""
    ax.set_facecolor("white")
    for method in methods:
        mdata = agg.filter(pl.col("method") == method).sort("top_n")
        if len(mdata) == 0:
            continue
        x = mdata["top_n"].to_numpy()
        y = mdata["mean_frac"].to_numpy() * 100
        se = mdata["se_frac"].to_numpy() * 100
        color = METHOD_COLORS.get(method, "#999999")
        marker = METHOD_MARKERS.get(method, "o")
        ax.plot(x, y, marker=marker, color=color, linewidth=2,
                markersize=7, label=method, zorder=3)
        ax.fill_between(x, y - 1.96 * se, y + 1.96 * se,
                        alpha=0.15, color=color, zorder=2)
    ax.set_xlabel("Top-N Threshold", fontsize=14, color="black")
    if title:
        ax.set_title(title, fontsize=15, fontweight="bold", color="black")
    if len(agg) > 0:
        ax.set_xticks(sorted(agg["top_n"].unique().to_list()))
    ax.tick_params(colors="black", labelsize=12)
    ax.grid(axis="both", alpha=0.3, color="grey", zorder=1)
    for spine in ax.spines.values():
        spine.set_color("black")


def _aggregate(df: pl.DataFrame, group_by: list[str]) -> pl.DataFrame:
    """Mean + standard error of recovery_frac, grouped by the given columns."""
    return (
        df.group_by(group_by)
        .agg([
            pl.col("recovery_frac").mean().alias("mean_frac"),
            pl.col("recovery_frac").std().alias("std_frac"),
            pl.col("recovery_frac").count().alias("n"),
        ])
        .with_columns(
            (pl.col("std_frac") / pl.col("n").sqrt()).alias("se_frac")
        )
        .sort(group_by)
    )


def _annotate_legend(fig, ax, n_cols: int = 3):
    handles, labels = ax.get_legend_handles_labels()
    fig.legend(
        handles, labels,
        loc="lower center", ncol=n_cols, fontsize=12,
        facecolor="white", edgecolor="black", labelcolor="black",
        bbox_to_anchor=(0.5, -0.08),
    )


# =============================================================================
# Figure functions
# =============================================================================

def fig_rocs_recovery_topn(recovery_df: pl.DataFrame, out_path: Path) -> None:
    """ROCS recovery vs top-N, split by 2-component / 3-component panels.

    Manuscript §Headline empirical claim / §Top-N sensitivity.
    """
    rocs_df = recovery_df.filter(~pl.col("library_id").is_in(ALL_DOCKING_LIBS))
    if len(rocs_df) == 0:
        print(f"  skip {out_path.name}: no ROCS data")
        return

    fig, axes = plt.subplots(1, 2, figsize=(16, 6), facecolor="white",
                             sharey=True)
    for panel, n_comp in enumerate([2, 3]):
        comp = rocs_df.filter(pl.col("n_components") == n_comp)
        agg = _aggregate(comp, ["method", "top_n"])
        _plot_recovery_curves(
            axes[panel], agg, METHOD_ORDER,
            title=f"{n_comp}-Component Libraries",
        )

    axes[0].set_ylabel("% Recovery", fontsize=14, color="black")
    _annotate_legend(fig, axes[0])
    fig.suptitle("Mean % Recovery vs Top-N Threshold (ROCS Libraries)",
                 fontsize=15, fontweight="bold", color="black", y=1.01)
    fig.tight_layout()
    _save(fig, out_path)


def fig_docking_recovery_topn(
    recovery_df: pl.DataFrame, out_path: Path, pipeline: str,
) -> None:
    """Docking recovery vs top-N for either FRED or HYBRID pipeline.

    Manuscript §Headline (FRED), §Cross-docking-pipeline validation (HYBRID).
    """
    if pipeline == "fred":
        libs = FRED_DOCKING_LIBS
        label = "FRED"
    elif pipeline == "hybrid":
        libs = HYBRID_DOCKING_LIBS
        label = "HYBRID"
    else:
        raise ValueError(f"pipeline must be 'fred' or 'hybrid', got {pipeline!r}")

    dock_df = recovery_df.filter(pl.col("library_id").is_in(libs))
    if len(dock_df) == 0:
        print(f"  skip {out_path.name}: no {label} docking data")
        return

    fig, ax = plt.subplots(1, 1, figsize=(9, 6), facecolor="white")
    agg = _aggregate(dock_df, ["method", "top_n"])
    _plot_recovery_curves(ax, agg, METHOD_ORDER, title="")
    ax.set_ylabel("% Recovery", fontsize=14, color="black")
    _annotate_legend(fig, ax)
    fig.suptitle(f"Mean % Recovery vs Top-N Threshold ({label} Docking)",
                 fontsize=15, fontweight="bold", color="black", y=1.01)
    fig.tight_layout()
    _save(fig, out_path)


def fig_per_library_topn(
    recovery_df: pl.DataFrame, out_path: Path, lib_id: str,
) -> None:
    """Per-library top-N curve. Used for any docking library showcased
    in the manuscript (adenine FRED/HYBRID, thrombin HYBRID, etc.)."""
    lib_df = recovery_df.filter(pl.col("library_id") == lib_id)
    if len(lib_df) == 0:
        print(f"  skip {out_path.name}: no data for {lib_id!r}")
        return

    fig, ax = plt.subplots(1, 1, figsize=(9, 6), facecolor="white")
    agg = _aggregate(lib_df, ["method", "top_n"])
    _plot_recovery_curves(ax, agg, METHOD_ORDER, title=lib_id)
    ax.set_ylabel("% Recovery", fontsize=14, color="black")
    _annotate_legend(fig, ax)
    fig.tight_layout()
    _save(fig, out_path)


def fig_headline_per_library_delta(
    recovery_df: pl.DataFrame, out_path: Path, top_n: int = 100,
) -> None:
    """Per-library Δ-recovery bar plot at a single top-N threshold.

    Each library gets one bar per TACTICS method showing the gap vs the
    better Legacy method on that library. Drives the headline empirical
    claim in §Results.
    """
    at_n = recovery_df.filter(pl.col("top_n") == top_n)
    if len(at_n) == 0:
        print(f"  skip {out_path.name}: no data at top-{top_n}")
        return

    # Mean recovery_frac per (library, method).
    mean_df = at_n.group_by(["library_id", "method"]).agg(
        pl.col("recovery_frac").mean().alias("mean")
    )
    pivoted = mean_df.pivot(on="method", index="library_id", values="mean")

    libs = sorted(pivoted["library_id"].to_list())
    rows = []
    for lib in libs:
        row = pivoted.filter(pl.col("library_id") == lib).row(0, named=True)
        best_legacy = max(
            row.get(config.METHOD_LEGACY_TS, 0) or 0,
            row.get(config.METHOD_LEGACY_RWS, 0) or 0,
        )
        delta_ttts = (row.get(config.METHOD_TACTICS_TTTS, 0) or 0) - best_legacy
        delta_rws  = (row.get(config.METHOD_TACTICS_RWS, 0)  or 0) - best_legacy
        rows.append({"library_id": lib, "delta_ttts": delta_ttts * 100,
                     "delta_rws": delta_rws * 100})

    delta_df = pl.DataFrame(rows).sort("delta_ttts", descending=True)

    fig, ax = plt.subplots(1, 1, figsize=(14, 6), facecolor="white")
    x = np.arange(len(delta_df))
    width = 0.4
    ax.bar(x - width / 2, delta_df["delta_ttts"].to_numpy(),
           width, color=METHOD_COLORS[config.METHOD_TACTICS_TTTS],
           label="TACTICS TT-TS − best Legacy", edgecolor="black")
    ax.bar(x + width / 2, delta_df["delta_rws"].to_numpy(),
           width, color=METHOD_COLORS[config.METHOD_TACTICS_RWS],
           label="TACTICS RWS − best Legacy", edgecolor="black")
    ax.axhline(0, color="black", linewidth=1)
    ax.set_xticks(x)
    ax.set_xticklabels(delta_df["library_id"].to_list(),
                       rotation=60, ha="right", fontsize=10)
    ax.set_ylabel(f"Δ % Recovery at top-{top_n} (vs better Legacy)",
                  fontsize=13)
    ax.set_title(f"Per-library TACTICS advantage at top-{top_n}",
                 fontsize=15, fontweight="bold")
    ax.tick_params(colors="black", labelsize=11)
    ax.legend(fontsize=11, loc="upper right")
    ax.grid(axis="y", alpha=0.3)
    for spine in ax.spines.values():
        spine.set_color("black")
    fig.tight_layout()
    _save(fig, out_path)


def fig_zhao5_extended(
    recovery_df: pl.DataFrame, out_path: Path,
    challenger: str, baseline: str, label: str,
) -> None:
    """ROCS top-N decay (Zhao 2025 Fig 5 extended).

    For each ROCS library, plots the per-library Δ (challenger − baseline)
    as a function of top-N, showing that the Legacy RWS decay is steeper
    than TACTICS (Discussion §ROCS top-N decay).
    """
    rocs_df = recovery_df.filter(
        (~pl.col("library_id").is_in(ALL_DOCKING_LIBS))
        & pl.col("method").is_in([challenger, baseline])
    )
    if len(rocs_df) == 0:
        print(f"  skip {out_path.name}: no ROCS data")
        return

    # Per-library mean at each top-N for both methods.
    per_lib = (
        rocs_df.group_by(["library_id", "method", "top_n", "n_components"])
        .agg(pl.col("recovery_frac").mean().alias("mean"))
    )

    fig, axes = plt.subplots(1, 2, figsize=(16, 6), facecolor="white",
                             sharey=True)
    for panel, n_comp in enumerate([2, 3]):
        ax = axes[panel]
        ax.set_facecolor("white")
        comp = per_lib.filter(pl.col("n_components") == n_comp)
        libs = sorted(comp["library_id"].unique().to_list())
        if not libs:
            continue
        for lib in libs:
            lib_data = comp.filter(pl.col("library_id") == lib)
            ch = lib_data.filter(pl.col("method") == challenger).sort("top_n")
            ba = lib_data.filter(pl.col("method") == baseline).sort("top_n")
            if len(ch) == 0 or len(ba) == 0:
                continue
            common_n = sorted(
                set(ch["top_n"].to_list()) & set(ba["top_n"].to_list())
            )
            ch = ch.filter(pl.col("top_n").is_in(common_n)).sort("top_n")
            ba = ba.filter(pl.col("top_n").is_in(common_n)).sort("top_n")
            delta = (ch["mean"].to_numpy() - ba["mean"].to_numpy()) * 100
            ax.plot(common_n, delta, alpha=0.6, linewidth=1.5, marker="o",
                    markersize=4)
        ax.axhline(0, color="black", linewidth=1, linestyle="--", alpha=0.6)
        ax.set_xlabel("Top-N Threshold", fontsize=14)
        ax.set_title(f"{n_comp}-Component Libraries", fontsize=15,
                     fontweight="bold")
        ax.grid(alpha=0.3)
        ax.tick_params(labelsize=12)
        for spine in ax.spines.values():
            spine.set_color("black")

    axes[0].set_ylabel(f"Δ % Recovery\n({label})", fontsize=13)
    fig.suptitle(f"Per-library Δ recovery vs top-N — {label}",
                 fontsize=15, fontweight="bold", y=1.01)
    fig.tight_layout()
    _save(fig, out_path)


# =============================================================================
# TODO — porting remaining figures from tutorials/manuscript_plots.py
# =============================================================================
#
# The following figures from the engine-repo marimo notebook are not yet
# ported. They depend on data sources beyond `recovery_summary.parquet`
# and so need additional plumbing in this script:
#
#   fig-sar-posterior-separation-*.pdf
#       Riley-style z(mean) vs z(std) plots per docking library. Needs
#       per-reagent posterior summaries (computed from raw search shards
#       in tutorials/manuscript_plots.py around line ~2200). Port when
#       §Three-axis SAR-landscape framework figures are needed.
#
#   fig-tukey-ci-{lib_id}-top{N}.pdf
#       Simultaneous CI plots from Tukey HSD output. Needs
#       `tukey_hsd_results.parquet` + per-library reformatting. Port when
#       §Statistical analysis supplementary figures are needed.
#
#   fig-adenine-sensitivity.pdf
#       Pre-merge (without amidine_035) recovery comparison. Needs a
#       separate `premerge_adenine_recovery.parquet`; the run script for
#       producing it lives in the engine repo at
#       examples/run_premerge_adenine_recovery.py.
#
# To port any of these: open the relevant `@app.cell` in
# tutorials/manuscript_plots.py, extract the matplotlib code (ignore the
# marimo dropdowns and download widgets), and add a `fig_*` function here.


# =============================================================================
# CLI
# =============================================================================

FIGURE_REGISTRY: dict[str, dict] = {
    "fig-rocs-recovery-topn": {
        "fn": "fig_rocs_recovery_topn",
        "kwargs": {},
        "section": "Results §Headline / Top-N sensitivity",
    },
    "fig-docking-recovery-topn-fred": {
        "fn": "fig_docking_recovery_topn",
        "kwargs": {"pipeline": "fred"},
        "section": "Results §Headline empirical claim (FRED)",
    },
    "fig-docking-recovery-topn-hybrid": {
        "fn": "fig_docking_recovery_topn",
        "kwargs": {"pipeline": "hybrid"},
        "section": "Results §Cross-docking-pipeline validation (HYBRID)",
    },
    "fig-headline-per-library-delta": {
        "fn": "fig_headline_per_library_delta",
        "kwargs": {"top_n": 100},
        "section": "Results §Headline empirical claim (Δ-bars)",
    },
    "fig-zhao5-extended-tactics-rws-vs-legacy-rws": {
        "fn": "fig_zhao5_extended",
        "kwargs": {
            "challenger": config.METHOD_TACTICS_RWS,
            "baseline":   config.METHOD_LEGACY_RWS,
            "label":      "TACTICS RWS − Legacy RWS",
        },
        "section": "Discussion §ROCS top-N decay",
    },
    "fig-zhao5-extended-tt-ts-vs-legacy-rws": {
        "fn": "fig_zhao5_extended",
        "kwargs": {
            "challenger": config.METHOD_TACTICS_TTTS,
            "baseline":   config.METHOD_LEGACY_RWS,
            "label":      "TACTICS TT-TS − Legacy RWS",
        },
        "section": "Discussion §ROCS top-N decay / §TACTICS as efficient learning",
    },
}

# Per-library top-N panels — generated for each docking library individually.
for lib in ALL_DOCKING_LIBS:
    FIGURE_REGISTRY[f"fig-per-library-{lib}"] = {
        "fn": "fig_per_library_topn",
        "kwargs": {"lib_id": lib},
        "section": "Supplementary / Results showcase",
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--output-dir", type=str, default=None,
        help="Benchmark output directory (must contain analysis/recovery_summary.parquet). "
             "Required unless --list is given.",
    )
    parser.add_argument(
        "--figures-dir", type=str, default=None,
        help="Where to write the PDFs (default: ../figures relative to this script).",
    )
    parser.add_argument(
        "--only", type=str, default=None,
        help="Generate only one figure by name (see --list).",
    )
    parser.add_argument(
        "--list", action="store_true",
        help="List the named figures this script can produce, then exit.",
    )
    args = parser.parse_args()

    if args.list:
        print("Available figures:")
        for name, info in FIGURE_REGISTRY.items():
            print(f"  {name:55s} — {info['section']}")
        return

    if not args.output_dir:
        parser.error("--output-dir is required unless --list is given")

    output_dir = Path(args.output_dir).resolve()
    figures_dir = (
        Path(args.figures_dir).resolve() if args.figures_dir
        else CODE_DIR.parent / "figures"
    )

    recovery_path = output_dir / "analysis" / "recovery_summary.parquet"
    if not recovery_path.exists():
        print(f"ERROR: recovery_summary.parquet not found at {recovery_path}")
        print("  Run run_posthoc.py first.")
        sys.exit(1)

    print(f"Loading {recovery_path}")
    recovery_df = pl.read_parquet(recovery_path)
    print(f"  {len(recovery_df):,} recovery rows")
    print(f"  libraries: {sorted(recovery_df['library_id'].unique().to_list())[:6]}...")
    print(f"  output:    {figures_dir}")
    print()

    fns = globals()
    to_run = (
        {args.only: FIGURE_REGISTRY[args.only]}
        if args.only else FIGURE_REGISTRY
    )
    if args.only and args.only not in FIGURE_REGISTRY:
        print(f"ERROR: unknown figure {args.only!r}. Run with --list to see options.")
        sys.exit(1)

    for name, info in to_run.items():
        fn = fns[info["fn"]]
        out_path = figures_dir / f"{name}.pdf"
        fn(recovery_df, out_path, **info["kwargs"])

    print(f"\nDone — wrote {len(to_run)} figures to {figures_dir}")


if __name__ == "__main__":
    main()
