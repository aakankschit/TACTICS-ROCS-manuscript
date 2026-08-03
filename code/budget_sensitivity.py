"""Budget-sensitivity figure (§3.1): recovery and TACTICS-vs-Legacy Δ vs library-fraction
budget (1%→5%), two-component | three-component, at the top-N recovery window.

TOP_N defaults to 250 — the paper-wide primary window (§3.2–§3.6). The top-100 version
(``--top-n 100``) is the Supporting-Information companion. Standalone offline port of the
"Budget Sensitivity" cells of manuscript_plots_ROCS.py, reading the five
outputs/full_benchmark_{1..5}pct/analysis/recovery_summary.parquet caches (no hpc3).

Convention: per library = mean recovery_frac over queries×replicates; aggregate = mean ± SE
across the 20 ROCS libraries; Δ = best-TACTICS(max TT-TS, T-RWS) − best-Legacy(max RWS, Greedy)
per library, then aggregated. Writes figures/Sensitivity_plots_ROCS[_top100].{pdf,png} @200 dpi,
plus the split ``_lines`` (main text, recovery panels) and ``_bars`` (SI, Δ panels) figures.

Usage: python code/budget_sensitivity.py [--top-n 250|100] [--panels both|lines|bars]
"""
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import polars as pl

REPO = Path(__file__).parent.parent.resolve()
OUT = REPO / "figures"

SHORT = {
    "TACTICS Enhanced-TT-TS (GMIC)": "TT-TS", "TACTICS Enhanced-RWS (GMIC)": "T-RWS",
    "Legacy Enhanced-RWS": "L-RWS", "Legacy Standard-Greedy": "L-Grdy",
}
ORDER = ["TT-TS", "T-RWS", "L-RWS", "L-Grdy"]
LABELS = {"TT-TS": "TACTICS TT-TS (GMIC)", "T-RWS": "TACTICS RWS (GMIC)",
          "L-RWS": "Legacy Enhanced-RWS", "L-Grdy": "Legacy Standard-Greedy"}
COLORS = {"TT-TS": "#E45756", "T-RWS": "#4C78A8", "L-RWS": "#B07AA1", "L-Grdy": "#76B7B2"}
MARKERS = {"TT-TS": "D", "T-RWS": "o", "L-RWS": "^", "L-Grdy": "s"}
NCOMP = {
    "rxn101": 2, "rxn102a": 2, "rxn108b": 2, "rxn111b": 2, "rxn114b": 2,
    "rxn203": 2, "rxn205": 2, "rxn206": 2, "rxn207": 2, "rxn208": 2,
    "amide-suzuki": 3, "betti": 3, "dobener": 3, "groebke-blackburn-bienayme": 3,
    "mannich": 3, "niementowski": 3, "orru": 3, "passerini": 3, "petasis": 3, "poparov": 3,
}


def load(top_n):
    frames = []
    for b in (1, 2, 3, 4, 5):
        p = REPO / f"outputs/full_benchmark_{b}pct/analysis/recovery_summary.parquet"
        if not p.exists():
            print(f"  [skip] {p} missing"); continue
        frames.append(pl.read_parquet(p)
                      .filter((pl.col("top_n") == top_n) & pl.col("method").is_in(list(SHORT))
                              & pl.col("library_id").is_in(set(NCOMP)))
                      .with_columns([pl.col("method").replace_strict(SHORT).alias("m"),
                                     pl.col("library_id").replace_strict(NCOMP).cast(pl.Int64).alias("n_comp"),
                                     pl.lit(b).alias("budget_pct")]))
    df = pl.concat(frames)
    per_lib = (df.group_by(["library_id", "n_comp", "m", "budget_pct"])
               .agg(pl.col("recovery_frac").mean().alias("rec")))
    per_method = (per_lib.group_by(["n_comp", "m", "budget_pct"])
                  .agg([pl.col("rec").mean().alias("mean_rec"), pl.col("rec").std().alias("std_rec"),
                        pl.col("rec").count().alias("n_libs")])
                  .with_columns((pl.col("std_rec") / pl.col("n_libs").sqrt()).alias("se_rec")))
    wide = per_lib.pivot(values="rec", index=["library_id", "n_comp", "budget_pct"], on="m")
    delta = (wide.with_columns([pl.max_horizontal(["TT-TS", "T-RWS"]).alias("best_T"),
                                pl.max_horizontal(["L-RWS", "L-Grdy"]).alias("best_L")])
             .with_columns(((pl.col("best_T") - pl.col("best_L")) * 100).alias("delta_pp")))
    delta_agg = (delta.group_by(["n_comp", "budget_pct"])
                 .agg([pl.col("delta_pp").mean().alias("mean_delta"), pl.col("delta_pp").std().alias("std_delta"),
                       pl.col("delta_pp").count().alias("n_libs")])
                 .with_columns((pl.col("std_delta") / pl.col("n_libs").sqrt()).alias("se_delta"))
                 .sort(["n_comp", "budget_pct"]))
    return per_method, delta_agg


def _dodge():
    n = len(ORDER); span = 0.28
    return {m: (i - (n - 1) / 2) * (span / (n - 1)) for i, m in enumerate(ORDER)}


def _delta_ylim(delta_agg):
    dm = delta_agg["mean_delta"].to_numpy(); dse = delta_agg["se_delta"].fill_null(0.0).to_numpy()
    d_hi = float((dm + 1.96 * dse).max()); d_lo = float(min((dm - 1.96 * dse).min(), 0.0))
    dspan = d_hi - d_lo
    return (d_lo - 0.10 * dspan, d_hi + 0.20 * dspan)


def _panel_lines(axL, per_method, nc, top_n, dodge):
    """Recovery vs budget for one component count (top row of the combined figure)."""
    axL.set_facecolor("white")
    sm = per_method.filter(pl.col("n_comp") == nc)
    n_libs = int(sm["n_libs"][0]) if sm.height else 0
    for m in ORDER:
        md = sm.filter(pl.col("m") == m).sort("budget_pct")
        if md.height == 0:
            continue
        x = md["budget_pct"].to_numpy() + dodge[m]
        y = md["mean_rec"].to_numpy() * 100
        se = md["se_rec"].to_numpy() * 100
        axL.errorbar(x, y, yerr=1.96 * se, color=COLORS[m], marker=MARKERS[m], markersize=7,
                     linewidth=2, capsize=4, capthick=1.2, label=LABELS[m], zorder=3)
    axL.set_ylabel(f"Mean Top-{top_n} Recovery (%)", fontsize=12, color="black")
    axL.set_title(f"ROCS {nc}-Component (n = {n_libs} libraries)", fontsize=13, fontweight="bold", color="black")
    axL.grid(alpha=0.3, color="grey", zorder=1); axL.tick_params(colors="black", labelsize=11)
    for sp in axL.spines.values():
        sp.set_color("black")


def _panel_bars(axB, delta_agg, nc, ylim):
    """TACTICS-vs-Legacy Δ vs budget for one component count (bottom row of the combined figure)."""
    axB.set_facecolor("white")
    sd = delta_agg.filter(pl.col("n_comp") == nc).sort("budget_pct")
    x = sd["budget_pct"].to_numpy(); y = sd["mean_delta"].to_numpy(); se = sd["se_delta"].to_numpy()
    axB.bar(x, y, yerr=1.96 * se, color="#4C78A8", alpha=0.85, edgecolor="black", linewidth=0.8,
            capsize=5, error_kw={"linewidth": 1.2, "color": "black"}, zorder=3)
    axB.axhline(0, color="black", linewidth=0.8, zorder=2)
    axB.set_xlabel("Library Fraction (%)", fontsize=12, color="black")
    axB.set_ylabel("Δ Best-TACTICS − Best-Legacy (%)", fontsize=12, color="black")
    axB.set_xticks([1, 2, 3, 4, 5]); axB.set_ylim(ylim)
    axB.grid(axis="y", alpha=0.3, color="grey", zorder=1); axB.tick_params(colors="black", labelsize=11)
    for sp in axB.spines.values():
        sp.set_color("black")
    for xi, yi in zip(x, y):
        axB.text(xi, yi + 0.15, f"{yi:+.2f}", ha="center", va="bottom", fontsize=10,
                 color="black", fontweight="bold")


def _save(fig, stem, top_n):
    fig.savefig(OUT / f"{stem}.pdf", bbox_inches="tight")
    fig.savefig(OUT / f"{stem}.png", dpi=200, bbox_inches="tight")
    plt.close(fig)
    print(f"  wrote {stem}.{{pdf,png}} (top-{top_n})")


def render(per_method, delta_agg, top_n, stem):
    """Combined 2×2: recovery lines (top) over Δ bars (bottom), 2-component | 3-component."""
    dodge = _dodge(); ylim = _delta_ylim(delta_agg)
    fig, axes = plt.subplots(2, 2, figsize=(14, 9), facecolor="white", sharex=True)
    for col, nc in enumerate([2, 3]):
        _panel_lines(axes[0, col], per_method, nc, top_n, dodge)
        _panel_bars(axes[1, col], delta_agg, nc, ylim)
    h, l = axes[0, 0].get_legend_handles_labels()
    fig.legend(h, l, loc="lower center", ncol=5, fontsize=11, facecolor="white",
               edgecolor="black", labelcolor="black", bbox_to_anchor=(0.5, -0.04))
    fig.suptitle(f"Budget Sensitivity — ROCS Libraries (Top-{top_n} Recovery)",
                 fontsize=14, fontweight="bold", color="black", y=1.00)
    fig.tight_layout(rect=[0, 0.04, 1, 0.98])
    _save(fig, stem, top_n)


def render_lines(per_method, top_n, stem):
    """Main-text 1×2: recovery lines only. Carries the x-axis the combined figure shared downward."""
    dodge = _dodge()
    fig, axes = plt.subplots(1, 2, figsize=(14, 5), facecolor="white", sharex=True)
    for col, nc in enumerate([2, 3]):
        _panel_lines(axes[col], per_method, nc, top_n, dodge)
        axes[col].set_xlabel("Library Fraction (%)", fontsize=12, color="black")
        axes[col].set_xticks([1, 2, 3, 4, 5])
    h, l = axes[0].get_legend_handles_labels()
    fig.legend(h, l, loc="lower center", ncol=5, fontsize=11, facecolor="white",
               edgecolor="black", labelcolor="black", bbox_to_anchor=(0.5, -0.08))
    fig.suptitle(f"Budget Sensitivity — ROCS Libraries (Top-{top_n} Recovery)",
                 fontsize=14, fontweight="bold", color="black", y=1.00)
    fig.tight_layout(rect=[0, 0.02, 1, 0.96])
    _save(fig, stem, top_n)


def render_bars(delta_agg, top_n, stem):
    """SI 1×2: TACTICS-vs-Legacy Δ bars only."""
    ylim = _delta_ylim(delta_agg)
    fig, axes = plt.subplots(1, 2, figsize=(14, 5), facecolor="white", sharex=True)
    for col, nc in enumerate([2, 3]):
        _panel_bars(axes[col], delta_agg, nc, ylim)
        axes[col].set_title(f"ROCS {nc}-Component", fontsize=13, fontweight="bold", color="black")
    fig.suptitle(f"Budget Sensitivity — Best-TACTICS − Best-Legacy (Top-{top_n} Recovery)",
                 fontsize=14, fontweight="bold", color="black", y=1.00)
    fig.tight_layout(rect=[0, 0, 1, 0.96])
    _save(fig, stem, top_n)


def report(delta_agg):
    """Console: the leads used in §3.1 prose."""
    for b in (1, 2):
        row = delta_agg.filter(pl.col("budget_pct") == b)
        print(f"    {b}%: Δ(best-T−best-L)  2-comp={float(row.filter(pl.col('n_comp')==2)['mean_delta'][0]):+.2f}  "
              f"3-comp={float(row.filter(pl.col('n_comp')==3)['mean_delta'][0]):+.2f}")


if __name__ == "__main__":
    top_n = 250
    if "--top-n" in sys.argv:
        top_n = int(sys.argv[sys.argv.index("--top-n") + 1])
    panels = "both"
    if "--panels" in sys.argv:
        panels = sys.argv[sys.argv.index("--panels") + 1]
        if panels not in ("both", "lines", "bars"):
            sys.exit(f"--panels must be one of both|lines|bars (got {panels!r})")
    stem = "Sensitivity_plots_ROCS" if top_n == 250 else f"Sensitivity_plots_ROCS_top{top_n}"
    pm, da = load(top_n)
    if panels == "both":
        render(pm, da, top_n, stem)
    if panels in ("both", "lines"):
        render_lines(pm, top_n, f"{stem}_lines")
    if panels in ("both", "bars"):
        render_bars(da, top_n, f"{stem}_bars")
    report(da)
