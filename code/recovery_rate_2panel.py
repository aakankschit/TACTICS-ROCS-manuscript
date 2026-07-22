"""Combined SI figure: per-product recovery rate by reagent-enrichment tier for all
four methods, two-component (a) beside three-component (b) on a shared y-axis for
direct comparison.

Reads the cached per-tier rate mean/SD written by recovery_decomposition.py
(SI_recovery_decomposition_{2comp,3comp}.csv) — no search-log access needed.

Outputs: figures/mechanism/recovery_decomposition_rate_2panel.{png,pdf}
Usage:   python code/recovery_rate_2panel.py
"""
from __future__ import annotations
from pathlib import Path

import numpy as np
import polars as pl
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

REPO = Path(__file__).resolve().parent.parent
ANALYSIS = REPO / "outputs" / "full_benchmark_2pct" / "analysis"
# palette + order match recovery_decomposition.py
ORDER = ["Legacy Greedy", "Legacy RWS", "TACTICS TT-TS", "TACTICS RWS"]
COLORS = {"Legacy Greedy": "#76B7B2", "Legacy RWS": "#B07AA1",
          "TACTICS TT-TS": "#E45756", "TACTICS RWS": "#4C78A8"}
BIN_LABELS = ["1", "2-3", "4-7", "8-15", "16+"]


def load(suf):
    df = pl.read_csv(ANALYSIS / f"SI_recovery_decomposition_{suf}.csv")
    by = {r["enrichment"]: r for r in df.iter_rows(named=True)}
    return [by[b] for b in BIN_LABELS]


def panel(ax, rows, title, bottom=True):
    x = np.arange(len(BIN_LABELS)); nM = len(ORDER); w = 0.2
    ek = dict(capsize=2.5, capthick=0.9, elinewidth=0.9, ecolor="black")
    for i, m in enumerate(ORDER):
        off = (i - (nM - 1) / 2) * w
        ax.bar(x + off, [r[f"{m}_rate_mean"] for r in rows], w,
               yerr=[r[f"{m}_rate_sd"] for r in rows],
               label=m, color=COLORS[m], edgecolor="black", linewidth=0.4, error_kw=ek)
    ax.set_xticks(x)
    ax.tick_params(labelsize=12.5)
    if bottom:  # shared x-axis: tick labels + x-label under the bottom panel only
        ax.set_xticklabels(BIN_LABELS, fontsize=12.5)
        ax.set_xlabel("Reagent enrichment (number of top-250 products,\nacross all queries and libraries)", fontsize=13)
    else:
        ax.tick_params(labelbottom=False)
    ax.set_ylabel("Recovery rate (% of the tier's\ntop products recovered)", fontsize=13)
    ax.grid(axis="y", alpha=0.3)
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)
    ax.set_title(title, fontsize=14, fontweight="bold", loc="left")


d2, d3 = load("2comp"), load("3comp")
fig, (a, b) = plt.subplots(2, 1, figsize=(8.5, 9.4), sharex=True, sharey=True, facecolor="white")
panel(a, d2, "a  Two-component libraries", bottom=False)
panel(b, d3, "b  Three-component libraries", bottom=True)
a.legend(fontsize=12.5, frameon=False, ncol=2, loc="upper left")
fig.suptitle("Per-product recovery rate by enrichment tier, all four methods",
             fontsize=15.5, fontweight="bold")
fig.tight_layout(rect=(0, 0, 1, 0.97))
out = REPO / "figures" / "mechanism" / "recovery_decomposition_rate_2panel.png"
out.parent.mkdir(parents=True, exist_ok=True)
fig.savefig(out, dpi=200, bbox_inches="tight")
fig.savefig(out.with_suffix(".pdf"), bbox_inches="tight")
print(f"[FIG] -> {out.relative_to(REPO)}")
