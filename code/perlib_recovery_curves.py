"""Per-library recovery vs top-N line plots for the SI (Figure 5 style).

For each of the 20 ROCS libraries, mean % recovery over the library's 109 queries
× 20 replicates against the top-N threshold, one line per method — so a reviewer
can inspect the individual-library data behind the aggregate curves. Rendered as
two small-multiple grids, one per library type.

Reads recovery_summary.parquet (per library × query × method × replicate × top_n).
Outputs:
  figures/perlib_recovery_2comp.{png,pdf}
  figures/perlib_recovery_3comp.{png,pdf}
Usage: python code/perlib_recovery_curves.py
"""
from __future__ import annotations
from pathlib import Path

import numpy as np
import polars as pl
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

REPO = Path(__file__).resolve().parent.parent
REC = REPO / "outputs" / "full_benchmark_2pct" / "analysis" / "recovery_summary.parquet"

TWO = ["rxn101", "rxn102a", "rxn108b", "rxn111b", "rxn114b", "rxn203", "rxn205", "rxn206", "rxn207", "rxn208"]
THREE = ["amide-suzuki", "betti", "dobener", "groebke-blackburn-bienayme", "mannich",
         "niementowski", "orru", "passerini", "petasis", "poparov"]
DISPLAY = {**{l: l for l in TWO},
           "amide-suzuki": "Amide–Suzuki", "betti": "Betti", "dobener": "Doebner",
           "groebke-blackburn-bienayme": "Groebke–Bl.–Bienaymé", "mannich": "Mannich",
           "niementowski": "Niementowski", "orru": "Orru", "passerini": "Passerini",
           "petasis": "Petasis", "poparov": "Povarov"}

MCOLOR = {"TACTICS Enhanced-TT-TS (GMIC)": "#E45756", "TACTICS Enhanced-RWS (GMIC)": "#4C78A8",
          "Legacy Standard-Greedy": "#76B7B2", "Legacy Enhanced-RWS": "#B07AA1"}
MMARK = {"TACTICS Enhanced-TT-TS (GMIC)": "D", "TACTICS Enhanced-RWS (GMIC)": "o",
         "Legacy Standard-Greedy": "s", "Legacy Enhanced-RWS": "^"}
MORDER = ["TACTICS Enhanced-TT-TS (GMIC)", "TACTICS Enhanced-RWS (GMIC)",
          "Legacy Standard-Greedy", "Legacy Enhanced-RWS"]
MLABEL = {"TACTICS Enhanced-TT-TS (GMIC)": "TACTICS TT-TS", "TACTICS Enhanced-RWS (GMIC)": "TACTICS RWS",
          "Legacy Standard-Greedy": "Legacy Greedy", "Legacy Enhanced-RWS": "Legacy RWS"}
XTICKS = [25, 100, 175, 250]

df = pl.read_parquet(REC).filter(
    pl.col("library_id").is_in(TWO + THREE) & (pl.col("top_n") <= 250)
    & pl.col("method").is_in(set(MORDER)))
agg = (df.group_by(["library_id", "method", "top_n"])
       .agg(pl.col("recovery_frac").mean().alias("m"))
       .sort(["library_id", "method", "top_n"]))
ymin = float(agg["m"].min()) * 100


def make_grid(libs, outname, suptitle):
    nrow, ncol = 5, 2
    fig, axes = plt.subplots(nrow, ncol, figsize=(9.5, 13), sharex=True, sharey=True, facecolor="white")
    axes = axes.flatten()
    for k, lib in enumerate(libs):
        ax = axes[k]
        for meth in MORDER:
            d = agg.filter((pl.col("library_id") == lib) & (pl.col("method") == meth))
            if len(d) == 0:
                continue
            ax.plot(d["top_n"].to_numpy(), d["m"].to_numpy() * 100, marker=MMARK[meth],
                    color=MCOLOR[meth], lw=2, ms=5, label=MLABEL[meth], zorder=3)
        ax.set_title(DISPLAY[lib], fontsize=12.5, fontweight="bold")
        ax.set_xticks(XTICKS); ax.tick_params(labelsize=11.5)
        ax.grid(alpha=0.3, zorder=1)
        for sp in ("top", "right"):
            ax.spines[sp].set_visible(False)
    for k in range(len(libs), len(axes)):
        axes[k].set_visible(False)
    for ax in axes:
        ax.set_ylim(max(0, ymin - 5), 100)
    for r in range(nrow):
        axes[r * ncol].set_ylabel("% Recovery", fontsize=12.5)
    for c in range(ncol):
        axes[(nrow - 1) * ncol + c].set_xlabel("Top-N threshold", fontsize=12.5)
    h, l = axes[0].get_legend_handles_labels()
    fig.legend(h, l, loc="lower center", ncol=4, fontsize=12.5, frameon=True,
               edgecolor="black", bbox_to_anchor=(0.5, 0.005))
    fig.suptitle(suptitle, fontsize=15.5, fontweight="bold")
    fig.tight_layout(rect=(0, 0.035, 1, 0.98))
    out = REPO / "figures" / outname
    fig.savefig(out, dpi=200, bbox_inches="tight")
    fig.savefig(out.with_suffix(".pdf"), bbox_inches="tight")
    print(f"[FIG] -> {out.relative_to(REPO)}")


make_grid(TWO, "perlib_recovery_2comp.png", "Per-library recovery vs top-N — two-component libraries")
make_grid(THREE, "perlib_recovery_3comp.png", "Per-library recovery vs top-N — three-component libraries")

# validation vs SI Table S1 (top-250 recovery %)
print("validation (top-250 % recovery):")
for lib in ("rxn108b", "mannich"):
    row = {MLABEL[m]: round(float(agg.filter((pl.col("library_id") == lib) & (pl.col("method") == m) & (pl.col("top_n") == 250))["m"][0]) * 100, 1) for m in MORDER}
    print(f"  {lib}: {row}")
