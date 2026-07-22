"""Figure S1 (vertical): aggregate Δ recovery of TACTICS TT-TS over each legacy
method versus the top-N threshold, two-component (a) above three-component (b) so
the top-N axis aligns across the two library types. Bars are the mean over the
arity's ten libraries of the per-library Δ (TT-TS − legacy) × 100; error bars are
± SE across libraries; stars mark a one-sample t-test that the per-library Δ
differs from zero (*** p<0.001, ** p<0.01, * p<0.05).

Reproduces the marimo-notebook figure (manuscript_plots_ROCS.py) from
recovery_summary.parquet in a stacked layout with enlarged fonts.

Outputs: figures/rocs_barplots_stats_recovery.{png,pdf}
Usage:   python code/barplot_delta_2panel.py
"""
from __future__ import annotations
from pathlib import Path

import numpy as np
import polars as pl
from scipy import stats
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

REPO = Path(__file__).resolve().parent.parent
REC = REPO / "outputs" / "full_benchmark_2pct" / "analysis" / "recovery_summary.parquet"

NCOMP = {
    "rxn101": 2, "rxn102a": 2, "rxn108b": 2, "rxn111b": 2, "rxn114b": 2,
    "rxn203": 2, "rxn205": 2, "rxn206": 2, "rxn207": 2, "rxn208": 2,
    "amide-suzuki": 3, "betti": 3, "dobener": 3, "groebke-blackburn-bienayme": 3,
    "mannich": 3, "niementowski": 3, "orru": 3, "passerini": 3, "petasis": 3, "poparov": 3,
}
TACTICS = "TACTICS Enhanced-TT-TS (GMIC)"
LEGACIES = [("Legacy Standard-Greedy", "Legacy Greedy", "#F28E2B"),
            ("Legacy Enhanced-RWS", "Legacy RWS", "#4C78A8")]
LIBS = set(NCOMP)
# enlarged fonts (per review)
FS_SUP, FS_TITLE, FS_AXIS, FS_TICK, FS_LEG, FS_STAR = 16, 15, 15, 13.5, 13.5, 12


def stars(p):
    return "***" if p < 0.001 else "**" if p < 0.01 else "*" if p < 0.05 else ""


df = pl.read_parquet(REC).filter(
    pl.col("library_id").is_in(LIBS) & (pl.col("top_n") <= 250)
    & pl.col("method").is_in({TACTICS} | {m for m, _, _ in LEGACIES}))
per_lib = (df.group_by(["library_id", "method", "top_n"])
           .agg(pl.col("recovery_frac").mean().alias("mean_frac")))
topns = sorted(per_lib["top_n"].unique().to_list())
x = np.arange(len(topns)); bw = 0.35

fig, axes = plt.subplots(2, 1, figsize=(9, 10.5), sharex=True, sharey=True, facecolor="white")
ext = []
for pi, nc in enumerate([2, 3]):
    ax = axes[pi]
    libs_nc = sorted(l for l, v in NCOMP.items() if v == nc)
    for gi, (meth, lbl, color) in enumerate(LEGACIES):
        means, ses, sig = [], [], []
        for tn in topns:
            deltas = []
            for lib in libs_nc:
                tt = per_lib.filter((pl.col("library_id") == lib) & (pl.col("method") == TACTICS) & (pl.col("top_n") == tn))["mean_frac"]
                lg = per_lib.filter((pl.col("library_id") == lib) & (pl.col("method") == meth) & (pl.col("top_n") == tn))["mean_frac"]
                if len(tt) and len(lg):
                    deltas.append((float(tt[0]) - float(lg[0])) * 100.0)
            deltas = np.array(deltas); n = len(deltas)
            means.append(float(deltas.mean()))
            ses.append(float(deltas.std(ddof=1) / np.sqrt(n)) if n > 1 else 0.0)
            sig.append(stars(stats.ttest_1samp(deltas, 0.0).pvalue) if n >= 2 and deltas.std(ddof=1) > 0 else "")
        means, ses = np.array(means), np.array(ses)
        off = (gi - 0.5) * bw
        ax.bar(x + off, means, bw, yerr=ses, color=color, edgecolor="black", linewidth=0.5,
               error_kw={"ecolor": "black", "capsize": 3, "elinewidth": 1}, zorder=3, label=f"vs {lbl}")
        pad = max(abs(means).max(), 1e-6) * 0.05
        for i, (d, se, s) in enumerate(zip(means, ses, sig)):
            if s:
                yp = d + se + pad if d >= 0 else d - se - pad
                ax.text(x[i] + off, yp, s, ha="center", va="bottom" if d >= 0 else "top",
                        fontsize=FS_STAR, fontweight="bold")
        ext.extend(list(means + ses) + list(means - ses))
    ax.axhline(0, color="black", linewidth=0.8, zorder=2)
    ax.set_xticks(x)
    ax.set_ylabel("Δ % Recovery\n(TACTICS TT-TS − Legacy)", fontsize=FS_AXIS)
    ax.set_title(f"{'a' if nc == 2 else 'b'}  {nc}-component libraries", fontsize=FS_TITLE, fontweight="bold", loc="left")
    ax.tick_params(labelsize=FS_TICK)
    ax.grid(axis="y", alpha=0.3, zorder=1)
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)

axes[0].tick_params(labelbottom=False)
axes[1].set_xticklabels([str(t) for t in topns], fontsize=FS_TICK)
axes[1].set_xlabel("Top-N threshold", fontsize=FS_AXIS)
allv = np.array(ext, dtype=float)
pad = max(abs(allv.max() - allv.min()) * 0.18, 1.0)
for ax in axes:
    ax.set_ylim(allv.min() - pad, allv.max() + pad)
axes[0].legend(loc="upper left", ncol=2, fontsize=FS_LEG, frameon=True, edgecolor="black")
fig.suptitle("Δ recovery — TACTICS TT-TS versus the legacy methods", fontsize=FS_SUP, fontweight="bold")
fig.tight_layout(rect=(0, 0, 1, 0.98))
out = REPO / "figures" / "rocs_barplots_stats_recovery.png"
fig.savefig(out, dpi=200, bbox_inches="tight")
fig.savefig(out.with_suffix(".pdf"), bbox_inches="tight")
print(f"[FIG] -> {out.relative_to(REPO)}")

# validation against the prior figure
for nc in (2, 3):
    libs_nc = [l for l, v in NCOMP.items() if v == nc]
    for meth, lbl, _ in LEGACIES:
        row = {}
        for tn in (25, 250):
            ds = []
            for lib in libs_nc:
                tt = per_lib.filter((pl.col("library_id") == lib) & (pl.col("method") == TACTICS) & (pl.col("top_n") == tn))["mean_frac"]
                lg = per_lib.filter((pl.col("library_id") == lib) & (pl.col("method") == meth) & (pl.col("top_n") == tn))["mean_frac"]
                ds.append((float(tt[0]) - float(lg[0])) * 100)
            row[tn] = round(float(np.mean(ds)), 2)
        print(f"  {nc}c  vs {lbl:13s}: top25={row[25]:+.2f}%  top250={row[250]:+.2f}%")
