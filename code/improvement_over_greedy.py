"""§3.3 companion figure: recovery improvement over Legacy Greedy (standard TS) vs top-N,
for Legacy RWS / TACTICS TT-TS / TACTICS RWS on a common greedy baseline, 2-component |
3-component panels. Standalone offline port of the "link companion" cell of
manuscript_plots_ROCS.py (so the committed figure is reproducible and uses % labels, not pp).

Improvement = (method − Legacy Greedy) recovery, ×100, averaged over the 109 queries and the
libraries of a component class. Error bars = ±1 SD across the 20 replicates of the
library-averaged per-replicate improvement (run-to-run repeatability). Reads the local
full_benchmark_2pct recovery_summary. Writes figures/rocs_improvement_over_greedy.{pdf,png}.
"""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import polars as pl

REPO = Path(__file__).parent.parent.resolve()
RS = REPO / "outputs" / "full_benchmark_2pct" / "analysis" / "recovery_summary.parquet"
OUT = REPO / "figures"

G = "Legacy Standard-Greedy"; R = "Legacy Enhanced-RWS"
T = "TACTICS Enhanced-TT-TS (GMIC)"; TR = "TACTICS Enhanced-RWS (GMIC)"
C_ZHAO = "#B07AA1"; C_TTTS = "#E45756"; C_TRWS = "#4C78A8"
NCOMP = {
    "rxn101": 2, "rxn102a": 2, "rxn108b": 2, "rxn111b": 2, "rxn114b": 2,
    "rxn203": 2, "rxn205": 2, "rxn206": 2, "rxn207": 2, "rxn208": 2,
    "amide-suzuki": 3, "betti": 3, "dobener": 3, "groebke-blackburn-bienayme": 3,
    "mannich": 3, "niementowski": 3, "orru": 3, "passerini": 3, "petasis": 3, "poparov": 3,
}

d = (pl.read_parquet(RS)
     .filter(pl.col("library_id").is_in(set(NCOMP)) & (pl.col("top_n") <= 250)
             & pl.col("method").is_in([G, R, T, TR])))
per_lib = d.group_by(["library_id", "method", "top_n"]).agg(pl.col("recovery_frac").mean().alias("mf"))
topn = sorted(d["top_n"].unique().to_list())

# error bars: per (lib, top_n, replicate) improvement over Greedy, mean over libs -> per replicate; SD across reps
rep = (d.group_by(["library_id", "method", "top_n", "replicate"])
       .agg(pl.col("recovery_frac").mean().alias("mf"))
       .pivot(values="mf", index=["library_id", "top_n", "replicate"], on="method")
       .with_columns([pl.col("library_id").replace_strict(NCOMP).cast(pl.Int64).alias("nc"),
                      ((pl.col(T) - pl.col(G)) * 100).alias("TT-TS"),
                      ((pl.col(TR) - pl.col(G)) * 100).alias("T-RWS"),
                      ((pl.col(R) - pl.col(G)) * 100).alias("L-RWS")]))
err = {}
for ms in ("TT-TS", "T-RWS", "L-RWS"):
    sd = (rep.group_by(["nc", "top_n", "replicate"]).agg(pl.col(ms).mean().alias("imp"))
          .group_by(["nc", "top_n"]).agg(pl.col("imp").std().alias("sd")))
    for row in sd.iter_rows(named=True):
        err[(int(row["nc"]), ms, int(row["top_n"]))] = float(row["sd"] or 0.0)

fig, axes = plt.subplots(1, 2, figsize=(16, 5), facecolor="white", sharey=True)
for pi, nc in enumerate([2, 3]):
    ax = axes[pi]; ax.set_facecolor("white")
    libs = [l for l, v in NCOMP.items() if v == nc]
    zhao, ttts, trws = [], [], []
    for tn in topn:
        zl, ttl, trl = [], [], []
        for lib in libs:
            bm = {row["method"]: float(row["mf"]) for row in
                  per_lib.filter((pl.col("library_id") == lib) & (pl.col("top_n") == tn)).iter_rows(named=True)}
            if not all(m in bm for m in (G, R, T, TR)):
                continue
            zl.append((bm[R] - bm[G]) * 100); ttl.append((bm[T] - bm[G]) * 100); trl.append((bm[TR] - bm[G]) * 100)
        zhao.append(np.mean(zl) if zl else np.nan)
        ttts.append(np.mean(ttl) if ttl else np.nan)
        trws.append(np.mean(trl) if trl else np.nan)
    xx = np.array(topn)
    ee = lambda ms: np.array([err.get((nc, ms, int(t)), np.nan) for t in topn])
    ax.axhline(0, color="black", linewidth=1.2, zorder=2)
    ax.errorbar(xx, ttts, yerr=ee("TT-TS"), marker="D", color=C_TTTS, linewidth=2.2, markersize=7,
                capsize=3, capthick=1.0, elinewidth=1.2, label="TACTICS TT-TS − greedy", zorder=4)
    ax.errorbar(xx, trws, yerr=ee("T-RWS"), marker="o", color=C_TRWS, linewidth=2.2, markersize=7,
                capsize=3, capthick=1.0, elinewidth=1.2, label="TACTICS RWS − greedy", zorder=3)
    ax.errorbar(xx, zhao, yerr=ee("L-RWS"), marker="^", color=C_ZHAO, linewidth=2.2, markersize=7,
                capsize=3, capthick=1.0, elinewidth=1.2, label="Legacy RWS − greedy", zorder=3)
    ax.set_ylim(-3.0, 7.0); ax.set_xticks(topn)
    ax.set_xticklabels([str(t) for t in topn], fontsize=12, color="black")
    ax.set_xlabel("Top-N Threshold", fontsize=14, color="black")
    ax.set_title(f"{nc}-Component ROCS Libraries", fontsize=15, fontweight="bold", color="black")
    ax.tick_params(colors="black", labelsize=12); ax.grid(axis="y", alpha=0.3, color="grey", zorder=1)
    for sp in ax.spines.values():
        sp.set_color("black")
axes[0].set_ylabel("Recovery improvement over greedy (%)", fontsize=14, color="black")
axes[1].legend(fontsize=12, frameon=True, facecolor="white", edgecolor="black", labelcolor="black", loc="upper left")
fig.suptitle("Recovery Improvement over Greedy vs Top-N (ROCS)", fontsize=14, fontweight="bold", color="black", y=1.0)
fig.tight_layout()
fig.savefig(OUT / "rocs_improvement_over_greedy.pdf", bbox_inches="tight")
fig.savefig(OUT / "rocs_improvement_over_greedy.png", dpi=200, bbox_inches="tight")
print("wrote figures/rocs_improvement_over_greedy.{pdf,png}")
for pi, nc in enumerate([2, 3]):
    pass
