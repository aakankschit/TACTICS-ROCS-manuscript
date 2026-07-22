"""Joint pairing-budget matrix — the Fig 10 -> Fig 11 bridge (two-component libraries).

Fig 10 shows TACTICS TT-TS and Legacy Greedy spend *matched* budget per reagent-
enrichment tier on two-component libraries (a marginal, per-reagent view). Fig 11
shows TACTICS nonetheless recovers the asymmetric high-mean x low-mean top-250 pairs
Greedy misses. This figure shows WHY, quantitatively: the JOINT distribution of
evaluation budget over reagent-pair (mean-percentile) cells.

For each two-component library, per query, each reagent gets its within-component
marginal-mean-score percentile (identical convention to pairing_test.py). Every
evaluated compound (phase == "search") is binned by (component-1 pct, component-2 pct)
into a 4x4 grid; a cell's value is that method's share of the evaluation budget. We
plot TACTICS TT-TS minus Legacy Greedy per cell (diverging): Greedy piles onto the
high x high diagonal corner, TACTICS spreads onto the asymmetric off-diagonal cells,
while the row and column sums (printed in the margins) stay ~0 — matched marginal
budget, redistributed interior.

Streams the hpc3 search logs; reads local data/scores for the reagent percentiles.
Usage: python code/pairing_matrix.py [--libs rxn108b,rxn206 | all]
"""
import os
import sys
os.environ.setdefault("POLARS_MAX_THREADS", "6")  # gentle on the flaky hpc3 mount
from pathlib import Path

import numpy as np
import polars as pl
from scipy import stats
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

REPO = Path(__file__).parent.parent.resolve()
HP = Path(os.path.expanduser("~/hpc3/TACTICS/outputs/full_benchmark_ema_cats"))
OUT = REPO / "figures" / "mechanism"
OUT.mkdir(parents=True, exist_ok=True)
ANALYSIS = REPO / "outputs" / "full_benchmark_2pct" / "analysis"
CACHE = ANALYSIS / "pairing_matrix_cell_share_2comp.csv"  # per (library, method, i, j) budget share %

G = "Legacy Standard-Greedy"; R = "Legacy Enhanced-RWS"; T = "TACTICS Enhanced-TT-TS (GMIC)"
SHORT = {G: "Greedy", R: "RWS", T: "TACTICS"}
BREAKS = [50.0, 75.0, 90.0]; BL = ["<50", "50-75", "75-90", "90-100"]; NB = 4
TWO_COMP = ["rxn101", "rxn102a", "rxn108b", "rxn111b", "rxn114b",
            "rxn203", "rxn205", "rxn206", "rxn207", "rxn208"]


def pct_tables(lib):
    """Per query, per component: percentile lookup (qn, r_id -> pct), raw reagent ids.
    Percentile = within-component rank of the reagent's marginal mean score (== pairing_test)."""
    sc = pl.read_parquet(REPO / f"data/scores/{lib}.parquet")
    names = sc["Name"].to_list()
    splits = np.array([nm.split("_") for nm in names]).astype(np.int64)
    assert splits.shape[1] == 2, f"{lib} is not two-component"
    qcols = sorted(c for c in sc.columns if c.startswith("query_"))
    uids, invs = [], []
    for c in range(2):
        u, inv = np.unique(splits[:, c], return_inverse=True); uids.append(u); invs.append(inv)
    recs = [[], []]
    for q in qcols:
        qn = int(q.split("_")[1]); v = sc[q].to_numpy().astype(float)
        for c in range(2):
            inv = invs[c]; Rc = len(uids[c])
            cnt = np.bincount(inv, minlength=Rc).astype(float)
            mean_sc = np.where(cnt > 0, np.bincount(inv, weights=v, minlength=Rc) / np.maximum(cnt, 1), np.nan)
            ok = ~np.isnan(mean_sc); p = np.full(Rc, np.nan); p[ok] = stats.rankdata(mean_sc[ok]) / ok.sum() * 100
            recs[c].append(pl.DataFrame({"qn": qn, "r": uids[c].astype(np.int64), "pct": p}))
    return pl.concat(recs[0]), pl.concat(recs[1])


def joint_share(lib):
    """4x4 matrix of budget share (%) per method: rows = comp-1 pct bin, cols = comp-2 pct bin."""
    P0, P1 = pct_tables(lib)
    lf = (pl.scan_parquet(str(HP / "search" / lib / f"{lib}.parquet"))
          .filter((pl.col("phase") == "search") & pl.col("method").is_in([G, R, T]))
          .with_columns([
              pl.col("query_id").str.extract(r"(\d+)").cast(pl.Int64).alias("qn"),
              pl.col("Name").str.split("_").list.get(0).cast(pl.Int64).alias("r0"),
              pl.col("Name").str.split("_").list.get(1).cast(pl.Int64).alias("r1"),
          ])
          .join(P0.lazy().rename({"r": "r0", "pct": "p0"}), on=["qn", "r0"], how="inner")
          .join(P1.lazy().rename({"r": "r1", "pct": "p1"}), on=["qn", "r1"], how="inner")
          .with_columns([
              pl.col("p0").cut(BREAKS, labels=BL).alias("b0"),
              pl.col("p1").cut(BREAKS, labels=BL).alias("b1"),
          ])
          .group_by(["method", "b0", "b1"]).len())
    df = lf.collect(engine="streaming")
    mats = {}
    for m in (G, R, T):
        M = np.zeros((NB, NB))
        sub = df.filter(pl.col("method") == m)
        for row in sub.iter_rows(named=True):
            i = BL.index(row["b0"]); j = BL.index(row["b1"]); M[i, j] = row["len"]
        mats[SHORT[m]] = M / M.sum() * 100.0  # % of this method's evaluation budget
    print(f"  {lib}: matrices built", flush=True)
    return mats


def render(mats, lib, stem):
    D = mats["TACTICS"] - mats["Greedy"]
    lim = np.nanmax(np.abs(D))
    fig, ax = plt.subplots(figsize=(7.6, 6.6), facecolor="white")
    im = ax.imshow(D, origin="lower", cmap="RdBu_r", vmin=-lim, vmax=lim, aspect="auto")
    for i in range(NB):
        for j in range(NB):
            ax.text(j, i, f"{D[i, j]:+.1f}", ha="center", va="center", fontsize=11,
                    color="black", fontweight="bold")
    rs = D.sum(axis=1); cs = D.sum(axis=0)
    ax.set_xticks(range(NB)); ax.set_xticklabels(BL)
    ax.set_yticks(range(NB)); ax.set_yticklabels(BL)
    ax.set_xlabel("Component-2 reagent mean-score percentile", fontsize=12)
    ax.set_ylabel("Component-1 reagent mean-score percentile", fontsize=12)
    ax.set_title(f"Joint evaluation-budget share: TACTICS TT-TS − Legacy Greedy (%) — {lib}\n"
                 f"Greedy concentrates on high×high pairs (blue); TACTICS shifts to asymmetric pairs (red)",
                 fontsize=11)
    cb = fig.colorbar(im, ax=ax, fraction=0.046, pad=0.13)
    cb.set_label("TACTICS − Greedy budget share (%)", fontsize=11)
    fig.tight_layout()
    fig.savefig(OUT / f"{stem}.pdf", bbox_inches="tight")
    fig.savefig(OUT / f"{stem}.png", dpi=200, bbox_inches="tight")
    plt.close(fig)
    print(f"  wrote {stem}.{{pdf,png}}", flush=True)
    # console summary: diagonal (symmetric) vs off-diagonal (asymmetric) net shift
    diag = np.trace(D); offdiag = D.sum() - diag
    print(f"  {lib}: TACTICS−Greedy on diagonal (symmetric) = {diag:+.2f} pp; "
          f"off-diagonal (asymmetric) = {offdiag:+.2f} pp; "
          f"|row-sum| max = {np.abs(rs).max():.2f}, |col-sum| max = {np.abs(cs).max():.2f}", flush=True)


def build_all_and_cache(libs):
    """Stream every library once, write the per-(library, method, cell) budget-share cache."""
    rows = []
    for lib in libs:
        mats = joint_share(lib)
        for short, M in mats.items():
            for i in range(NB):
                for j in range(NB):
                    rows.append({"library": lib, "method": short, "i": i, "j": j,
                                 "share_pct": float(M[i, j])})
    ANALYSIS.mkdir(parents=True, exist_ok=True)
    pl.DataFrame(rows).write_csv(CACHE)
    print(f"[FIG-DATA] {CACHE}  ({len(libs)} libraries)", flush=True)


def aggregate_from_cache():
    """Return (mean_D, sd_D, n_libs): TACTICS-minus-Greedy cell difference, averaged over libraries."""
    df = pl.read_csv(CACHE)
    libs = sorted(df["library"].unique().to_list())
    diffs = []
    for lib in libs:
        sub = df.filter(pl.col("library") == lib)
        def mat(m):
            M = np.zeros((NB, NB))
            for r in sub.filter(pl.col("method") == m).iter_rows(named=True):
                M[r["i"], r["j"]] = r["share_pct"]
            return M
        diffs.append(mat("TACTICS") - mat("Greedy"))
    stack = np.stack(diffs, axis=0)
    return stack.mean(axis=0), stack.std(axis=0), len(libs)


def render_aggregate(mean_D, sd_D, n, stem="pairing_matrix_2comp_aggregate"):
    lim = np.nanmax(np.abs(mean_D))
    fig, ax = plt.subplots(figsize=(7.8, 6.8), facecolor="white")
    im = ax.imshow(mean_D, origin="lower", cmap="RdBu_r", vmin=-lim, vmax=lim, aspect="auto")
    for i in range(NB):
        for j in range(NB):
            ax.text(j, i + 0.10, f"{mean_D[i, j]:+.1f}", ha="center", va="center",
                    fontsize=12, color="black", fontweight="bold")
            ax.text(j, i - 0.22, f"±{sd_D[i, j]:.1f}", ha="center", va="center",
                    fontsize=8.5, color="#444444")
    ax.set_xticks(range(NB)); ax.set_xticklabels(BL)
    ax.set_yticks(range(NB)); ax.set_yticklabels(BL)
    ax.set_xlabel("Component-2 reagent mean-score percentile", fontsize=12)
    ax.set_ylabel("Component-1 reagent mean-score percentile", fontsize=12)
    ax.set_title(f"Joint evaluation-budget share: TACTICS TT-TS − Legacy Greedy (%)\n"
                 f"mean ± SD across {n} two-component libraries — Greedy piles on high×high (blue),\n"
                 f"TACTICS shifts to asymmetric high×low pairs (red)", fontsize=11)
    cb = fig.colorbar(im, ax=ax, fraction=0.046, pad=0.02)
    cb.set_label("TACTICS − Greedy budget share (%)", fontsize=11)
    fig.tight_layout()
    fig.savefig(OUT / f"{stem}.pdf", bbox_inches="tight")
    fig.savefig(OUT / f"{stem}.png", dpi=200, bbox_inches="tight")
    plt.close(fig)
    diag = np.trace(mean_D); off = mean_D.sum() - diag
    print(f"  aggregate ({n} libs): diagonal (symmetric) = {diag:+.2f} pp, "
          f"off-diagonal (asymmetric) = {off:+.2f} pp -> wrote {stem}.{{pdf,png}}", flush=True)


if __name__ == "__main__":
    if "--figure-only" in sys.argv:               # re-render aggregate from the cache (no hpc3)
        mean_D, sd_D, n = aggregate_from_cache()
        render_aggregate(mean_D, sd_D, n)
    elif "--libs" in sys.argv:                     # single/named libraries -> per-library figures
        libs = sys.argv[sys.argv.index("--libs") + 1].split(",")
        for lib in libs:
            render(joint_share(lib), lib, f"pairing_matrix_{lib}")
    else:                                          # default: all 10 two-comp -> cache + aggregate figure
        build_all_and_cache(TWO_COMP)
        mean_D, sd_D, n = aggregate_from_cache()
        render_aggregate(mean_D, sd_D, n)
