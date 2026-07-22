"""Recovery decomposition by reagent enrichment — the consequence of the budget
allocation shown in budget_vs_enrichment.py.

Compound recovery at top-250 = fraction of the query's true top-250 products that a
method recovers. Because a true-top-250 product, if a method *evaluates* it, necessarily
ranks within that method's own top-250 (only truly-higher-scoring products could outrank
it, and there are <250 of them), recovery of a gt product == the method evaluated it.
So per-product recovery probability = (replicates that evaluated it) / nrep, computed
from the search logs.

Each gt product is attributed to the enrichment tier of its reagent in the more-enriched
component (same tiers/axis as budget_vs_enrichment.py). The per-tier recovery
contribution sums over tiers to the compound recovery, so this is an exact decomposition
of the recovery (and of the TACTICS-over-legacy gain).

Library = unit of replication: per-library tier contribution, then mean +/- SD across
the 10 two-component libraries. Cross-checks the total against recovery_summary.

Outputs:
  outputs/full_benchmark_2pct/analysis/SI_recovery_decomposition_2comp.csv
  outputs/full_benchmark_2pct/analysis/recovery_decomposition_pool.parquet  (offline cache)
  figures/mechanism/recovery_decomposition.png  (+ .pdf)

Usage:
  python code/recovery_decomposition.py --benchmark ~/hpc3/TACTICS/outputs/full_benchmark_ema_cats --refresh
  python code/recovery_decomposition.py --libs rxn108b --benchmark ... --refresh   # quick test
  python code/recovery_decomposition.py            # re-render offline from cache
"""
from __future__ import annotations
import argparse
from pathlib import Path

import numpy as np
import polars as pl

REPO = Path(__file__).resolve().parent.parent
TWO_COMP = ['rxn101', 'rxn102a', 'rxn108b', 'rxn111b', 'rxn114b',
            'rxn203', 'rxn205', 'rxn206', 'rxn207', 'rxn208']
THREE_COMP = ['amide-suzuki', 'betti', 'dobener', 'groebke-blackburn-bienayme', 'mannich',
              'niementowski', 'orru', 'passerini', 'petasis', 'poparov']
G = "Legacy Standard-Greedy"; R = "Legacy Enhanced-RWS"
T = "TACTICS Enhanced-TT-TS (GMIC)"; TR = "TACTICS Enhanced-RWS (GMIC)"
ORDER = [G, R, T, TR]
COLORS = {G: "#76B7B2", R: "#B07AA1", T: "#E45756", TR: "#4C78A8"}
LABELS_M = {G: "Legacy Greedy", R: "Legacy RWS", T: "TACTICS TT-TS", TR: "TACTICS RWS"}
TAG = {G: "rG", R: "rR", T: "rT", TR: "rTR"}
TOP = 250
BINS = [(1, 1), (2, 3), (4, 7), (8, 15), (16, 10_000)]
BIN_LABELS = ["1", "2-3", "4-7", "8-15", "16+"]


def _bin(e):
    for (lo, hi), lbl in zip(BINS, BIN_LABELS):
        if lo <= e <= hi:
            return lbl
    return None


def pooled_recovery(benchmark: Path, libs):
    pool = []  # (library, qn, enrichment, rG, rR, rT, rTR)  -- per gt product, recovery prob per method
    for lib in libs:
        sc = pl.read_parquet(REPO / "data" / "scores" / f"{lib}.parquet")
        names = sc["Name"].to_list()
        splits = np.array([nm.split("_") for nm in names]).astype(np.int64)
        qcols = sorted(c for c in sc.columns if c.startswith("query_"))
        gt_rows = []          # (qn, Name) for gt[250] members
        prod_e = {}           # (qn, Name) -> enrichment of its enriched-component reagent
        for q in qcols:
            qn = int(q.split("_")[1]); v = sc[q].to_numpy()
            idx = np.argpartition(-np.where(np.isnan(v), -np.inf, v), TOP)[:TOP]
            _ncomp = splits.shape[1]
            cnt = [None] * _ncomp
            for c in range(_ncomp):
                u, k = np.unique(splits[idx, c], return_counts=True)
                cnt[c] = dict(zip(u.tolist(), k.tolist()))
            ec = int(np.argmax([max(cnt[c].values()) for c in range(_ncomp)]))
            for i in idx:
                nm = names[i]
                gt_rows.append((qn, nm))
                prod_e[(qn, nm)] = cnt[ec][int(splits[i, ec])]
        gt_df = pl.DataFrame(gt_rows, orient="row", schema=["qn", "Name"]).unique()
        log = benchmark / "search" / lib / f"{lib}.parquet"
        lf = (pl.scan_parquet(str(log))
              .filter((pl.col("phase") == "search") & pl.col("method").is_in(ORDER))
              .with_columns(pl.col("query_id").str.extract(r"(\d+)").cast(pl.Int64).alias("qn"))
              .select(["qn", "method", "replicate", "Name"]))
        nrep = lf.select(pl.col("replicate").n_unique()).collect(engine="streaming").item()
        res = (lf.join(gt_df.lazy(), on=["qn", "Name"], how="inner")
               .group_by(["qn", "method", "Name"]).agg(pl.len().alias("cnt"))
               .collect(engine="streaming"))
        rec = {}   # (qn, Name) -> {method: recprob}
        for row in res.iter_rows(named=True):
            rec.setdefault((row["qn"], row["Name"]), {})[row["method"]] = row["cnt"] / nrep
        for (qn, nm), e in prod_e.items():
            d = rec.get((qn, nm), {})
            pool.append((lib, qn, e, d.get(G, 0.0), d.get(R, 0.0), d.get(T, 0.0), d.get(TR, 0.0)))
        print(f"  {lib} done (nrep={nrep}, {len(prod_e)} gt products)", flush=True)
    return pool


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--benchmark", type=Path, default=None)
    ap.add_argument("--libs", nargs="+", default=None)
    ap.add_argument("--cache", type=Path,
                    default=REPO / "outputs" / "full_benchmark_2pct" / "analysis" / "recovery_decomposition_pool.parquet")
    ap.add_argument("--refresh", action="store_true")
    ap.add_argument("--arity", type=int, default=2, choices=(2, 3))
    args = ap.parse_args()
    LIBSET = TWO_COMP if args.arity == 2 else THREE_COMP
    SUF = "2comp" if args.arity == 2 else "3comp"      # CSV suffix
    FSUF = "" if args.arity == 2 else "_three"          # figure-name suffix
    ALAB = "2-component" if args.arity == 2 else "3-component"
    BASE = G if args.arity == 2 else R          # gain baseline = the stronger legacy per arity
    BLAB = "Greedy" if args.arity == 2 else "RWS"
    libs = [l for l in (args.libs or LIBSET) if l in LIBSET] or LIBSET
    if args.arity == 3 and args.cache.name == "recovery_decomposition_pool.parquet":
        args.cache = args.cache.parent / "recovery_decomposition_pool_three.parquet"

    schema = ["library", "qn", "e", "rG", "rR", "rT", "rTR"]
    if args.cache.exists() and not args.refresh:
        pool = list(pl.read_parquet(args.cache).iter_rows())
        print(f"loaded cached pool: {len(pool)} gt-product rows", flush=True)
    elif args.benchmark:
        pool = pooled_recovery(args.benchmark, libs)
        args.cache.parent.mkdir(parents=True, exist_ok=True)
        pl.DataFrame(pool, orient="row", schema=schema).write_parquet(args.cache)
        print(f"cached pool -> {args.cache.relative_to(REPO)}", flush=True)
    else:
        raise SystemExit("No cache and no --benchmark. Pass --benchmark <dir> --refresh.")

    libs_seen = sorted(set(p[0] for p in pool))
    # per (lib): n_queries; per (lib, bin): summed recprob + product count
    nq = {lib: len({p[1] for p in pool if p[0] == lib}) for lib in libs_seen}
    idx_of = {"rG": 3, "rR": 4, "rT": 5, "rTR": 6}
    summ, nprod = {}, {}
    for row in pool:
        lib, _qn, e = row[0], row[1], row[2]
        k = (lib, _bin(e))
        a = summ.setdefault(k, {tg: 0.0 for tg in TAG.values()})
        nprod[k] = nprod.get(k, 0) + 1
        for tg, i in idx_of.items():
            a[tg] += row[i]
    # contribution (pp, sums to compound recovery) and per-product recovery RATE (%)
    libval = {k: {tg: d[tg] / (TOP * nq[k[0]]) * 100 for tg in d} for k, d in summ.items()}
    librate = {k: {tg: d[tg] / nprod[k] * 100 for tg in d} for k, d in summ.items()}

    # cross-check: total compound recovery per method (mean across libs)
    print("\ncross-check compound recovery (sum over tiers, mean across libs):", flush=True)
    for m in ORDER:
        tg = TAG[m]
        tot = [sum(libval[(lib, b)][tg] for b in BIN_LABELS if (lib, b) in libval) for lib in libs_seen]
        print(f"  {LABELS_M[m]:14s}: {np.mean(tot):5.1f}%", flush=True)

    rows = []
    for lbl in BIN_LABELS:
        keys = [(lib, lbl) for lib in libs_seen if (lib, lbl) in librate]
        if not keys:
            continue
        rec = {"enrichment": lbl, "n_libraries": len(keys)}
        for m in ORDER:
            tg = TAG[m]
            rv = [librate[k][tg] for k in keys]; cv = [libval[k][tg] for k in keys]
            rec[f"{LABELS_M[m]}_rate_mean"] = round(float(np.mean(rv)), 2)
            rec[f"{LABELS_M[m]}_rate_sd"] = round(float(np.std(rv, ddof=1)) if len(rv) > 1 else 0.0, 2)
            rec[f"{LABELS_M[m]}_contrib_mean"] = round(float(np.mean(cv)), 2)  # sums to compound recovery
        # per-product recovery-RATE gain of each TACTICS method over the stronger legacy (BASE)
        for tac, nm in [(T, "TTTS"), (TR, "TRWS")]:
            g = [librate[k][TAG[tac]] - librate[k][TAG[BASE]] for k in keys]
            rec[f"{nm}_minus_{BLAB}_rate_mean"] = round(float(np.mean(g)), 2)
            rec[f"{nm}_minus_{BLAB}_rate_sd"] = round(float(np.std(g, ddof=1)) if len(g) > 1 else 0.0, 2)
            c = [libval[k][TAG[tac]] - libval[k][TAG[BASE]] for k in keys]  # value-weighted contribution (sums to compound gain)
            rec[f"{nm}_minus_{BLAB}_contrib_mean"] = round(float(np.mean(c)), 3)
            rec[f"{nm}_minus_{BLAB}_contrib_sd"] = round(float(np.std(c, ddof=1)) if len(c) > 1 else 0.0, 3)
        rows.append(rec)
    out_csv = REPO / "outputs" / "full_benchmark_2pct" / "analysis" / f"SI_recovery_decomposition_{SUF}.csv"
    out_csv.parent.mkdir(parents=True, exist_ok=True)
    pl.DataFrame(rows).write_csv(out_csv)
    print("\n" + str(pl.DataFrame(rows).select(
        ["enrichment"] + [f"{LABELS_M[m]}_rate_mean" for m in ORDER]
        + [f"TTTS_minus_{BLAB}_rate_mean", f"TRWS_minus_{BLAB}_rate_mean"])), flush=True)
    print(f"[SI] -> {out_csv.relative_to(REPO)}", flush=True)

    # ---- two figures: MAIN = rate gain over Greedy (both TACTICS); SI = recovery rate by tier ----
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    labels = [r["enrichment"] for r in rows]
    x = np.arange(len(labels)); ek = dict(capsize=2.5, capthick=0.9, elinewidth=0.9, ecolor="black")
    figdir = REPO / "figures" / "mechanism"; figdir.mkdir(parents=True, exist_ok=True)

    # MAIN: recovery gain over the stronger legacy (BLAB). For 3-comp a 2-panel figure
    # adds the value-weighted CONTRIBUTION panel that resolves the ceiling illusion.
    w2 = 0.38

    def _gainbars(ax, key):  # key in {"rate", "contrib"}
        ax.bar(x - w2 / 2, [r[f"TTTS_minus_{BLAB}_{key}_mean"] for r in rows], w2,
               yerr=[r[f"TTTS_minus_{BLAB}_{key}_sd"] for r in rows],
               label=f"TACTICS TT-TS − Legacy {BLAB}", color=COLORS[T], edgecolor="black", linewidth=0.4, error_kw=ek)
        ax.bar(x + w2 / 2, [r[f"TRWS_minus_{BLAB}_{key}_mean"] for r in rows], w2,
               yerr=[r[f"TRWS_minus_{BLAB}_{key}_sd"] for r in rows],
               label=f"TACTICS RWS − Legacy {BLAB}", color=COLORS[TR], edgecolor="black", linewidth=0.4, error_kw=ek)
        ax.axhline(0, color="black", lw=0.8)
        ax.set_xticks(x); ax.set_xticklabels(labels)
        ax.set_xlabel("Reagent enrichment (number of top-250 products,\nacross all queries and libraries)", fontsize=11)
        ax.grid(axis="y", alpha=0.3)
        for sp in ("top", "right"):
            ax.spines[sp].set_visible(False)

    if args.arity == 3:
        _cg = sum(r[f"TTTS_minus_{BLAB}_contrib_mean"] for r in rows)   # total compound gain (TT-TS)
        # stacked vertically (2x1) so the enrichment-tier bins align column-wise
        figB, (bTop, bBot) = plt.subplots(2, 1, figsize=(8.5, 9.6), sharex=True, facecolor="white")
        _gainbars(bTop, "rate"); _gainbars(bBot, "contrib")
        bTop.set_xlabel(""); bTop.tick_params(labelbottom=False)   # shared x-axis: label + ticks under the bottom panel only
        bTop.set_ylabel(f"Δ recovery RATE vs Legacy {BLAB} (%)", fontsize=11)
        bBot.set_ylabel("Contribution to the compound-recovery gain (%)", fontsize=11)
        bTop.set_title("a  Per-tier recovery-rate gain", fontsize=11, fontweight="bold", loc="left")
        bBot.set_title("b  Value-weighted contribution to the recovery gain", fontsize=11, fontweight="bold", loc="left")
        bTop.legend(fontsize=9.5, frameon=False)
        figB.suptitle(f"Three-component recovery gain over Legacy {BLAB} by enrichment tier",
                      fontsize=12.5, fontweight="bold")
        figB.tight_layout(rect=(0, 0, 1, 0.97))
    else:
        figB, b = plt.subplots(figsize=(8.5, 5.4), facecolor="white")
        _gainbars(b, "rate")
        b.set_ylabel(f"Δ recovery rate vs Legacy {BLAB} (%)", fontsize=11)
        b.legend(fontsize=10, frameon=False)
        b.set_title(f"Recovery-rate gain over Legacy {BLAB} by enrichment tier ({ALAB} libraries)",
                    fontsize=11.5, fontweight="bold")
        figB.tight_layout()
    pB = figdir / f"recovery_decomposition_gain{FSUF}.png"
    figB.savefig(pB, dpi=200); figB.savefig(pB.with_suffix(".pdf"))
    print(f"[FIG main] -> {pB.relative_to(REPO)}", flush=True)

    # 3-comp only: also emit a SINGLE-panel rate-gain figure (same style as the 2-comp
    # recovery_decomposition_gain.png) for the main-text body; the 2-panel figure above
    # carries the value-weighted contribution panel and moves to the SI.
    if args.arity == 3:
        figS, s = plt.subplots(figsize=(8.5, 5.4), facecolor="white")
        _gainbars(s, "rate")
        s.set_ylabel(f"Δ recovery rate vs Legacy {BLAB} (%)", fontsize=11)
        s.legend(fontsize=10, frameon=False)
        s.set_title(f"Recovery-rate gain over Legacy {BLAB} by enrichment tier ({ALAB} libraries)",
                    fontsize=11.5, fontweight="bold")
        figS.tight_layout()
        pS = figdir / "recovery_decomposition_gain_three_single.png"
        figS.savefig(pS, dpi=200); figS.savefig(pS.with_suffix(".pdf"))
        print(f"[FIG main-single] -> {pS.relative_to(REPO)}", flush=True)

    # SI: per-product recovery rate by tier, all four methods
    figA, a = plt.subplots(figsize=(8.5, 5.4), facecolor="white")
    nM = len(ORDER); w = 0.2
    for i, m in enumerate(ORDER):
        off = (i - (nM - 1) / 2) * w
        a.bar(x + off, [r[f"{LABELS_M[m]}_rate_mean"] for r in rows], w, yerr=[r[f"{LABELS_M[m]}_rate_sd"] for r in rows],
              label=LABELS_M[m], color=COLORS[m], edgecolor="black", linewidth=0.4, error_kw=ek)
    a.set_ylabel("Recovery rate (% of the tier's top products recovered)", fontsize=11)
    a.set_xticks(x); a.set_xticklabels(labels)
    a.set_xlabel("Reagent enrichment (number of top-250 products,\nacross all queries and libraries)", fontsize=11)
    a.grid(axis="y", alpha=0.3)
    for sp in ("top", "right"):
        a.spines[sp].set_visible(False)
    a.legend(fontsize=9.5, frameon=False, ncol=2)
    a.set_title(f"(SI) Per-product recovery rate by enrichment tier, all four methods ({ALAB})",
                fontsize=11.5, fontweight="bold")
    figA.tight_layout()
    pA = figdir / f"recovery_decomposition_rate{FSUF}.png"
    figA.savefig(pA, dpi=200); figA.savefig(pA.with_suffix(".pdf"))
    print(f"[FIG SI] -> {pA.relative_to(REPO)}", flush=True)


if __name__ == "__main__":
    main()
