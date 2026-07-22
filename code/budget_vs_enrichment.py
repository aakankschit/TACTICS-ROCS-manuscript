"""Budget allocation as a function of reagent enrichment (degree) — the explore/exploit
balance behind TACTICS > Greedy > RWS on two-component libraries.

For each (library, query) take the more-enriched component. For each productive reagent
(>=1 product in the query top-250) compute each method's budget SHARE = evals on that
reagent / total component evals (a distribution over the component's reagents; sums to 1
and is comparable across methods at equal budget). Each library is the unit of
replication: per-library mean share per enrichment bin, then mean +/- SD across the 10
two-component libraries.

Story: Legacy RWS under-funds enriched reagents everywhere (over-explores); Legacy
Greedy matches the TACTICS methods on the richest reagents but starves the mid-tier
(over-exploits); the two TACTICS methods fund both -> best of both worlds.

Outputs:
  outputs/full_benchmark_2pct/analysis/SI_budget_vs_enrichment_2comp.csv
  outputs/full_benchmark_2pct/analysis/budget_vs_enrichment_pool.parquet  (offline cache)
  figures/mechanism/budget_vs_enrichment.png  (+ .pdf)

Usage:
  python code/budget_vs_enrichment.py --benchmark ~/hpc3/TACTICS/outputs/full_benchmark_ema_cats --refresh
  python code/budget_vs_enrichment.py            # re-render offline from the cache
"""
from __future__ import annotations
import argparse
from pathlib import Path

import numpy as np
import polars as pl

REPO = Path(__file__).resolve().parent.parent
TWO_COMP = ['rxn101', 'rxn102a', 'rxn108b', 'rxn111b', 'rxn114b',
            'rxn203', 'rxn205', 'rxn206', 'rxn207', 'rxn208']
G = "Legacy Standard-Greedy"; R = "Legacy Enhanced-RWS"
T = "TACTICS Enhanced-TT-TS (GMIC)"; TR = "TACTICS Enhanced-RWS (GMIC)"
ORDER = [G, R, T, TR]
# canonical line-plot palette (matches code/manuscript_plots_ROCS.py)
COLORS = {G: "#76B7B2", R: "#B07AA1", T: "#E45756", TR: "#4C78A8"}
LABELS_M = {G: "Legacy Greedy", R: "Legacy RWS", T: "TACTICS TT-TS", TR: "TACTICS RWS"}
TAG = {G: "sG", R: "sR", T: "sT", TR: "sTR"}
TOP = 250
BINS = [(1, 1), (2, 3), (4, 7), (8, 15), (16, 10_000)]
BIN_LABELS = ["1", "2-3", "4-7", "8-15", "16+"]


def pooled_shares(benchmark: Path):
    pool = []  # (library, enrichment, sG, sR, sT, sTR)
    for lib in TWO_COMP:
        sc = pl.read_parquet(REPO / "data" / "scores" / f"{lib}.parquet")
        names = sc["Name"].to_list()
        splits = np.array([nm.split("_") for nm in names]).astype(np.int64)
        qcols = sorted(c for c in sc.columns if c.startswith("query_"))
        enr, enr_comp = {}, {}
        for q in qcols:
            qn = int(q.split("_")[1]); v = sc[q].to_numpy()
            idx = np.argpartition(-np.where(np.isnan(v), -np.inf, v), TOP)[:TOP]
            maxe = [0, 0]
            for c in range(2):
                u, cnt = np.unique(splits[idx, c], return_counts=True)
                for r, e in zip(u, cnt):
                    enr[(qn, c, int(r))] = int(e)
                maxe[c] = int(cnt.max())
            enr_comp[qn] = 0 if maxe[0] > maxe[1] else 1
        lf = (pl.scan_parquet(str(benchmark / "search" / lib / f"{lib}.parquet"))
              .filter((pl.col("phase") == "search") & pl.col("method").is_in(ORDER))
              .with_columns(pl.col("query_id").str.extract(r"(\d+)").cast(pl.Int64).alias("qn"))
              .with_columns([pl.col("Name").str.split("_").list.get(i).cast(pl.Int64).alias(f"r{i}") for i in range(2)]))
        per, tot = {}, {}
        for c in range(2):
            g = lf.group_by(["qn", "method", f"r{c}"]).agg(pl.len().alias("ev")).collect(engine="streaming")
            for row in g.iter_rows(named=True):
                per[(row["qn"], row["method"], c, row[f"r{c}"])] = row["ev"]
                tot[(row["qn"], row["method"], c)] = tot.get((row["qn"], row["method"], c), 0) + row["ev"]
        for (qn, c, r), e in enr.items():
            if c != enr_comp[qn]:
                continue
            sh, ok = {}, True
            for m in ORDER:
                tt = tot.get((qn, m, c))
                if not tt:
                    ok = False; break
                sh[m] = per.get((qn, m, c, r), 0) / tt
            if ok:
                pool.append((lib, e, sh[G], sh[R], sh[T], sh[TR]))
        print(f"  {lib} done ({len(pool)} reagent rows)", flush=True)
    return pool


def _bin(e):
    for (lo, hi), lbl in zip(BINS, BIN_LABELS):
        if lo <= e <= hi:
            return lbl
    return None


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--benchmark", type=Path, default=None,
                    help="Benchmark dir with search logs (needed only to (re)build the cache)")
    ap.add_argument("--cache", type=Path,
                    default=REPO / "outputs" / "full_benchmark_2pct" / "analysis" / "budget_vs_enrichment_pool.parquet")
    ap.add_argument("--refresh", action="store_true", help="Recompute the cache from the logs")
    args = ap.parse_args()

    schema = ["library", "e", "sG", "sR", "sT", "sTR"]
    if args.cache.exists() and not args.refresh:
        cached = pl.read_parquet(args.cache)
        if "sTR" not in cached.columns:
            raise SystemExit("Cache is stale (no TACTICS-RWS column). Re-run with --benchmark <dir> --refresh.")
        pool = list(cached.iter_rows())
        print(f"loaded cached pool: {len(pool)} reagent rows from {args.cache.name}", flush=True)
    elif args.benchmark:
        pool = pooled_shares(args.benchmark)
        args.cache.parent.mkdir(parents=True, exist_ok=True)
        pl.DataFrame(pool, orient="row", schema=schema).write_parquet(args.cache)
        print(f"cached pool -> {args.cache.relative_to(REPO)}", flush=True)
    else:
        raise SystemExit("No cache and no --benchmark. Mount the hpc3 logs and pass "
                         "--benchmark ~/hpc3/TACTICS/outputs/full_benchmark_ema_cats --refresh")

    libs = sorted(set(p[0] for p in pool))
    # per (lib, bin) mean per-mille share per method
    acc = {}   # (lib, bin) -> {method_tag: [shares]}
    idx_of = {"sG": 2, "sR": 3, "sT": 4, "sTR": 5}
    for row in pool:
        b = _bin(row[1]); k = (row[0], b)
        a = acc.setdefault(k, {tg: [] for tg in TAG.values()})
        for tg, i in idx_of.items():
            a[tg].append(row[i] * 1000)
    libmean = {k: {tg: float(np.mean(v[tg])) for tg in v} for k, v in acc.items()}

    rows = []
    for lbl in BIN_LABELS:
        per = [libmean[(lib, lbl)] for lib in libs if (lib, lbl) in libmean]
        if not per:
            continue
        rec = {"enrichment": lbl, "n_libraries": len(per),
               "n_reagents_total": sum(1 for p in pool if _bin(p[1]) == lbl)}
        for m in ORDER:
            tg = TAG[m]; vals = [d[tg] for d in per]
            rec[f"{LABELS_M[m]}_mean"] = round(float(np.mean(vals)), 2)
            rec[f"{LABELS_M[m]}_sd"] = round(float(np.std(vals, ddof=1)) if len(vals) > 1 else 0.0, 2)
        rows.append(rec)
    out_csv = REPO / "outputs" / "full_benchmark_2pct" / "analysis" / "SI_budget_vs_enrichment_2comp.csv"
    out_csv.parent.mkdir(parents=True, exist_ok=True)
    pl.DataFrame(rows).write_csv(out_csv)
    print("\n" + str(pl.DataFrame(rows)), flush=True)
    print(f"[SI] -> {out_csv.relative_to(REPO)}", flush=True)

    # ---- figure: raw budget-allocation bars, 4 methods, line-plot colors ----
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    labels = [r["enrichment"] for r in rows]
    x = np.arange(len(labels)); nM = len(ORDER); w = 0.2
    ek = dict(capsize=2.5, capthick=0.9, elinewidth=0.9, ecolor="black")
    fig, ax = plt.subplots(figsize=(10, 5.6), facecolor="white")
    for i, m in enumerate(ORDER):
        off = (i - (nM - 1) / 2) * w
        means = [r[f"{LABELS_M[m]}_mean"] for r in rows]
        sds = [r[f"{LABELS_M[m]}_sd"] for r in rows]
        ax.bar(x + off, means, w, yerr=sds, label=LABELS_M[m], color=COLORS[m],
               edgecolor="black", linewidth=0.4, error_kw=ek)
    ax.set_xticks(x); ax.set_xticklabels(labels)
    ax.set_xlabel("Reagent enrichment (number of products in query top-250)", fontsize=12)
    ax.set_ylabel("Budget share per reagent (per-mille of component budget)", fontsize=12)
    ax.set_title("Budget allocation by reagent enrichment — TACTICS balances explore/exploit\n"
                 "Legacy RWS under-funds enriched reagents; Greedy starves the mid-tier; both TACTICS methods fund both\n"
                 "(10 two-component libraries; error bars ±1 SD across libraries)",
                 fontsize=11, fontweight="bold")
    ax.legend(fontsize=10, frameon=False, ncol=2)
    ax.grid(axis="y", alpha=0.3)
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)
    fig.tight_layout()
    png = REPO / "figures" / "mechanism" / "budget_vs_enrichment.png"
    png.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(png, dpi=200); fig.savefig(png.with_suffix(".pdf"))
    print(f"[FIG] 4 methods; error bars = ±1 SD across {len(libs)} libraries -> {png.relative_to(REPO)}", flush=True)


if __name__ == "__main__":
    main()
