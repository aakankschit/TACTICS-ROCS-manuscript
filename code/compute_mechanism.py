"""
Compute the mechanism-section derived tables for `manuscript_sar_plots_ROCS.py`.

These tables are derived from the raw per-trial *search logs* of the canonical
benchmark (one ~1.5 GB parquet per library), which live on Zenodo / the engine
cluster, NOT in this repo. This script streams them once and writes small derived
parquet tables into `data/mechanism/`, which the notebook reads to draw Panels
A–E. The 30 GB of raw search logs are never copied into the repo.

Inputs (per library `<lib>`):
  <BENCHMARK>/search/<lib>/<lib>.parquet   columns: score, Name, phase,
                                           query_id, method, replicate
  data/scores/<lib>.parquet                ground-truth (product × query) scores

Outputs (data/mechanism/):
  reagent_table_<lib>_<query>.parquet  per-reagent landscape + recovery (Panels A/B)
  product_recovery_<lib>_<query>.parquet  per-product recovery probability under
                                       Legacy RWS vs TACTICS TT-TS, for the
                                       TT-TS-only structural-series highlight (Panel C)
  precision_<lib>.parquet              per (query, method, replicate) productive
                                       budget: OR (>=1 hit reagent) + FRAC
                                       (mean fraction of reagents hit) (Panels D/E)
  precision_summary.parquet            aggregate OR/FRAC per method per library

Usage:
  python code/compute_mechanism.py --benchmark ~/hpc3/TACTICS/outputs/full_benchmark_ema_cats
"""
from __future__ import annotations
import argparse
from pathlib import Path

import numpy as np
import polars as pl

G = "Legacy Standard-Greedy"
R = "Legacy Enhanced-RWS"
T = "TACTICS Enhanced-TT-TS (GMIC)"
TR = "TACTICS Enhanced-RWS (GMIC)"
METHODS = [G, R, T, TR]
SHORT = {G: "Legacy Greedy", R: "Legacy RWS", T: "TACTICS TT-TS", TR: "TACTICS RWS"}
TOPNS = [100, 250]
MUL = 10_000_000_000  # integer key packing: query_number * MUL + reagent_id

REPO = Path(__file__).resolve().parent.parent


def _search_path(benchmark: Path, lib: str) -> Path:
    return benchmark / "search" / lib / f"{lib}.parquet"


def _gt_and_landscape(lib: str, query: str):
    """Ground-truth top-N sets + per-reagent (z-mean, z-std) landscape for one query."""
    sc = pl.read_parquet(REPO / "data" / "scores" / f"{lib}.parquet")
    names = sc["Name"].to_list()
    qs = sc[query].to_numpy()
    n_comp = len(names[0].split("_"))
    order = np.argsort(-np.where(np.isnan(qs), -np.inf, qs))
    gt = {n: set(names[i] for i in order[:n]) for n in TOPNS}

    reagent_prods = [{} for _ in range(n_comp)]
    nm_to_score = {}
    for i, nm in enumerate(names):
        p = nm.split("_")
        if len(p) != n_comp:
            continue
        nm_to_score[nm] = qs[i]
        for ci in range(n_comp):
            reagent_prods[ci].setdefault(p[ci], []).append(nm)

    land = []
    for ci in range(n_comp):
        uniq = sorted(reagent_prods[ci])
        means = np.array([np.nanmean([nm_to_score[n] for n in reagent_prods[ci][r]]) for r in uniq])
        stds = np.array([np.nanstd([nm_to_score[n] for n in reagent_prods[ci][r]]) for r in uniq])
        m = ~np.isnan(means) & ~np.isnan(stds)
        zmean = np.full(len(uniq), np.nan); zstd = np.full(len(uniq), np.nan)
        zmean[m] = (means[m] - means[m].mean()) / means[m].std()
        zstd[m] = (stds[m] - stds[m].mean()) / stds[m].std()
        for k, r in enumerate(uniq):
            land.append((ci, r, float(zmean[k]), float(zstd[k])))
    land_df = pl.DataFrame(land, schema=["comp", "reagent", "zmean", "zstd"], orient="row")
    return gt, reagent_prods, land_df, n_comp


def reagent_table(benchmark: Path, lib: str, query: str) -> Path:
    """Panels A/B: per-reagent landscape + per-method recovery rates + eval spend."""
    gt, reagent_prods, land_df, n_comp = _gt_and_landscape(lib, query)
    df = (pl.scan_parquet(str(_search_path(benchmark, lib)))
          .filter((pl.col("query_id") == query) & pl.col("method").is_in(METHODS))
          .select(["method", "replicate", "Name", "score", "phase"])
          .collect(engine="streaming"))
    df = (df.filter(pl.col("score").is_not_nan())
          .with_columns(pl.col("score").rank("ordinal", descending=True)
                        .over(["method", "replicate"]).alias("rk")))
    nrep = df["replicate"].n_unique()

    # per-compound recovery probability per method/top-N
    recprob = {}
    for m in METHODS:
        for n in TOPNS:
            rec = (df.filter((pl.col("method") == m) & (pl.col("rk") <= n))
                   .filter(pl.col("Name").is_in(gt[n]))
                   .group_by("Name").agg((pl.len() / nrep).alias("p")))
            recprob[(m, n)] = dict(zip(rec["Name"].to_list(), rec["p"].to_list()))

    def reagent_rate(method, n):
        pr = recprob[(method, n)]
        out = {}
        for ci in range(n_comp):
            for r, prods in reagent_prods[ci].items():
                gtp = [p for p in prods if p in gt[n]]
                if gtp:
                    out[(ci, r)] = float(np.mean([pr.get(p, 0.0) for p in gtp]))
        return out

    out = land_df
    for mlabel, m in [("G", G), ("R", R), ("T", T)]:
        for n in TOPNS:
            rr = reagent_rate(m, n)
            tbl = pl.DataFrame([(k[0], k[1], v) for k, v in rr.items()],
                               schema=["comp", "reagent", f"rate{mlabel}_{n}"], orient="row")
            out = out.join(tbl, on=["comp", "reagent"], how="left")
    # Δrecovery (TT-TS − Legacy RWS) per top-N
    for n in TOPNS:
        out = out.with_columns((pl.col(f"rateT_{n}") - pl.col(f"rateR_{n}")).alias(f"dRec_{n}"))
    # hit / marginal flags
    hit100 = set((ci, r) for ci in range(n_comp) for r in reagent_prods[ci]
                 if any(p in gt[100] for p in reagent_prods[ci][r]))
    hit250 = set((ci, r) for ci in range(n_comp) for r in reagent_prods[ci]
                 if any(p in gt[250] for p in reagent_prods[ci][r]))
    flags = [(ci, r, (ci, r) in hit250, (ci, r) in hit250 and (ci, r) not in hit100)
             for (ci, r, _z, _s) in land_df.iter_rows()]
    out = out.join(pl.DataFrame(flags, schema=["comp", "reagent", "is_hit250", "is_marginal"], orient="row"),
                   on=["comp", "reagent"], how="left")
    # search-phase eval spend per reagent per method
    sp = (df.filter(pl.col("phase") != "warmup")
          .with_columns([pl.col("Name").str.split("_").list.get(i).alias(f"rg{i}") for i in range(n_comp)]))
    for mlabel, m in [("RWS", R), ("TTTS", T)]:
        d = sp.filter(pl.col("method") == m)
        parts = [d.group_by(f"rg{i}").agg((pl.len() / nrep).alias(f"ev_{mlabel}"))
                 .rename({f"rg{i}": "reagent"}).with_columns(pl.lit(i).alias("comp")) for i in range(n_comp)]
        ev = pl.concat(parts)
        out = out.join(ev.select("comp", "reagent", f"ev_{mlabel}"), on=["comp", "reagent"], how="left")

    dst = REPO / "data" / "mechanism" / f"reagent_table_{lib}_{query}.parquet"
    dst.parent.mkdir(parents=True, exist_ok=True)
    out.write_parquet(dst)
    print(f"  wrote {dst.relative_to(REPO)}  ({out.height} reagents)")

    # Per-product recovery probability (Legacy RWS vs TACTICS TT-TS) for Panel C's
    # "recovered by TT-TS but not Legacy RWS" highlight. One row per ground-truth
    # top-250 product; pX_n = fraction of replicates in which method X recovered it
    # within the top-n budget (0 where never recovered).
    prod_rows = [(
        nm,
        float(recprob[(R, 100)].get(nm, 0.0)), float(recprob[(T, 100)].get(nm, 0.0)),
        float(recprob[(R, 250)].get(nm, 0.0)), float(recprob[(T, 250)].get(nm, 0.0)),
    ) for nm in sorted(gt[TOPNS[-1]])]
    prod_df = pl.DataFrame(prod_rows, orient="row",
                           schema=["Name", "pR_100", "pT_100", "pR_250", "pT_250"])
    pdst = REPO / "data" / "mechanism" / f"product_recovery_{lib}_{query}.parquet"
    prod_df.write_parquet(pdst)
    print(f"  wrote {pdst.relative_to(REPO)}  ({prod_df.height} products)")
    return dst


def precision(benchmark: Path, lib: str) -> pl.DataFrame:
    """Panels D/E: per (query, method, replicate) productive-budget OR% + FRAC%."""
    sc = pl.read_parquet(REPO / "data" / "scores" / f"{lib}.parquet")
    names = np.array(sc["Name"].to_list())
    splits = np.array([nm.split("_") for nm in names]).astype(np.int64)
    n_comp = splits.shape[1]
    qcols = sorted(c for c in sc.columns if c.startswith("query_"))
    keys = set()
    for q in qcols:
        qnum = int(q.split("_")[1])  # real (1-indexed) query number, NOT enumerate position
        v = sc[q].to_numpy()
        idx = np.argsort(-np.where(np.isnan(v), -np.inf, v))[:TOPNS[-1]]
        for r in np.unique(splits[idx].ravel()):
            keys.add(qnum * MUL + int(r))
    hit_keys = pl.Series("k", list(keys), dtype=pl.Int64)

    lf = (pl.scan_parquet(str(_search_path(benchmark, lib)))
          .filter((pl.col("phase") == "search") & pl.col("method").is_in(METHODS))
          .with_columns(pl.col("query_id").str.extract(r"(\d+)").cast(pl.Int64).alias("qn"))
          .with_columns([pl.col("Name").str.split("_").list.get(i).cast(pl.Int64).alias(f"r{i}")
                         for i in range(n_comp)]))
    prod_or = None; hitcount = None
    for i in range(n_comp):
        e = (pl.col("qn") * MUL + pl.col(f"r{i}")).is_in(hit_keys)
        prod_or = e if prod_or is None else (prod_or | e)
        hitcount = e.cast(pl.Int8) if hitcount is None else (hitcount + e.cast(pl.Int8))
    res = (lf.with_columns([prod_or.alias("prod_or"), (hitcount / n_comp).alias("prod_frac")])
           .group_by(["qn", "method", "replicate"])
           .agg([pl.col("prod_or").mean().alias("or"), pl.col("prod_frac").mean().alias("frac")])
           .collect(engine="streaming")
           .with_columns([pl.col("or") * 100, pl.col("frac") * 100,
                          pl.lit(lib).alias("library"), pl.lit(n_comp).alias("n_comp")]))
    dst = REPO / "data" / "mechanism" / f"precision_{lib}.parquet"
    res.write_parquet(dst)
    print(f"  wrote {dst.relative_to(REPO)}  ({n_comp}-comp, {res.height} cells)")
    return res


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--benchmark", required=True, type=Path,
                    help="Benchmark dir containing search/<lib>/<lib>.parquet")
    ap.add_argument("--demo-lib", default="rxn108b")
    ap.add_argument("--demo-query", default="query_005")
    ap.add_argument("--precision-libs", nargs="+",
                    default=["rxn108b", "mannich", "poparov", "dobener"],
                    help="Libraries for the precision panels (2-comp + 3-comp contrast)")
    args = ap.parse_args()

    print(f"[1] reagent table for {args.demo_lib}/{args.demo_query}")
    reagent_table(args.benchmark, args.demo_lib, args.demo_query)

    print(f"[2] precision for {args.precision_libs}")
    summ = []
    for lib in args.precision_libs:
        res = precision(args.benchmark, lib)
        g = res.group_by(["library", "n_comp", "method"]).agg(
            [pl.col("or").mean().round(1).alias("OR_pct"), pl.col("frac").mean().round(1).alias("FRAC_pct")])
        summ.append(g)
    summary = (pl.concat(summ)
               .with_columns(pl.col("method").replace_strict(SHORT).alias("method"))
               .sort(["n_comp", "library", "method"]))
    summary.write_parquet(REPO / "data" / "mechanism" / "precision_summary.parquet")
    print("  wrote data/mechanism/precision_summary.parquet")
    print("done.")


if __name__ == "__main__":
    main()
