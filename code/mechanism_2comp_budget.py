"""Build the 2-component budget-by-tier cache (ALL components, top-250) with the identical
methodology used for 3-component in mechanism_3comp.py, so the two can share one combined
budget-reallocation figure. Streams the 2-comp hpc3 search logs once.

Output: outputs/full_benchmark_2pct/analysis/mech2_budget_tier.csv
  per (2-comp library, tier incl. "0"=non-productive): % of each method's budget on the tier
  (budget_G/R/T) and % of the query top-250 value there (value_pct).

Run: python code/mechanism_2comp_budget.py
"""
from __future__ import annotations
import numpy as np, polars as pl, os
from pathlib import Path

REPO = Path(__file__).resolve().parent.parent
HP = Path(os.path.expanduser("~/hpc3/TACTICS/outputs/full_benchmark_ema_cats"))
ANALYSIS = REPO / "outputs" / "full_benchmark_2pct" / "analysis"
TWO = ['rxn101', 'rxn102a', 'rxn108b', 'rxn111b', 'rxn114b',
       'rxn203', 'rxn205', 'rxn206', 'rxn207', 'rxn208']
G = "Legacy Standard-Greedy"; R = "Legacy Enhanced-RWS"; T = "TACTICS Enhanced-TT-TS (GMIC)"
TOPN = 250
BINS = [(1, 1), (2, 3), (4, 7), (8, 15), (16, 10 ** 9)]; BL = ["1", "2-3", "4-7", "8-15", "16+"]


def tier_of(e):
    for (lo, hi), l in zip(BINS, BL):
        if lo <= e <= hi:
            return l
    return None


def rows_for(lib):
    # enrichment per (qn, comp, reagent) at top-250, ALL components (ncomp=2)
    sc = pl.read_parquet(REPO / f"data/scores/{lib}.parquet")
    splits = np.array([nm.split("_") for nm in sc["Name"].to_list()]).astype(np.int64)
    ncomp = splits.shape[1]
    qcols = sorted(c for c in sc.columns if c.startswith("query_"))
    enr = {}  # (qn,comp,reagent) -> e250
    for q in qcols:
        qn = int(q.split("_")[1]); v = sc[q].to_numpy(); vv = np.where(np.isnan(v), -np.inf, v)
        top = np.argpartition(-vv, TOPN)[:TOPN]
        for c in range(ncomp):
            u, cnt = np.unique(splits[top, c], return_counts=True)
            for r, e in zip(u, cnt):
                enr[(qn, c, int(r))] = int(e)
    # budget: per (qn, method, comp, reagent) evals + per (qn, method, comp) total
    lf = (pl.scan_parquet(str(HP / "search" / lib / f"{lib}.parquet"))
          .filter((pl.col("phase") == "search") & pl.col("method").is_in([G, R, T]))
          .with_columns(pl.col("query_id").str.extract(r"(\d+)").cast(pl.Int64).alias("qn"))
          .with_columns([pl.col("Name").str.split("_").list.get(i).cast(pl.Int64).alias(f"r{i}") for i in range(ncomp)]))
    # accumulate per (qn, comp, method, tier) budget share, over query-components
    from collections import defaultdict
    acc = defaultdict(float)          # (qn, c, method, tier) -> summed share
    seen = set()                      # (qn, c, method)
    mass = defaultdict(float); tot_mass = defaultdict(float)  # (qn,c,tier)->enr ; (qn,c)->total
    for c in range(ncomp):
        g = lf.group_by(["qn", "method", f"r{c}"]).agg(pl.len().alias("ev")).collect(engine="streaming")
        tot = g.group_by(["qn", "method"]).agg(pl.col("ev").sum().alias("tot"))
        g = g.join(tot, on=["qn", "method"])
        for row in g.iter_rows(named=True):
            e = enr.get((row["qn"], c, row[f"r{c}"]), 0)
            l = tier_of(e)
            seen.add((row["qn"], c, row["method"]))
            if l:
                acc[(row["qn"], c, row["method"], l)] += row["ev"] / row["tot"] * 100  # percent
    # value mass per tier from enr
    for (qn, c, r), e in enr.items():
        l = tier_of(e)
        if l:
            mass[(qn, c, l)] += e
        tot_mass[(qn, c)] += e
    # per-library mean over (qn,comp)
    qc_by_method = defaultdict(set)
    for (qn, c, m) in seen:
        qc_by_method[m].add((qn, c))
    out = []
    prod = {"G": [], "R": [], "T": []}
    for l in BL:
        bud = {}
        for m, tag in [(G, "G"), (R, "R"), (T, "T")]:
            vals = [acc.get((qn, c, m, l), 0.0) for (qn, c) in qc_by_method[m]]
            bud[tag] = float(np.mean(vals)) if vals else 0.0
            prod[tag].append(bud[tag])
        vp = float(np.mean([mass.get((qn, c, l), 0.0) / tot_mass[(qn, c)] * 100
                            for (qn, c) in tot_mass])) if tot_mass else 0.0
        out.append({"library": lib, "tier": l, "budget_G": bud["G"], "budget_R": bud["R"],
                    "budget_T": bud["T"], "value_pct": vp})
    out.append({"library": lib, "tier": "0",
                "budget_G": 100 - sum(prod["G"]), "budget_R": 100 - sum(prod["R"]),
                "budget_T": 100 - sum(prod["T"]), "value_pct": 0.0})
    print(f"  {lib} done", flush=True)
    return out


if __name__ == "__main__":
    ANALYSIS.mkdir(parents=True, exist_ok=True)
    rows = []
    for lib in TWO:
        rows += rows_for(lib)
    pl.DataFrame(rows).write_csv(ANALYSIS / "mech2_budget_tier.csv")
    print(f"[FIG-DATA] {ANALYSIS/'mech2_budget_tier.csv'}")
