"""
Verify the within-component budget-concentration mechanism across ALL 2-component
ROCS libraries × 109 queries × replicates.

Claim under test (from the §3.6 single-query demonstrators rxn108b/query_005 and
/query_039): within a component, TACTICS spends a larger share of its (structurally
fixed 50/50) evaluation budget on the *productive* reagents — those carrying >=1
product in the query top-250 — than Legacy RWS does, and this concentration
advantage is larger in the component with the higher *degree* of enrichment (a few
reagents carrying many products).

Two halves:
  (A) degree of enrichment   — ground truth only (data/scores), always computed.
  (B) budget concentration   — needs the per-trial SEARCH LOGS
      (<benchmark>/search/<lib>/<lib>.parquet, ~1.5 GB/lib, on Zenodo / hpc3).
      Skipped per-library if the log is absent.

Metric (B), per (library, query, replicate, method, component c):
    conc_c = mean over search-phase evals of [ the eval's component-c reagent
             carries >=1 product in the query top-250 ]
i.e. the fraction of that method's component-c budget that lands on productive
reagents. Compared TACTICS TT-TS vs Legacy RWS.

Usage:
  python code/check_budget_concentration.py --benchmark ~/hpc3/TACTICS/outputs/full_benchmark_ema_cats
  python code/check_budget_concentration.py                      # (A) only, no logs
"""
from __future__ import annotations
import argparse
from pathlib import Path

import numpy as np
import polars as pl

REPO = Path(__file__).resolve().parent.parent
TWO_COMP = ['rxn101', 'rxn102a', 'rxn108b', 'rxn111b', 'rxn114b',
            'rxn203', 'rxn205', 'rxn206', 'rxn207', 'rxn208']
G = "Legacy Standard-Greedy"
R = "Legacy Enhanced-RWS"
T = "TACTICS Enhanced-TT-TS (GMIC)"
TR = "TACTICS Enhanced-RWS (GMIC)"
METHODS = [G, R, T]                   # Greedy + RWS baselines vs TACTICS (Greedy beats RWS; for SI)
TOP = 250
MUL = 10_000_000_000                  # qnum * MUL + reagent_id key packing


def gt_hits_and_enrichment(lib: str):
    """Per component: hit-key set {qnum*MUL + reagent} and per-(query,comp) degree
    of enrichment (max products carried by one reagent in the top-250)."""
    sc = pl.read_parquet(REPO / "data" / "scores" / f"{lib}.parquet")
    names = sc["Name"].to_list()
    splits = np.array([nm.split("_") for nm in names]).astype(np.int64)  # (P, ncomp)
    n_comp = splits.shape[1]
    qcols = sorted(c for c in sc.columns if c.startswith("query_"))
    hit_keys = [set() for _ in range(n_comp)]
    enrich = {}  # (qnum, comp) -> max enrichment
    for q in qcols:
        qnum = int(q.split("_")[1])
        v = sc[q].to_numpy()
        vv = np.where(np.isnan(v), -np.inf, v)
        idx = np.argpartition(-vv, TOP)[:TOP]
        for c in range(n_comp):
            uniq, counts = np.unique(splits[idx, c], return_counts=True)
            for r in uniq:
                hit_keys[c].add(qnum * MUL + int(r))
            enrich[(qnum, c)] = int(counts.max())
    return hit_keys, enrich, n_comp, qcols


def concentration(benchmark: Path, lib: str, hit_keys, n_comp):
    """Per (qn, method, replicate, component) within-component budget concentration."""
    log = benchmark / "search" / lib / f"{lib}.parquet"
    if not log.exists():
        return None
    lf = (pl.scan_parquet(str(log))
          .filter((pl.col("phase") == "search") & pl.col("method").is_in(METHODS))
          .with_columns(pl.col("query_id").str.extract(r"(\d+)").cast(pl.Int64).alias("qn"))
          .with_columns([pl.col("Name").str.split("_").list.get(i).cast(pl.Int64).alias(f"r{i}")
                         for i in range(n_comp)]))
    exprs = []
    for c in range(n_comp):
        keys = pl.Series("k", list(hit_keys[c]), dtype=pl.Int64).implode()
        exprs.append(((pl.col("qn") * MUL + pl.col(f"r{c}")).is_in(keys)).alias(f"hit{c}"))
    res = (lf.with_columns(exprs)
           .group_by(["qn", "method", "replicate"])
           .agg([pl.col(f"hit{c}").mean().alias(f"conc{c}") for c in range(n_comp)])
           .collect(engine="streaming"))
    return res


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--benchmark", type=Path, default=None,
                    help="Benchmark dir with search/<lib>/<lib>.parquet (omit for ground-truth-only)")
    ap.add_argument("--libs", nargs="+", default=None,
                    help="Subset of the 10 two-component libraries (default: all)")
    args = ap.parse_args()
    libs = [l for l in (args.libs or TWO_COMP) if l in TWO_COMP] or TWO_COMP

    print(f"{'lib':9s} {'comp':5s} {'degE':>6s} {'Greedy%':>8s} {'L-RWS%':>8s} "
          f"{'TACTICS%':>9s} {'TAC-RWS':>8s}", flush=True)
    per_lib = []
    matchesT, matchesG = [], []   # per query: does the method's advantage-over-RWS land in the most-enriched comp?
    conc_rec = []                 # (TACTICS conc advantage on enriched comp, recovery advantage) per query
    degE_cR, degE_cT, degE_cG = [], [], []   # (degE, concentration) per (query,comp) per method
    lib_rows = []                 # per-library consistency rows

    # compound recovery (outcome) is local: recovery_summary has per (lib,query,method,replicate,top_n)
    rec_path = REPO / "outputs" / "full_benchmark_2pct" / "analysis" / "recovery_summary.parquet"
    rec_all = (pl.read_parquet(rec_path).filter((pl.col("top_n") == TOP) & pl.col("method").is_in([R, T]))
               if rec_path.exists() else None)

    for lib in libs:
        hit_keys, enrich, n_comp, qcols = gt_hits_and_enrichment(lib)
        deg = {c: np.mean([enrich[(int(q.split('_')[1]), c)] for q in qcols]) for c in range(n_comp)}
        res = concentration(args.benchmark, lib, hit_keys, n_comp) if args.benchmark else None
        if res is None:
            for c in range(n_comp):
                print(f"{lib:9s} C{c+1:<4d} {deg[c]:6.1f} {'--':>8s} {'--':>8s} {'--':>9s} {'--':>8s} (no search log)", flush=True)
            continue
        for c in range(n_comp):
            grd = res.filter(pl.col("method") == G)[f"conc{c}"].mean() * 100
            rws = res.filter(pl.col("method") == R)[f"conc{c}"].mean() * 100
            tac = res.filter(pl.col("method") == T)[f"conc{c}"].mean() * 100
            print(f"{lib:9s} C{c+1:<4d} {deg[c]:6.1f} {grd:8.1f} {rws:8.1f} {tac:9.1f} {tac-rws:+8.1f}", flush=True)
            per_lib.append((lib, c, deg[c], grd, rws, tac, tac - rws))
        # per-query, per-component concentration for Greedy / RWS / TACTICS (mean over replicates)
        pq = (res.group_by("qn").agg(
            [pl.col(f"conc{c}").filter(pl.col("method") == m).mean().alias(f"{tag}{c}")
             for (m, tag) in [(G, "cG"), (R, "cR"), (T, "cT")] for c in range(n_comp)]))
        # per-query recovery advantage (outcome), TACTICS − RWS at top-250, mean over replicates
        radv = {}
        if rec_all is not None:
            rl = rec_all.filter(pl.col("library_id") == lib)
            for q in qcols:
                fr = rl.filter(pl.col("query_id") == q)
                rr = fr.filter(pl.col("method") == R)["recovery_frac"].mean()
                rt = fr.filter(pl.col("method") == T)["recovery_frac"].mean()
                if rr is not None and rt is not None:
                    radv[int(q.split("_")[1])] = (rt - rr) * 100
        lmT, lmG, lcT, lcG, lr = [], [], [], [], []   # this library's per-query accumulators
        for row in pq.iter_rows(named=True):
            qn = row["qn"]
            degs = [enrich.get((qn, c)) for c in range(n_comp)]
            cG = [row[f"cG{c}"] for c in range(n_comp)]
            cR = [row[f"cR{c}"] for c in range(n_comp)]
            cT = [row[f"cT{c}"] for c in range(n_comp)]
            if any(x is None for x in degs + cG + cR + cT):
                continue
            advT = [cT[c] - cR[c] for c in range(n_comp)]   # TACTICS concentration advantage over RWS
            advG = [cG[c] - cR[c] for c in range(n_comp)]   # Greedy concentration advantage over RWS
            enr_c = int(np.argmax(degs))
            mT = (enr_c == int(np.argmax(advT))); mG = (enr_c == int(np.argmax(advG)))
            matchesT.append(mT); matchesG.append(mG); lmT.append(mT); lmG.append(mG)
            lcT.append(advT[enr_c] * 100); lcG.append(advG[enr_c] * 100)
            if qn in radv:
                conc_rec.append((advT[enr_c] * 100, radv[qn])); lr.append(radv[qn])
            for c in range(n_comp):
                degE_cR.append((degs[c], cR[c] * 100))
                degE_cT.append((degs[c], cT[c] * 100))
                degE_cG.append((degs[c], cG[c] * 100))
        lib_rows.append((lib, len(lmT),
                         np.mean(lmT) * 100 if lmT else float("nan"),
                         np.mean(lmG) * 100 if lmG else float("nan"),
                         np.mean(lcT) if lcT else float("nan"),
                         np.mean(lcG) if lcG else float("nan"),
                         np.mean(lr) if lr else float("nan")))

    # ---- per-library consistency ----
    if lib_rows:
        print("\n=== PER-LIBRARY CONSISTENCY: adaptive targeting of the enriched component ===", flush=True)
        print(f"{'lib':9s} {'nq':>4s} {'TAC_match%':>10s} {'Grdy_match%':>11s} "
              f"{'TAC-RWS(enr)':>13s} {'Grdy-RWS(enr)':>14s} {'rec_adv pp':>11s}", flush=True)
        for (lib, nq, mT, mG, cT_, cG_, rr) in lib_rows:
            print(f"{lib:9s} {nq:4d} {mT:9.0f}% {mG:10.0f}% {cT_:+13.1f} {cG_:+14.1f} {rr:+11.1f}", flush=True)

    # ---- pooled summary ----
    if per_lib:
        adv2 = [r[6] for r in per_lib]
        print("\n=== POOLED SUMMARY ===", flush=True)
        print(f"  TACTICS−RWS concentration advantage (pp) per (library,component): "
              f"min={min(adv2):+.1f} median={np.median(adv2):+.1f} max={max(adv2):+.1f}", flush=True)
        if matchesT:
            print(f"  ADAPTIVE TARGETING (method's advantage-over-RWS lands in the most-enriched comp): "
                  f"TACTICS={np.mean(matchesT)*100:.0f}%  Greedy={np.mean(matchesG)*100:.0f}%  "
                  f"(n={len(matchesT)} queries; 50% = chance)", flush=True)
        if degE_cR and degE_cT and degE_cG:
            def _cc(a):
                a = np.array(a); return float(np.corrcoef(a[:, 0], a[:, 1])[0, 1])
            print(f"  ENRICHMENT-TRACKING corr(degree-of-enrichment, concentration): "
                  f"TACTICS={_cc(degE_cT):+.2f}  Greedy={_cc(degE_cG):+.2f}  Legacy RWS={_cc(degE_cR):+.2f} "
                  f"(RWS round-robin does not track enrichment)", flush=True)
        if conc_rec:
            C = np.array([c[0] for c in conc_rec]); Rv = np.array([c[1] for c in conc_rec])
            print(f"  ADAPTATION→SUPERIORITY corr(TACTICS conc advantage on enriched comp, "
                  f"recovery advantage @top-250) = {float(np.corrcoef(C, Rv)[0,1]):+.2f}  "
                  f"(n={len(conc_rec)} queries); mean recovery advantage = {Rv.mean():+.1f} pp", flush=True)

    # ---------- SI tables ----------
    out_dir = REPO / "outputs" / "full_benchmark_2pct" / "analysis"
    out_dir.mkdir(parents=True, exist_ok=True)
    # Recovery SI (local; Greedy + RWS baselines vs both TACTICS methods, top-100 & top-250)
    if rec_path.exists():
        rsf = pl.read_parquet(rec_path).filter(
            pl.col("library_id").is_in(TWO_COMP) & pl.col("method").is_in([G, R, T, TR]))
        rec_rows = []
        for lib in TWO_COMP:
            row = {"library": lib}
            for nm, key in [("Greedy", G), ("LegacyRWS", R), ("TACTICS_TTTS", T), ("TACTICS_RWS", TR)]:
                for n in (100, 250):
                    f = rsf.filter((pl.col("library_id") == lib) & (pl.col("method") == key) & (pl.col("top_n") == n))
                    row[f"{nm}_top{n}"] = round(f["recovery_frac"].mean() * 100, 1) if f.height else None
            rec_rows.append(row)
        rec_out = out_dir / "SI_recovery_2comp.csv"
        pl.DataFrame(rec_rows).write_csv(rec_out)
        print(f"\n[SI] recovery table (Greedy/RWS/TACTICS, top-100 & 250) -> {rec_out.relative_to(REPO)}", flush=True)
    # Budget-concentration SI (needs logs)
    if per_lib:
        conc_out = out_dir / "SI_budget_concentration_2comp.csv"
        pl.DataFrame(per_lib, orient="row",
                     schema=["library", "comp", "degE", "Greedy_conc", "LegacyRWS_conc",
                             "TACTICS_conc", "TACTICS_minus_RWS"]).write_csv(conc_out)
        print(f"[SI] budget-concentration table (Greedy/RWS/TACTICS) -> {conc_out.relative_to(REPO)}", flush=True)
    if lib_rows:
        cons_out = out_dir / "SI_adaptive_consistency_2comp.csv"
        pl.DataFrame(lib_rows, orient="row",
                     schema=["library", "n_queries", "TACTICS_match_pct", "Greedy_match_pct",
                             "TACTICS_minus_RWS_conc_enriched", "Greedy_minus_RWS_conc_enriched",
                             "recovery_adv_pp"]).write_csv(cons_out)
        print(f"[SI] adaptive-consistency table (per library) -> {cons_out.relative_to(REPO)}", flush=True)


if __name__ == "__main__":
    main()
