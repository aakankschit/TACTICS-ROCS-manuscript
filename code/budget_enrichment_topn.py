"""Does TACTICS's reagent-enrichment targeting explain the *growth* of its advantage
with top-N — and does it carry over to THREE-component libraries?

Mechanism under test (extends the §3.6 two-component story to three-component
libraries). The binary "fraction of budget on hit-bearing reagents" SATURATES on
three-component libraries (≈1 pp gap) because, with three reagent positions, almost
every evaluation touches some productive reagent. But the *graded* relationship — how
steeply a method's per-reagent budget tracks reagent ENRICHMENT (number of the
reagent's products in the query top-N) — need not saturate. The claim:

  TACTICS spends its (structurally fixed) budget more steeply on the more-enriched
  reagents than Legacy RWS does, on three-component libraries as well as two; and
  this enrichment-targeting GROWS as the top-N window widens, mirroring the growth of
  the recovery advantage with top-N.

Key efficiency: the budget allocation is FIXED (one search per method), so we stream
each library's search log ONCE for per-(query, component, reagent) evaluation counts,
then recompute enrichment at each top-N cheaply from data/scores.

Per (library, query, component, reagent) we record:
  e{N}      enrichment = # of the reagent's products in the query top-N (N=100/150/250)
  ev{G,R,T} mean search-phase evaluations the method spends on the reagent / replicate
  s{G,R,T}  within-component budget SHARE (ev / component total), per-mille; comparable
            across methods at equal budget.

Outputs (outputs/full_benchmark_2pct/analysis/ + figures/mechanism/):
  budget_enrichment_topn_pool.parquet            per-reagent cache (re-style offline)
  SI_budget_enrichment_topn_<grp>.csv            share per (top-N, enrichment bin, method)
  SI_enrichment_slope_topn_<grp>.csv             per-library slope/corr per top-N
  budget_enrichment_topn_<grp>.{png,pdf}         binned-share bars, faceted by top-N
  enrichment_targeting_vs_topn_<grp>.{png,pdf}   slope gap & corr vs top-N (+ recovery adv)

Usage (build the cache; needs the hpc3 / Zenodo search logs):
  python code/budget_enrichment_topn.py --benchmark ~/hpc3/TACTICS/outputs/full_benchmark_ema_cats
  python code/budget_enrichment_topn.py --group two      # re-style 2-comp from cache
"""
from __future__ import annotations
import argparse
from pathlib import Path

import numpy as np
import polars as pl

REPO = Path(__file__).resolve().parent.parent
TWO = ['rxn101', 'rxn102a', 'rxn108b', 'rxn111b', 'rxn114b',
       'rxn203', 'rxn205', 'rxn206', 'rxn207', 'rxn208']
THREE = ['mannich', 'poparov', 'betti', 'passerini', 'amide-suzuki',
         'niementowski', 'petasis', 'groebke-blackburn-bienayme', 'orru', 'dobener']
G = "Legacy Standard-Greedy"; R = "Legacy Enhanced-RWS"; T = "TACTICS Enhanced-TT-TS (GMIC)"
TOPNS = [100, 150, 250]
BINS = [(1, 1), (2, 3), (4, 7), (8, 15), (16, 10 ** 9)]
BIN_LABELS = ["1", "2-3", "4-7", "8-15", "16+"]


def _bin(e):
    for (lo, hi), lbl in zip(BINS, BIN_LABELS):
        if lo <= e <= hi:
            return lbl
    return None


def enrichment(lib: str):
    """Per (query, component, reagent): products-in-top-N counts for each N in TOPNS."""
    sc = pl.read_parquet(REPO / "data" / "scores" / f"{lib}.parquet")
    names = sc["Name"].to_list()
    splits = np.array([nm.split("_") for nm in names]).astype(np.int64)
    n_comp = splits.shape[1]
    qcols = sorted(c for c in sc.columns if c.startswith("query_"))
    out = {}  # (qn, comp, reagent) -> [e100, e150, e250]
    for q in qcols:
        qn = int(q.split("_")[1])
        v = sc[q].to_numpy()
        order = np.argsort(-np.where(np.isnan(v), -np.inf, v))
        for k, N in enumerate(TOPNS):
            idx = order[:N]
            for c in range(n_comp):
                u, cnt = np.unique(splits[idx, c], return_counts=True)
                for r, e in zip(u, cnt):
                    key = (qn, c, int(r))
                    if key not in out:
                        out[key] = [0, 0, 0]
                    out[key][k] = int(e)
    return out, n_comp


def per_reagent_budget(benchmark: Path, lib: str, n_comp: int):
    """Per (qn, method, comp, reagent) mean evals/replicate, + per (qn, method, comp) total."""
    log = benchmark / "search" / lib / f"{lib}.parquet"
    if not log.exists():
        return None, None
    lf = (pl.scan_parquet(str(log))
          .filter((pl.col("phase") == "search") & pl.col("method").is_in([G, R, T]))
          .with_columns(pl.col("query_id").str.extract(r"(\d+)").cast(pl.Int64).alias("qn"))
          .with_columns([pl.col("Name").str.split("_").list.get(i).cast(pl.Int64).alias(f"r{i}")
                         for i in range(n_comp)]))
    nrep = (lf.select(pl.col("replicate").n_unique()).collect(engine="streaming")).item()
    per, tot = {}, {}
    for c in range(n_comp):
        g = lf.group_by(["qn", "method", f"r{c}"]).agg(pl.len().alias("ev")).collect(engine="streaming")
        for row in g.iter_rows(named=True):
            ev = row["ev"] / nrep
            per[(row["qn"], row["method"], c, row[f"r{c}"])] = ev
            tot[(row["qn"], row["method"], c)] = tot.get((row["qn"], row["method"], c), 0.0) + ev
    return per, tot


def build_pool(benchmark: Path, libs):
    rows = []
    for lib in libs:
        enr, n_comp = enrichment(lib)
        per, tot = per_reagent_budget(benchmark, lib, n_comp)
        if per is None:
            print(f"  {lib}: no search log, skipped", flush=True); continue
        for (qn, c, r), es in enr.items():
            if max(es) < 1:
                continue
            ev = {m: per.get((qn, m, c, r), 0.0) for m in (G, R, T)}
            sh = {}
            ok = True
            for m in (G, R, T):
                tt = tot.get((qn, m, c))
                if not tt:
                    ok = False; break
                sh[m] = ev[m] / tt
            if not ok:
                continue
            rows.append((lib, n_comp, qn, c, r, es[0], es[1], es[2],
                         ev[G], ev[R], ev[T], sh[G] * 1000, sh[R] * 1000, sh[T] * 1000))
        print(f"  {lib} done ({len(rows)} reagent rows cumulative)", flush=True)
    return pl.DataFrame(rows, orient="row",
                        schema=["library", "ncomp", "qn", "comp", "reagent",
                                "e100", "e150", "e250", "evG", "evR", "evT", "sG", "sR", "sT"])


def recovery_adv():
    """Mean TACTICS−RWS recovery advantage (pp) per library at each top-N (local)."""
    rs = REPO / "outputs" / "full_benchmark_2pct" / "analysis" / "recovery_summary.parquet"
    if not rs.exists():
        return {}
    df = (pl.read_parquet(rs).filter(pl.col("method").is_in([R, T]) & pl.col("top_n").is_in(TOPNS))
          .group_by(["library_id", "method", "top_n"]).agg(pl.col("recovery_frac").mean().alias("rec")))
    adv = {}
    for lib in df["library_id"].unique().to_list():
        for n in TOPNS:
            rr = df.filter((pl.col("library_id") == lib) & (pl.col("method") == R) & (pl.col("top_n") == n))["rec"]
            rt = df.filter((pl.col("library_id") == lib) & (pl.col("method") == T) & (pl.col("top_n") == n))["rec"]
            if len(rr) and len(rt):
                adv[(lib, n)] = (rt[0] - rr[0]) * 100
    return adv


def analyze(pool: pl.DataFrame, libs, group: str):
    pool = pool.filter(pl.col("library").is_in(libs))
    e_cols = {100: "e100", 150: "e150", 250: "e250"}
    libs_present = sorted(pool["library"].unique().to_list())

    # ---- (1) binned share per (top-N, bin, method); library = unit of replication ----
    bin_rows = []
    for N in TOPNS:
        ecol = e_cols[N]
        sub = pool.filter(pl.col(ecol) >= 1)
        # per-library mean share per bin
        per_lib = {}  # (lib, bin) -> (mean sG, sR, sT)
        for lib in libs_present:
            s = sub.filter(pl.col("library") == lib)
            es = s[ecol].to_numpy()
            blab = np.array([_bin(int(e)) for e in es], dtype=object)
            for lbl in BIN_LABELS:
                mask = blab == lbl
                if mask.sum() == 0:
                    continue
                per_lib[(lib, lbl)] = (float(s["sG"].to_numpy()[mask].mean()),
                                       float(s["sR"].to_numpy()[mask].mean()),
                                       float(s["sT"].to_numpy()[mask].mean()))
        for lbl in BIN_LABELS:
            vals = [per_lib[(lib, lbl)] for lib in libs_present if (lib, lbl) in per_lib]
            if not vals:
                continue
            def msd(i):
                a = [v[i] for v in vals]
                return round(float(np.mean(a)), 2), round(float(np.std(a, ddof=1)) if len(a) > 1 else 0.0, 2)
            gm, gs = msd(0); rm, rs = msd(1); tm, ts = msd(2)
            bin_rows.append({"top_n": N, "enrichment": lbl, "n_libraries": len(vals),
                             "Greedy_mean": gm, "Greedy_sd": gs, "LegacyRWS_mean": rm, "LegacyRWS_sd": rs,
                             "TACTICS_mean": tm, "TACTICS_sd": ts,
                             "TACTICS_minus_RWS": round(tm - rm, 2), "TACTICS_minus_Greedy": round(tm - gm, 2)})
    bin_df = pl.DataFrame(bin_rows)
    out_dir = REPO / "outputs" / "full_benchmark_2pct" / "analysis"
    bin_df.write_csv(out_dir / f"SI_budget_enrichment_topn_{group}.csv")

    # ---- (2) per-library enrichment slope & corr per top-N (pooled reagents over all comps) ----
    slope_rows = []
    for N in TOPNS:
        ecol = e_cols[N]
        for lib in libs_present:
            s = pool.filter((pl.col("library") == lib) & (pl.col(ecol) >= 1))
            x = s[ecol].to_numpy().astype(float)
            if len(x) < 3 or x.std() == 0:
                continue
            def fit(col):
                y = s[col].to_numpy().astype(float)
                m = float(np.polyfit(x, y, 1)[0])
                r = float(np.corrcoef(x, y)[0, 1])
                return m, r
            mG, rG = fit("sG"); mR, rR = fit("sR"); mT, rT = fit("sT")
            d = (s["sT"].to_numpy() - s["sR"].to_numpy()).astype(float)
            corr_diff = float(np.corrcoef(x, d)[0, 1]) if d.std() > 0 else float("nan")
            slope_rows.append({"library": lib, "top_n": N,
                               "slope_TACTICS": round(mT, 3), "slope_RWS": round(mR, 3), "slope_Greedy": round(mG, 3),
                               "slope_T_minus_R": round(mT - mR, 3),
                               "corr_TACTICS": round(rT, 3), "corr_RWS": round(rR, 3),
                               "corr_enrich_T_minus_R": round(corr_diff, 3)})
    slope_df = pl.DataFrame(slope_rows)
    slope_df.write_csv(out_dir / f"SI_enrichment_slope_topn_{group}.csv")

    # ---- console summary ----
    print(f"\n===== {group.upper()}-COMPONENT: enrichment-targeting vs top-N "
          f"({len(libs_present)} libs) =====", flush=True)
    adv = recovery_adv()
    print(f"{'top-N':>6s} {'slopeT':>8s} {'slopeR':>8s} {'slopeG':>8s} {'T-R slope':>10s} "
          f"{'corr(e,T-R)':>12s} {'recov adv pp':>13s}", flush=True)
    for N in TOPNS:
        sd = slope_df.filter(pl.col("top_n") == N)
        sa = [adv[(lib, N)] for lib in libs_present if (lib, N) in adv]
        print(f"{N:6d} {sd['slope_TACTICS'].mean():8.3f} {sd['slope_RWS'].mean():8.3f} "
              f"{sd['slope_Greedy'].mean():8.3f} {sd['slope_T_minus_R'].mean():10.3f} "
              f"{sd['corr_enrich_T_minus_R'].mean():12.3f} {np.mean(sa) if sa else float('nan'):13.2f}", flush=True)

    # ---- (3) incremental ("marginal") vs core reagents: who does TACTICS over-fund? ----
    # core      = productive already at top-100 (e100 >= 1)
    # marginal  = newly productive by top-250 (e100 == 0, e250 >= 1) -> these carry the
    #             rank-101..250 hits whose recovery is the GROWING part of the advantage.
    inc_rows = []
    for lib in libs_present:
        s = pool.filter(pl.col("library") == lib)
        core = s.filter(pl.col("e100") >= 1)
        marg = s.filter((pl.col("e100") == 0) & (pl.col("e250") >= 1))
        def stats(d):
            if d.height == 0:
                return (float("nan"),) * 4
            dTR = (d["sT"] - d["sR"]).to_numpy()
            dGR = (d["sG"] - d["sR"]).to_numpy()
            return (float(dTR.mean()), float((dTR > 0).mean() * 100), float(dGR.mean()), d.height)
        cT, cFrac, cG, cN = stats(core)
        mT, mFrac, mG, mN = stats(marg)
        inc_rows.append({"library": lib,
                         "core_n": cN, "core_T_minus_R": round(cT, 3), "core_frac_T_gt_R": round(cFrac, 1),
                         "core_G_minus_R": round(cG, 3),
                         "marg_n": mN, "marg_T_minus_R": round(mT, 3), "marg_frac_T_gt_R": round(mFrac, 1),
                         "marg_G_minus_R": round(mG, 3)})
    inc_df = pl.DataFrame(inc_rows)
    inc_df.write_csv(out_dir / f"SI_marginal_core_budget_{group}.csv")
    print(f"\n  marginal vs core (mean Δshare TACTICS−RWS, per-mille; library-averaged):", flush=True)
    print(f"    core reagents (hit by top-100):     {inc_df['core_T_minus_R'].mean():+.3f}  "
          f"(TACTICS>RWS on {inc_df['core_frac_T_gt_R'].mean():.0f}% of reagents)", flush=True)
    print(f"    marginal reagents (added by top-250): {inc_df['marg_T_minus_R'].mean():+.3f}  "
          f"(TACTICS>RWS on {inc_df['marg_frac_T_gt_R'].mean():.0f}% of reagents)", flush=True)

    _figures(pool, bin_df, slope_df, libs_present, group, adv)
    return bin_df, slope_df


def _alignment(pool, libs_present):
    """Enrichment-weighted budget alignment A_m(N) = Σ_r enr_r·share_m,r / Σ_r enr_r:
    the mean enrichment of the reagent a method's evaluation lands on (library-averaged).
    Returns per-N: (aG_m, aG_s, aR_m, aR_s, aT_m, aT_s)."""
    e_cols = {100: "e100", 150: "e150", 250: "e250"}
    out = {}
    for N in TOPNS:
        ecol = e_cols[N]
        aG, aR, aT = [], [], []
        for lib in libs_present:
            s = pool.filter((pl.col("library") == lib) & (pl.col(ecol) >= 1))
            w = s[ecol].to_numpy().astype(float)
            if w.sum() == 0:
                continue
            aG.append(float(np.average(s["sG"].to_numpy(), weights=w)))
            aR.append(float(np.average(s["sR"].to_numpy(), weights=w)))
            aT.append(float(np.average(s["sT"].to_numpy(), weights=w)))
        out[N] = (float(np.mean(aG)), float(np.std(aG, ddof=1)),
                  float(np.mean(aR)), float(np.std(aR, ddof=1)),
                  float(np.mean(aT)), float(np.std(aT, ddof=1)))
    return out


def recovery_adv_pair(m_hi, m_lo):
    """Per-library recovery advantage (pp) of m_hi over m_lo at each top-N."""
    rs = REPO / "outputs" / "full_benchmark_2pct" / "analysis" / "recovery_summary.parquet"
    if not rs.exists():
        return {}
    df = (pl.read_parquet(rs).filter(pl.col("method").is_in([m_hi, m_lo]) & pl.col("top_n").is_in(TOPNS))
          .group_by(["library_id", "method", "top_n"]).agg(pl.col("recovery_frac").mean().alias("rec")))
    out = {}
    for lib in df["library_id"].unique().to_list():
        for n in TOPNS:
            a = df.filter((pl.col("library_id") == lib) & (pl.col("method") == m_hi) & (pl.col("top_n") == n))["rec"]
            b = df.filter((pl.col("library_id") == lib) & (pl.col("method") == m_lo) & (pl.col("top_n") == n))["rec"]
            if len(a) and len(b):
                out[(lib, n)] = (a[0] - b[0]) * 100
    return out


def _figures(pool, bin_df, slope_df, libs_present, group, adv):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    ek = dict(capsize=2.5, capthick=0.9, elinewidth=0.9, ecolor="black")

    # Figure A: binned share bars, one panel per top-N
    fig, axes = plt.subplots(1, len(TOPNS), figsize=(6.0 * len(TOPNS), 5.2), facecolor="white", sharey=True)
    x = np.arange(len(BIN_LABELS)); w = 0.26
    for ax, N in zip(axes, TOPNS):
        d = bin_df.filter(pl.col("top_n") == N)
        present = d["enrichment"].to_list()
        xi = np.array([BIN_LABELS.index(l) for l in present])
        ax.bar(xi - w, d["LegacyRWS_mean"], w, yerr=d["LegacyRWS_sd"], label="Legacy RWS (over-explores)",
               color="#9ecae1", edgecolor="black", linewidth=0.4, error_kw=ek)
        ax.bar(xi, d["Greedy_mean"], w, yerr=d["Greedy_sd"], label="Legacy Greedy (over-exploits)",
               color="#bdbdbd", edgecolor="black", linewidth=0.4, error_kw=ek)
        ax.bar(xi + w, d["TACTICS_mean"], w, yerr=d["TACTICS_sd"], label="TACTICS TT-TS (balances)",
               color="#E66100", edgecolor="black", linewidth=0.4, error_kw=ek)
        ax.set_title(f"top-{N}", fontsize=12, fontweight="bold")
        ax.set_xticks(x); ax.set_xticklabels(BIN_LABELS)
        ax.set_xlabel("Reagent enrichment (# products in top-N)", fontsize=10)
        ax.grid(axis="y", alpha=0.3)
        for sp in ("top", "right"):
            ax.spines[sp].set_visible(False)
    axes[0].set_ylabel("Budget share per reagent (per-mille of component budget)", fontsize=10)
    axes[0].legend(fontsize=8.5, frameon=False)
    fig.suptitle(f"{group.title()}-component libraries: TACTICS adaptively shifts budget toward the more-enriched "
                 f"reagents (16+)\nwhile BOTH legacy strategies under-fund them — RWS over-explores, Greedy over-exploits "
                 f"mean (not enrichment)\n(error bars ±1 SD across {len(libs_present)} libraries)",
                 fontsize=11.5, fontweight="bold")
    fig.tight_layout(rect=(0, 0, 1, 0.89))
    p = REPO / "figures" / "mechanism" / f"budget_enrichment_topn_{group}.png"
    fig.savefig(p, dpi=200); fig.savefig(p.with_suffix(".pdf"))
    print(f"[FIG] {p.relative_to(REPO)}", flush=True)

    # Figure B (main, vs RWS) + Figure B' (SI, vs Greedy): the adaptive mechanism.
    align = _alignment(pool, libs_present)
    _targeting_figure(slope_df, libs_present, group, align,
                      comp_name="RWS", comp_slope_col="slope_RWS", a_idx=(2, 3),
                      adv=recovery_adv_pair(T, R), fname=f"enrichment_targeting_vs_topn_{group}")
    _targeting_figure(slope_df, libs_present, group, align,
                      comp_name="Greedy", comp_slope_col="slope_Greedy", a_idx=(0, 1),
                      adv=recovery_adv_pair(T, G), fname=f"enrichment_targeting_vs_greedy_{group}")
    _recovery_flip_figure()


def _targeting_figure(slope_df, libs_present, group, align, comp_name, comp_slope_col, a_idx, adv, fname):
    """(a) cross-library: TACTICS−<comp> enrichment-targeting slope vs recovery advantage;
    (b) enrichment-weighted alignment, <comp> vs TACTICS. comp = RWS (main) or Greedy (SI)."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    ek = dict(capsize=2.5, capthick=0.9, elinewidth=0.9, ecolor="black")
    comp_color = {"RWS": "#9ecae1", "Greedy": "#bdbdbd"}[comp_name]
    fig, (ax0, ax1) = plt.subplots(1, 2, figsize=(13, 5.4), facecolor="white")

    xs, ys, labs = [], [], []
    for lib in libs_present:
        r = slope_df.filter((pl.col("library") == lib) & (pl.col("top_n") == 250))
        if r.height and (lib, 250) in adv:
            xs.append(r["slope_TACTICS"][0] - r[comp_slope_col][0]); ys.append(adv[(lib, 250)]); labs.append(lib)
    xs, ys = np.array(xs), np.array(ys)
    ax0.scatter(xs, ys, s=70, color="#E66100", edgecolors="black", linewidth=0.5, zorder=3)
    if len(xs) > 2 and xs.std() > 0:
        rr = float(np.corrcoef(xs, ys)[0, 1])
        m, b = np.polyfit(xs, ys, 1); xl = np.array([xs.min(), xs.max()])
        ax0.plot(xl, m * xl + b, color="#E66100", lw=2, zorder=2)
        ax0.text(0.04, 0.95, f"r = {rr:+.2f}  (n={len(xs)} libraries)", transform=ax0.transAxes,
                 va="top", fontsize=11, fontweight="bold")
    for x, y, l in zip(xs, ys, labs):
        ax0.annotate(l.replace("groebke-blackburn-bienayme", "groebke"), (x, y), fontsize=7,
                     xytext=(4, 3), textcoords="offset points", color="#555")
    ax0.set_xlabel(f"Enrichment-targeting strength\n(TACTICS − {comp_name} budget-vs-enrichment slope, top-250)", fontsize=10)
    ax0.set_ylabel(f"TACTICS − {comp_name} recovery advantage (%, top-250)", fontsize=10)
    ax0.set_title("a  Targeting strength predicts the advantage", fontsize=12, fontweight="bold", loc="left")

    x = np.arange(len(TOPNS)); w = 0.36
    aC = [align[N][a_idx[0]] for N in TOPNS]; aCs = [align[N][a_idx[1]] for N in TOPNS]
    aT = [align[N][4] for N in TOPNS]; aTs = [align[N][5] for N in TOPNS]
    ax1.bar(x - w / 2, aC, w, yerr=aCs, label=f"Legacy {comp_name}", color=comp_color,
            edgecolor="black", linewidth=0.4, error_kw=ek)
    ax1.bar(x + w / 2, aT, w, yerr=aTs, label="TACTICS TT-TS", color="#E66100",
            edgecolor="black", linewidth=0.4, error_kw=ek)
    for xi, N in zip(x, TOPNS):
        ax1.text(xi, max(aC[xi], aT[xi]) + 3, f"+{align[N][4] - align[N][a_idx[0]]:.0f}",
                 ha="center", fontsize=9, fontweight="bold", color="#E66100")
    ax1.set_xticks(x); ax1.set_xticklabels([f"top-{N}" for N in TOPNS])
    ax1.set_ylabel("Mean enrichment of the reagent\nthe budget lands on (Σ enr·share / Σ enr)", fontsize=10)
    ax1.set_title(f"b  TACTICS budget lands on richer reagents than {comp_name}", fontsize=12, fontweight="bold", loc="left")
    ax1.legend(fontsize=9, frameon=False)
    for ax in (ax0, ax1):
        ax.grid(alpha=0.3)
        for sp in ("top", "right"):
            ax.spines[sp].set_visible(False)
    fig.suptitle(f"{group.title()}-component: TACTICS out-targets Legacy {comp_name} on reagent enrichment — "
                 f"and where it does so more, it wins more", fontsize=11.5, fontweight="bold")
    fig.tight_layout(rect=(0, 0, 1, 0.93))
    p = REPO / "figures" / "mechanism" / f"{fname}.png"
    fig.savefig(p, dpi=200); fig.savefig(p.with_suffix(".pdf"))
    print(f"[FIG] {p.relative_to(REPO)}", flush=True)


def _recovery_flip_figure():
    """The adaptive headline: the explore/exploit ranking of the two legacy strategies
    FLIPS between 2- and 3-component libraries (Greedy>RWS at wide top-N on 2-comp;
    Greedy<RWS on 3-comp), yet TACTICS wins in both — it adapts the balance."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    rs_path = REPO / "outputs" / "full_benchmark_2pct" / "analysis" / "recovery_summary.parquet"
    if not rs_path.exists():
        return
    grid = [25, 50, 75, 100, 125, 150, 175, 200, 225, 250]
    df = pl.read_parquet(rs_path).filter(pl.col("method").is_in([G, R, T]) & pl.col("top_n").is_in(grid))
    fig, axes = plt.subplots(1, 2, figsize=(13, 5.2), facecolor="white")
    styles = [(G, "Legacy Greedy (exploit)", "#bdbdbd", "s", "--"),
              (R, "Legacy RWS (explore)", "#9ecae1", "^", "--"),
              (T, "TACTICS TT-TS (adaptive)", "#E66100", "o", "-")]
    for ax, libs, name in [(axes[0], TWO, "Two-component"), (axes[1], THREE, "Three-component")]:
        sub = df.filter(pl.col("library_id").is_in(libs))
        for m, lab, col, mk, ls in styles:
            ys = [sub.filter((pl.col("method") == m) & (pl.col("top_n") == n))["recovery_frac"].mean() * 100
                  for n in grid]
            ax.plot(grid, ys, marker=mk, ls=ls, color=col, lw=2, ms=5, label=lab)
        ax.set_title(f"{name} ({len(libs)} libraries)", fontsize=12, fontweight="bold")
        ax.set_xlabel("top-N", fontsize=11); ax.grid(alpha=0.3)
        for sp in ("top", "right"):
            ax.spines[sp].set_visible(False)
    axes[0].set_ylabel("Top-compound recovery (%)", fontsize=11)
    axes[0].legend(fontsize=9, frameon=False, loc="upper right")
    fig.suptitle("Adaptive balance: pure exploitation (Greedy) beats exploration (RWS) on two-component libraries "
                 "but LOSES on three-component;\nTACTICS wins in both regimes by adapting the explore/exploit balance",
                 fontsize=11.5, fontweight="bold")
    fig.tight_layout(rect=(0, 0, 1, 0.92))
    p = REPO / "figures" / "mechanism" / "recovery_explore_exploit_flip.png"
    fig.savefig(p, dpi=200); fig.savefig(p.with_suffix(".pdf"))
    print(f"[FIG] {p.relative_to(REPO)}", flush=True)


def demo_panelF(pool: pl.DataFrame, lib: str, query: str):
    """Single-query Panel-F-style scatter at top-100/150/250 (rows) × component (cols):
    x = reagent enrichment (# products in top-N), y = mean evals/replicate, with
    least-squares fits and Pearson r for Legacy RWS vs TACTICS. The literal 'same plot
    at top-100/150' the §3.6 Panel F shows only at top-250."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    qn = int(query.split("_")[1])
    s = pool.filter((pl.col("library") == lib) & (pl.col("qn") == qn))
    if s.height == 0:
        print(f"  demo: {lib}/{query} not in cache", flush=True); return
    n_comp = int(s["ncomp"][0])
    e_cols = {100: "e100", 150: "e150", 250: "e250"}
    fig, axes = plt.subplots(len(TOPNS), n_comp, figsize=(5.2 * n_comp, 4.4 * len(TOPNS)),
                             facecolor="white", squeeze=False)
    for ri, N in enumerate(TOPNS):
        ecol = e_cols[N]
        sN = s.filter(pl.col(ecol) >= 1)
        for ci in range(n_comp):
            ax = axes[ri][ci]; ax.set_facecolor("white")
            sc = sN.filter(pl.col("comp") == ci)
            x = sc[ecol].to_numpy().astype(float)
            for col_ev, color, lab in [("evR", "#8c8c8c", "Legacy RWS"), ("evT", "#E66100", "TACTICS")]:
                y = sc[col_ev].to_numpy().astype(float)
                ax.scatter(x, y, c=color, s=34, alpha=0.7, edgecolors="none", label=lab, zorder=3)
                if len(x) > 2 and x.std() > 0:
                    r = float(np.corrcoef(x, y)[0, 1])
                    m, b = np.polyfit(x, y, 1); xs = np.array([x.min(), x.max()])
                    ax.plot(xs, m * xs + b, color=color, lw=2, zorder=4)
                    ax.text(0.03, 0.97 - (0.07 if lab == "TACTICS" else 0.0),
                            f"{lab}: r={r:+.2f}, slope={m:.1f}", transform=ax.transAxes,
                            va="top", color=color, fontsize=9, fontweight="bold")
            if ci == 0:
                ax.set_ylabel(f"top-{N}\nmean evals / replicate", fontsize=10)
            if ri == 0:
                ax.set_title(f"Component {ci + 1}", fontweight="bold")
            if ri == len(TOPNS) - 1:
                ax.set_xlabel("Reagent enrichment (# products in top-N)", fontsize=10)
            ax.grid(alpha=0.3, color="grey"); ax.legend(loc="lower right", fontsize=8)
    fig.suptitle(f"Panel F (3-comp demonstrator) — {lib} / {query}: reagent enrichment vs sampling budget\n"
                 f"TACTICS concentrates budget on the enriched component's high-enrichment reagents "
                 f"(steeper slope on the enriched component) at every top-N", fontweight="bold", fontsize=12)
    fig.tight_layout(rect=(0, 0, 1, 0.95))
    p = REPO / "figures" / "mechanism" / f"panelF_topn_{lib}_{query}.png"
    fig.savefig(p, dpi=200); fig.savefig(p.with_suffix(".pdf"))
    print(f"[FIG] {p.relative_to(REPO)}", flush=True)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--benchmark", type=Path, default=None,
                    help="Benchmark dir with search/<lib>/<lib>.parquet (needed to build the cache)")
    ap.add_argument("--cache", type=Path,
                    default=REPO / "outputs" / "full_benchmark_2pct" / "analysis" / "budget_enrichment_topn_pool.parquet")
    ap.add_argument("--group", choices=["two", "three", "both"], default="three")
    ap.add_argument("--refresh", action="store_true")
    ap.add_argument("--demo-lib", default="mannich", help="single-query Panel-F demonstrator library")
    ap.add_argument("--demo-query", default="query_008", help="single-query Panel-F demonstrator query")
    args = ap.parse_args()

    want = {"two": TWO, "three": THREE, "both": TWO + THREE}[args.group]

    if args.cache.exists() and not args.refresh:
        pool = pl.read_parquet(args.cache)
        have = set(pool["library"].unique().to_list())
        missing = [l for l in want if l not in have]
        if missing and args.benchmark:
            print(f"cache missing {missing}; extending from logs", flush=True)
            pool = pl.concat([pool, build_pool(args.benchmark, missing)])
            pool.write_parquet(args.cache)
        elif missing:
            raise SystemExit(f"cache lacks {missing} and no --benchmark given to build them.")
        else:
            print(f"loaded cache: {pool.height} rows, libs={sorted(have)}", flush=True)
    elif args.benchmark:
        pool = build_pool(args.benchmark, want)
        args.cache.parent.mkdir(parents=True, exist_ok=True)
        pool.write_parquet(args.cache)
        print(f"cached pool -> {args.cache.relative_to(REPO)} ({pool.height} rows)", flush=True)
    else:
        raise SystemExit("No cache and no --benchmark. Mount the hpc3 logs and pass "
                         "--benchmark ~/hpc3/TACTICS/outputs/full_benchmark_ema_cats")

    groups = [("two", TWO), ("three", THREE)] if args.group == "both" else [(args.group, want)]
    for gname, glibs in groups:
        if set(glibs) <= set(pool["library"].unique().to_list()):
            analyze(pool, glibs, gname)

    if args.demo_lib in pool["library"].unique().to_list():
        demo_panelF(pool, args.demo_lib, args.demo_query)


if __name__ == "__main__":
    main()
