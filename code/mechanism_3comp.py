"""Offline generator for the three-component mechanism figures (§3.6.2).

Writes two small per-library caches consumed by the SAR notebook
(code/manuscript_sar_plots_ROCS.py), so the notebook renders fast and offline:

  mech3_arity_structure.csv  — per (arity, library, tier): the mean-score percentile of
      the reagents carrying that enrichment tier's top compounds, and the % of the query
      top-250 those reagents carry; plus reagents/component. From local data/scores only.
      Shows (a) mean is a *softer* discriminator on 3-comp and (b) 3-comp value is
      concentrated on the most-enriched reagents.

  mech3_budget_tier.csv      — per (3-comp library, tier incl. "0"=non-productive):
      % of each method's evaluation budget spent on that tier, and the % of the query
      top-250 value living there. Derived from budget_enrichment_topn_pool.parquet, which
      is byte-exact vs the hpc3 search logs (verified mannich: pearson=1.0, max|Δ|=0).

Run:  python code/mechanism_3comp.py
"""
from __future__ import annotations
import numpy as np
import polars as pl
from scipy import stats
from pathlib import Path

REPO = Path(__file__).resolve().parent.parent
ANALYSIS = REPO / "outputs" / "full_benchmark_2pct" / "analysis"
TWO = ['rxn101', 'rxn102a', 'rxn108b', 'rxn111b', 'rxn114b',
       'rxn203', 'rxn205', 'rxn206', 'rxn207', 'rxn208']
THREE = ['mannich', 'poparov', 'betti', 'passerini', 'amide-suzuki',
         'niementowski', 'petasis', 'groebke-blackburn-bienayme', 'orru', 'dobener']
G = "Legacy Standard-Greedy"; R = "Legacy Enhanced-RWS"; T = "TACTICS Enhanced-TT-TS (GMIC)"
TOPN = 250
BINS = [(1, 1), (2, 3), (4, 7), (8, 15), (16, 10 ** 9)]
BL = ["1", "2-3", "4-7", "8-15", "16+"]


def tier_of(e):
    for (lo, hi), l in zip(BINS, BL):
        if lo <= e <= hi:
            return l
    return None


# ---------------- (1) arity structure from data/scores ----------------
def structure_rows(arity, libs):
    rows = []
    for lib in libs:
        sc = pl.read_parquet(REPO / f"data/scores/{lib}.parquet")
        splits = np.array([nm.split("_") for nm in sc["Name"].to_list()]).astype(np.int64)
        ncomp = splits.shape[1]
        qcols = sorted(c for c in sc.columns if c.startswith("query_"))
        invs, Rs = [], []
        for c in range(ncomp):
            _, inv = np.unique(splits[:, c], return_inverse=True)
            invs.append(inv); Rs.append(int(inv.max() + 1))
        pt = {l: [] for l in BL}; ms = {l: [] for l in BL}
        for q in qcols:
            v = sc[q].to_numpy().astype(float); vv = np.where(np.isnan(v), -np.inf, v)
            top = np.argpartition(-vv, TOPN)[:TOPN]
            for c in range(ncomp):
                inv = invs[c]; Rc = Rs[c]
                cnt = np.bincount(inv, minlength=Rc).astype(float)
                mean_sc = np.where(cnt > 0, np.bincount(inv, weights=v, minlength=Rc) / np.maximum(cnt, 1), np.nan)
                enr = np.bincount(inv[top], minlength=Rc).astype(float)
                ok = ~np.isnan(mean_sc)
                pctl = np.full(Rc, np.nan); pctl[ok] = stats.rankdata(mean_sc[ok]) / ok.sum() * 100
                for l, (lo, hi) in zip(BL, BINS):
                    sel = (enr >= lo) & (enr <= hi) & ok
                    ms[l].append(float(enr[sel].sum() / TOPN * 100))
                    if sel.sum() > 0:
                        pt[l].append(float(np.average(pctl[sel], weights=enr[sel])))
        for l in BL:
            rows.append({"arity": arity, "library": lib, "tier": l, "reagents_per_comp": float(np.mean(Rs)),
                         "mean_pctl": float(np.mean(pt[l])) if pt[l] else float("nan"),
                         "mass_pct": float(np.mean(ms[l]))})
        print(f"  structure {lib} done", flush=True)
    return rows


# ---------------- (2) budget-by-tier from the pool cache ----------------
def budget_rows():
    cache = pl.read_parquet(ANALYSIS / "budget_enrichment_topn_pool.parquet")
    cache = (cache.filter(pl.col("library").is_in(THREE))
                  .with_columns(pl.col("e250").map_elements(tier_of, return_dtype=pl.Utf8).alias("tier")))
    # per (library, qn, comp, tier): summed per-mille budget share + summed enrichment
    g = cache.group_by(["library", "qn", "comp", "tier"]).agg([
        pl.col("sG").sum(), pl.col("sR").sum(), pl.col("sT").sum(), pl.col("e250").sum().alias("val")])
    idx = ["library", "qn", "comp"]
    pv = {c: g.pivot(values=c, index=idx, on="tier").fill_null(0) for c in ("sG", "sR", "sT", "val")}
    rows = []
    for lib in THREE:
        rec = {}
        prod = {m: 0.0 for m in ("G", "R", "T")}
        for l in BL:
            bG = float(pv["sG"].filter(pl.col("library") == lib)[l].mean()) / 10   # per-mille/10 = %
            bR = float(pv["sR"].filter(pl.col("library") == lib)[l].mean()) / 10
            bT = float(pv["sT"].filter(pl.col("library") == lib)[l].mean()) / 10
            vp = float(pv["val"].filter(pl.col("library") == lib)[l].mean()) / TOPN * 100
            rows.append({"library": lib, "tier": l, "budget_G": bG, "budget_R": bR, "budget_T": bT, "value_pct": vp})
            prod["G"] += bG; prod["R"] += bR; prod["T"] += bT
        # tier 0 = non-productive reagents (100 - productive); value there is 0 by definition
        rows.append({"library": lib, "tier": "0", "budget_G": 100 - prod["G"], "budget_R": 100 - prod["R"],
                     "budget_T": 100 - prod["T"], "value_pct": 0.0})
        print(f"  budget {lib} done", flush=True)
    return rows


# ---------------- (3) render the two manuscript figures ----------------
def render_figures():
    """Render the arity-structure and budget-reallocation figures to figures/mechanism/
    from the CSV caches (fast; no data/scores or hpc3 needed)."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    figdir = REPO / "figures" / "mechanism"; figdir.mkdir(parents=True, exist_ok=True)

    # --- arity structure ---
    S = pl.read_csv(ANALYSIS / "mech3_arity_structure.csv")
    # Arity colours OUTSIDE the method palette (Greedy #76B7B2 / RWS #B07AA1 /
    # TT-TS #E45756 / T-RWS #4C78A8) so 2-comp/3-comp are never read as methods.
    C = {"2-comp": "#F28E2B", "3-comp": "#8E44AD"}

    def _ag(a, col):
        d = S.filter(pl.col("arity") == a)
        m = [float(d.filter(pl.col("tier") == t)[col].mean()) for t in BL]
        s = [float(d.filter(pl.col("tier") == t)[col].std(ddof=1)) for t in BL]
        return np.array(m), np.array(s)

    Rof = {"2-comp": 1000, "3-comp": 100}   # canonical per-component reagent counts (the CSV's scored-subset count undercounts)
    x = np.arange(len(BL))
    fig, (axA, axB) = plt.subplots(2, 1, figsize=(8.5, 9.4), sharex=True, facecolor="white")
    for a in ("2-comp", "3-comp"):
        m, s = _ag(a, "mean_pctl")
        axA.errorbar(x, m, yerr=s, marker="o", lw=2.4, ms=8, capsize=3, color=C[a],
                     label=f"{a} ({Rof[a]} reagents/comp)")
    axA.set_xticks(x); axA.tick_params(labelbottom=False, labelsize=12); axA.axhline(50, color="grey", ls=":", lw=1); axA.set_ylim(45, 102)
    axA.set_ylabel("Mean-score percentile of the reagents\ncarrying that tier's top compounds", fontsize=12)
    axA.set_title("a  Mean is a softer signal on 3-component libraries", fontsize=14, fontweight="bold", loc="left")
    axA.legend(fontsize=11.5, frameon=False); axA.grid(alpha=0.3)
    w = 0.38
    for i, a in enumerate(("2-comp", "3-comp")):
        m, s = _ag(a, "mass_pct")
        axB.bar(x + (i - 0.5) * w, m, w, yerr=s, capsize=3, color=C[a], edgecolor="black", lw=0.4, label=a)
    axB.set_xticks(x); axB.set_xticklabels(BL, fontsize=12); axB.tick_params(labelsize=12)
    axB.set_xlabel("Reagent enrichment tier (# products in top-250)", fontsize=12.5)
    axB.set_ylabel("% of the query's top-250 compounds\ncarried by reagents in that tier", fontsize=12)
    axB.set_title("b  Value sits on a few enriched reagents", fontsize=14, fontweight="bold", loc="left")
    axB.legend(fontsize=11.5, frameon=False); axB.grid(axis="y", alpha=0.3)
    for ax in (axA, axB):
        for sp in ("top", "right"):
            ax.spines[sp].set_visible(False)
    fig.suptitle("Reagent enrichment and mean score by library type",
                 fontsize=15, fontweight="bold")
    fig.tight_layout(rect=(0, 0, 1, 0.96))
    fig.savefig(figdir / "mech3_arity_structure.png", dpi=200); fig.savefig(figdir / "mech3_arity_structure.pdf")
    print(f"[FIG] {figdir/'mech3_arity_structure.png'}")

    # --- budget reallocation (TACTICS TT-TS − legacy, per tier) ---
    B = pl.read_csv(ANALYSIS / "mech3_budget_tier.csv")
    TI = ["0", "1", "2-3", "4-7", "8-15", "16+"]; LAB = ["0\n(none)", "1", "2-3", "4-7", "8-15", "16+"]

    def _delta(lo):
        m, s = [], []
        for t in TI:
            v = (B.filter(pl.col("tier") == t)["budget_T"] - B.filter(pl.col("tier") == t)[f"budget_{lo}"]).to_numpy()
            m.append(float(np.mean(v))); s.append(float(np.std(v, ddof=1)))
        return np.array(m), np.array(s)

    dRm, dRs = _delta("R"); dGm, dGs = _delta("G")
    x = np.arange(len(TI)); w = 0.38; ek = dict(capsize=3, capthick=1.0, elinewidth=1.0, ecolor="black")
    fig2, ax = plt.subplots(figsize=(10.5, 5.6), facecolor="white")
    ax.bar(x - w / 2, dRm, w, yerr=dRs, color="#B07AA1", edgecolor="black", lw=0.4, error_kw=ek,
           label="TACTICS (TT-TS) − Legacy RWS")
    ax.bar(x + w / 2, dGm, w, yerr=dGs, color="#76B7B2", edgecolor="black", lw=0.4, error_kw=ek,
           label="TACTICS (TT-TS) − Legacy Greedy")
    ax.axhline(0, color="black", lw=0.9)
    ax.annotate("57% of the top-250\nvalue lives here", (x[-1], dRm[-1]), xytext=(-4, 14),
                textcoords="offset points", ha="center", fontsize=8.5, fontweight="bold", color="#333")
    ax.set_xticks(x); ax.set_xticklabels(LAB)
    ax.set_xlabel("Reagent enrichment tier (# products in the query top-250)", fontsize=11)
    ax.set_ylabel("Δ budget vs legacy method\n(% of evaluation budget)", fontsize=11)
    ax.set_title("Three-component: TACTICS reallocates budget from low-value reagents onto the enriched ones",
                 fontsize=12, fontweight="bold")
    ax.legend(fontsize=10, frameon=False); ax.grid(axis="y", alpha=0.3)
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)
    fig2.tight_layout()
    fig2.savefig(figdir / "mech3_budget_reallocation.png", dpi=200); fig2.savefig(figdir / "mech3_budget_reallocation.pdf")
    print(f"[FIG] {figdir/'mech3_budget_reallocation.png'}")


def render_combined_budget():
    """Combined 2-comp | 3-comp budget-delta figure (TACTICS TT-TS − each legacy method per tier).
    Needs mech2_budget_tier.csv (mechanism_2comp_budget.py) + mech3_budget_tier.csv."""
    p2 = ANALYSIS / "mech2_budget_tier.csv"; p3 = ANALYSIS / "mech3_budget_tier.csv"
    if not (p2.exists() and p3.exists()):
        print("  [skip combined budget] need mech2_budget_tier.csv + mech3_budget_tier.csv", flush=True); return
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
    figdir = REPO / "figures" / "mechanism"; figdir.mkdir(parents=True, exist_ok=True)
    TI = ["0", "1", "2-3", "4-7", "8-15", "16+"]; LAB = ["0\n(none)", "1", "2-3", "4-7", "8-15", "16+"]

    def deltas(csv):
        B = pl.read_csv(csv); out = {}
        for lo in ("R", "G"):
            m, s = [], []
            for t in TI:
                v = (B.filter(pl.col("tier") == t)["budget_T"] - B.filter(pl.col("tier") == t)[f"budget_{lo}"]).to_numpy()
                m.append(float(np.mean(v))); s.append(float(np.std(v, ddof=1)))
            out[lo] = (np.array(m), np.array(s))
        return out

    d2, d3 = deltas(p2), deltas(p3)
    x = np.arange(len(TI)); w = 0.38; ek = dict(capsize=3, capthick=1.0, elinewidth=1.0, ecolor="black")
    fig, axes = plt.subplots(1, 2, figsize=(15, 5.6), facecolor="white", sharey=True)
    for ax, d, name in [(axes[0], d2, "Two-component"), (axes[1], d3, "Three-component")]:
        ax.bar(x - w / 2, d["R"][0], w, yerr=d["R"][1], color="#B07AA1", edgecolor="black", lw=0.4,
               error_kw=ek, label="TACTICS (TT-TS) − Legacy RWS")
        ax.bar(x + w / 2, d["G"][0], w, yerr=d["G"][1], color="#76B7B2", edgecolor="black", lw=0.4,
               error_kw=ek, label="TACTICS (TT-TS) − Legacy Greedy")
        ax.axhline(0, color="black", lw=0.9)
        ax.set_xticks(x); ax.set_xticklabels(LAB)
        ax.set_xlabel("Reagent enrichment tier (# products in query top-250)", fontsize=11)
        ax.set_title(name, fontsize=12, fontweight="bold")
        ax.grid(axis="y", alpha=0.3)
        for sp in ("top", "right"):
            ax.spines[sp].set_visible(False)
    axes[0].set_ylabel("Δ budget vs legacy method\n(% of evaluation budget)", fontsize=11)
    axes[0].legend(fontsize=9.5, frameon=False)
    fig.suptitle("TACTICS out-funds blind RWS at the enriched reagents on both arities — and out-funds mean-chasing Greedy only on 3-component, where the mean signal is too soft for Greedy to find them",
                 fontsize=11, fontweight="bold")
    fig.tight_layout(rect=(0, 0, 1, 0.95))
    fig.savefig(figdir / "mech_budget_delta_combined.png", dpi=200); fig.savefig(figdir / "mech_budget_delta_combined.pdf")
    print(f"[FIG] {figdir/'mech_budget_delta_combined.png'}", flush=True)

    # split single-panel figures (§3.6.1 two-component / §3.6.2 three-component)
    for d, arity, stem in [(d2, "Two-component", "mech_budget_delta_2comp"),
                           (d3, "Three-component", "mech_budget_delta_3comp")]:
        f1, a1 = plt.subplots(figsize=(8.2, 5.2), facecolor="white")
        a1.bar(x - w / 2, d["R"][0], w, yerr=d["R"][1], color="#B07AA1", edgecolor="black", lw=0.4,
               error_kw=ek, label="TACTICS (TT-TS) − Legacy RWS")
        a1.bar(x + w / 2, d["G"][0], w, yerr=d["G"][1], color="#76B7B2", edgecolor="black", lw=0.4,
               error_kw=ek, label="TACTICS (TT-TS) − Legacy Greedy")
        a1.axhline(0, color="black", lw=0.9)
        a1.set_xticks(x); a1.set_xticklabels(LAB)
        a1.set_xlabel("Reagent enrichment tier\n(number of top-250 products, across all queries and libraries)", fontsize=11)
        a1.set_ylabel("Δ budget vs legacy method\n(% of evaluation budget)", fontsize=11)
        a1.set_title(f"{arity} libraries: TACTICS − legacy budget by enrichment tier",
                     fontsize=11.5, fontweight="bold")
        a1.grid(axis="y", alpha=0.3)
        for sp in ("top", "right"):
            a1.spines[sp].set_visible(False)
        a1.legend(fontsize=9.5, frameon=False)
        f1.tight_layout()
        f1.savefig(figdir / f"{stem}.png", dpi=200); f1.savefig(figdir / f"{stem}.pdf")
        print(f"[FIG] {figdir/(stem + '.png')}", flush=True)


if __name__ == "__main__":
    import sys
    ANALYSIS.mkdir(parents=True, exist_ok=True)
    if "--figures-only" in sys.argv:   # re-render from existing CSV caches (fast)
        render_figures(); render_combined_budget(); raise SystemExit
    print("[1/3] arity structure from data/scores ...")
    srows = structure_rows("2-comp", TWO) + structure_rows("3-comp", THREE)
    pl.DataFrame(srows).write_csv(ANALYSIS / "mech3_arity_structure.csv")
    print(f"[FIG-DATA] {ANALYSIS/'mech3_arity_structure.csv'}")
    print("[2/3] budget-by-tier from pool cache ...")
    pl.DataFrame(budget_rows()).write_csv(ANALYSIS / "mech3_budget_tier.csv")
    print(f"[FIG-DATA] {ANALYSIS/'mech3_budget_tier.csv'}")
    print("[3/3] rendering manuscript figures ...")
    render_figures()
    render_combined_budget()
