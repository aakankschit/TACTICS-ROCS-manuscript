"""Pairing test (2-component): does TACTICS's recovery edge over Greedy concentrate on
ASYMMETRIC top-250 pairs — a high-mean reagent paired with a moderate/low-mean one that
Greedy's both-components exploitation would skip?

Recovery of a top-250 product == a method evaluated it (evaluated ⇒ ranks in the method's
own top-250). Recovery prob = replicates that evaluated it / nrep. We bin each top-250
compound by its WEAKER-partner mean-score percentile (min over the pair's two reagents,
ranked within their component) and report recovery rate per bin, per method. On 2-comp the
budget is matched (Greedy≈TACTICS), so a TACTICS−Greedy gap concentrated at low weaker-
partner percentile isolates the pairing effect. Streams the hpc3 search logs once.

Output: outputs/full_benchmark_2pct/analysis/pairing_recovery_by_asymmetry_2comp.csv
"""
from __future__ import annotations
import os
os.environ.setdefault("POLARS_MAX_THREADS", "6")  # gentler on the flaky hpc3 mount
import numpy as np, polars as pl
from scipy import stats
from pathlib import Path

REPO = Path(__file__).resolve().parent.parent
HP = Path(os.path.expanduser("~/hpc3/TACTICS/outputs/full_benchmark_ema_cats"))
ANALYSIS = REPO / "outputs" / "full_benchmark_2pct" / "analysis"
TWO = ['rxn101', 'rxn102a', 'rxn108b', 'rxn111b', 'rxn114b',
       'rxn203', 'rxn205', 'rxn206', 'rxn207', 'rxn208']
G = "Legacy Standard-Greedy"; R = "Legacy Enhanced-RWS"; T = "TACTICS Enhanced-TT-TS (GMIC)"
SHORT = {G: "Greedy", R: "RWS", T: "TACTICS"}
TOPN = 250
BINS = [(0, 50), (50, 75), (75, 90), (90, 101)]; BL = ["<50", "50-75", "75-90", "90-100"]


def wbin(p):
    for (lo, hi), l in zip(BINS, BL):
        if lo <= p < hi:
            return l
    return None


def top250_table(lib):
    """(qn, Name, wbin) for every top-250 product; weaker-partner percentile = min over the
    pair's two reagents of their within-component marginal-mean-score percentile."""
    sc = pl.read_parquet(REPO / f"data/scores/{lib}.parquet")
    names = sc["Name"].to_list()
    splits = np.array([nm.split("_") for nm in names]).astype(np.int64)
    ncomp = splits.shape[1]
    qcols = sorted(c for c in sc.columns if c.startswith("query_"))
    invs, Rs = [], []
    for c in range(ncomp):
        _, inv = np.unique(splits[:, c], return_inverse=True); invs.append(inv); Rs.append(int(inv.max() + 1))
    rows = []
    for q in qcols:
        qn = int(q.split("_")[1]); v = sc[q].to_numpy().astype(float)
        vv = np.where(np.isnan(v), -np.inf, v); top = np.argpartition(-vv, TOPN)[:TOPN]
        pcts = []
        for c in range(ncomp):
            inv = invs[c]; Rc = Rs[c]
            cnt = np.bincount(inv, minlength=Rc).astype(float)
            mean_sc = np.where(cnt > 0, np.bincount(inv, weights=v, minlength=Rc) / np.maximum(cnt, 1), np.nan)
            ok = ~np.isnan(mean_sc); p = np.full(Rc, np.nan); p[ok] = stats.rankdata(mean_sc[ok]) / ok.sum() * 100
            pcts.append(p[inv[top]])
        weaker = np.nanmin(np.stack(pcts, axis=1), axis=1)
        for k, idx in enumerate(top):
            rows.append((qn, names[idx], wbin(float(weaker[k]))))
    return pl.DataFrame(rows, schema=["qn", "Name", "wbin"], orient="row")


def recovery_rows(lib):
    t = top250_table(lib)
    lf = (pl.scan_parquet(str(HP / "search" / lib / f"{lib}.parquet"))
          .filter((pl.col("phase") == "search") & pl.col("method").is_in([G, R, T]))
          .with_columns(pl.col("query_id").str.extract(r"(\d+)").cast(pl.Int64).alias("qn")))
    nrep = lf.select(pl.col("replicate").n_unique()).collect(engine="streaming").item()
    # distinct replicates that evaluated each (qn, method, Name)
    g = (lf.group_by(["qn", "method", "Name"]).agg(pl.col("replicate").n_unique().alias("k"))
           .collect(engine="streaming"))
    out = []
    for m in (G, R, T):
        gm = g.filter(pl.col("method") == m).select(["qn", "Name", "k"])
        j = t.join(gm, on=["qn", "Name"], how="left").with_columns(
            (pl.col("k").fill_null(0) / nrep).alias("rec"))
        agg = j.group_by("wbin").agg(pl.col("rec").mean().alias("recrate"))
        for row in agg.iter_rows(named=True):
            out.append({"library": lib, "method": SHORT[m], "wbin": row["wbin"], "recrate": row["recrate"] * 100})
    print(f"  {lib} done (nrep={nrep})", flush=True)
    return out


def _summary(df):
    got = sorted(df["library"].unique().to_list())
    print(f"\nrecovery rate (%) by weaker-partner percentile ({len(got)} libs: {got}):", flush=True)
    print(f"{'wbin':>8} {'Greedy':>8} {'RWS':>8} {'TACTICS':>8} {'TAC-Grdy':>9}", flush=True)
    for b in BL:
        sub = df.filter(pl.col("wbin") == b)
        d = {m: float(sub.filter(pl.col("method") == m)["recrate"].mean()) for m in ("Greedy", "RWS", "TACTICS")}
        print(f"{b:>8} {d['Greedy']:8.1f} {d['RWS']:8.1f} {d['TACTICS']:8.1f} {d['TACTICS']-d['Greedy']:+9.1f}", flush=True)


def render_figure():
    """Render figures/mechanism/pairing_by_asymmetry.png from the CSV cache (no hpc3, no data/scores)."""
    csv = ANALYSIS / "pairing_recovery_by_asymmetry_2comp.csv"
    if not csv.exists():
        print("  [skip figure] cache missing — run the stream first", flush=True); return
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
    figdir = REPO / "figures" / "mechanism"; figdir.mkdir(parents=True, exist_ok=True)
    piv = (pl.read_csv(csv)
           .pivot(values="recrate", index=["library", "wbin"], on="method")
           .with_columns([(pl.col("TACTICS") - pl.col("Greedy")).alias("dG"),
                          (pl.col("TACTICS") - pl.col("RWS")).alias("dR")]))
    x = np.arange(len(BL)); w = 0.38
    ek = dict(capsize=3, capthick=1.0, elinewidth=1.0, ecolor="black")
    fig, ax = plt.subplots(figsize=(9, 5.6), facecolor="white")
    ax.axhline(0, color="black", lw=1.0, zorder=1)
    for col, color, lab, off in [("dG", "#76B7B2", "TACTICS TT-TS − Legacy Greedy", -w / 2),
                                  ("dR", "#B07AA1", "TACTICS TT-TS − Legacy RWS", +w / 2)]:
        m = np.array([float(piv.filter(pl.col("wbin") == b)[col].mean()) for b in BL])
        s = np.array([float(piv.filter(pl.col("wbin") == b)[col].std(ddof=1)) for b in BL])
        ax.bar(x + off, m, w, yerr=s, color=color, edgecolor="black", lw=0.4, error_kw=ek, label=lab, zorder=2)
    ax.set_xticks(x); ax.set_xticklabels(BL)
    ax.set_xlabel("Weaker-partner mean-score percentile of the top-250 compound\n(min over the pair's two reagents)", fontsize=11)
    ax.set_ylabel("Δ recovery rate: TACTICS − legacy method (%)", fontsize=11)
    ax.set_title("TACTICS's edge over Greedy is the asymmetric pairs — the gap collapses to ~0\n"
                 "on high×high pairs Greedy already builds (10 two-component libraries, ±1 SD)",
                 fontsize=11, fontweight="bold")
    ax.legend(fontsize=10, frameon=False, loc="upper right"); ax.grid(axis="y", alpha=0.3)
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)
    fig.tight_layout()
    fig.savefig(figdir / "pairing_by_asymmetry.png", dpi=200); fig.savefig(figdir / "pairing_by_asymmetry.pdf")
    print(f"[FIG] {figdir/'pairing_by_asymmetry.png'}", flush=True)


if __name__ == "__main__":
    import sys
    ANALYSIS.mkdir(parents=True, exist_ok=True)
    if "--figure-only" in sys.argv:          # re-render the figure from the CSV cache (no hpc3)
        render_figure(); raise SystemExit
    out_csv = ANALYSIS / "pairing_recovery_by_asymmetry_2comp.csv"
    rows, done = [], set()
    if out_csv.exists():                       # resume: keep libraries already computed
        prev = pl.read_csv(out_csv); rows = prev.to_dicts(); done = set(prev["library"].unique().to_list())
        print(f"resuming; already saved: {sorted(done)}", flush=True)
    for lib in TWO:
        if lib in done:
            continue
        for attempt in range(3):               # retry transient mount hiccups
            try:
                rows += recovery_rows(lib)
                pl.DataFrame(rows).write_csv(out_csv)          # <-- save after EVERY library
                _summary(pl.DataFrame(rows))                    # running table so far
                break
            except Exception as e:
                print(f"  {lib} attempt {attempt+1} failed: {type(e).__name__}: {str(e)[:90]}", flush=True)
        else:
            print(f"  {lib} SKIPPED after 3 attempts (mount likely down)", flush=True)
    print(f"\n[DATA] {out_csv}", flush=True)
    _summary(pl.read_csv(out_csv))
    render_figure()
