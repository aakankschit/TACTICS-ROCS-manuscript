"""Regenerate the §3.4 diversity-vs-recovery figures (Zhao 2025 Fig 5 extended) at
a configurable recovery window. TOPN = 250 (paper-wide window: matches §3.3's
chained decomposition, the §3.6 mechanism figures, and the per-library SI). The
top-100 window used previously was only a Zhao-comparison crutch; a wider top-N
is the natural window for the ROCS narrative.

Standalone port of the "Section 2 — Diversity vs Recovery" cells of
`manuscript_plots_ROCS.py`, so the figures are reproducible without the marimo
notebook (which emitted them via interactive mo.download). Same aggregation:

  diversity_q  = # unique reagents (summed over components) in the ground-truth
                 top-TOPN of query q  (library-level x, identical across methods)
  recovery_q,m = mean over replicates of recovery_frac at top_n = TOPN
  point (lib, method) = mean over that library's queries of (diversity_q, recovery_q,m)

Reads local data only: data/scores/*.parquet + full_benchmark_2pct recovery_summary.
Writes figures/diversity/{diversity,delta_diversity}_plot_<method>_<baseline>.{pdf,png}
and prints the slope/R² for every panel so the outline captions can be updated.
"""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import polars as pl
from scipy import stats

TOPN = 250
ROOT = Path(__file__).parent.parent.resolve()
SCORES = ROOT / "data" / "scores"
ANALYSIS = ROOT / "outputs" / "full_benchmark_2pct" / "analysis"
OUT = ROOT / "figures" / "diversity"
OUT.mkdir(parents=True, exist_ok=True)

ROCS_NCOMP = {
    "rxn101": 2, "rxn102a": 2, "rxn108b": 2, "rxn111b": 2, "rxn114b": 2,
    "rxn203": 2, "rxn205": 2, "rxn206": 2, "rxn207": 2, "rxn208": 2,
    "amide-suzuki": 3, "betti": 3, "dobener": 3,
    "groebke-blackburn-bienayme": 3, "mannich": 3, "niementowski": 3,
    "orru": 3, "passerini": 3, "petasis": 3, "poparov": 3,
}

# --- build zhao_data: one (mean_diversity, mean_rec) point per (library, method) ---
div_records = []
for lib_id, n_comp in ROCS_NCOMP.items():
    path = SCORES / f"{lib_id}.parquet"
    if not path.exists():
        print(f"  [skip] missing scores: {lib_id}")
        continue
    df = pl.read_parquet(path)
    query_cols = sorted(c for c in df.columns if c.startswith("query_"))
    for qcol in query_cols:
        sub = df.select(["Name", qcol]).filter(pl.col(qcol).is_not_nan())
        top = sub.sort(qcol, descending=True).head(TOPN)
        comp_sets = [set() for _ in range(n_comp)]
        for nm in top["Name"].to_list():
            parts = nm.split("_")
            if len(parts) != n_comp:
                continue
            for i, r in enumerate(parts):
                comp_sets[i].add(r)
        div_records.append({
            "library_id": lib_id, "query_id": qcol,
            "n_components": n_comp, "diversity": sum(len(s) for s in comp_sets),
        })
diversity_df = pl.DataFrame(div_records)
print(f"diversity computed at top-{TOPN}: {diversity_df.height} (library, query) rows")

rec_per_query = (
    pl.read_parquet(ANALYSIS / "recovery_summary.parquet")
    .filter(pl.col("library_id").is_in(set(ROCS_NCOMP.keys())))
    .filter(pl.col("top_n") == TOPN)
    .group_by(["library_id", "query_id", "method"])
    .agg(pl.col("recovery_frac").mean().alias("rec_frac"))
)
joined = rec_per_query.join(diversity_df, on=["library_id", "query_id"], how="inner")
zhao_data = (
    joined.group_by(["library_id", "method", "n_components"])
    .agg([
        pl.col("rec_frac").mean().alias("mean_rec"),
        pl.col("diversity").mean().alias("mean_diversity"),
    ])
)

_slopes = []  # (figure, panel, slope, r2) records for the caption update


def _save(fig, stem):
    fig.savefig(OUT / f"{stem}.pdf", bbox_inches="tight")
    fig.savefig(OUT / f"{stem}.png", dpi=200, bbox_inches="tight")
    plt.close(fig)
    print(f"  wrote {stem}.{{pdf,png}}")


def pairwise_plot(challenger, baseline, ch_color, bs_color, ch_label, bs_label, title, stem):
    fig, axes = plt.subplots(1, 2, figsize=(18, 8), facecolor="white", sharey=False)
    series = [(challenger, ch_color, ch_label, "o"), (baseline, bs_color, bs_label, "o")]
    for panel_idx, nc in enumerate([2, 3]):
        ax = axes[panel_idx]
        ax.set_facecolor("white")
        panel = zhao_data.filter(pl.col("n_components") == nc)
        n_libs = panel.filter(pl.col("method") == challenger).height
        ch_libs = panel.filter(pl.col("method") == challenger).sort("library_id")
        bs_libs = panel.filter(pl.col("method") == baseline).sort("library_id")
        paired = ch_libs.join(bs_libs, on=["library_id"], suffix="_bs")
        for row in paired.iter_rows(named=True):
            ax.annotate("", xy=(row["mean_diversity"], row["mean_rec"] * 100),
                        xytext=(row["mean_diversity"], row["mean_rec_bs"] * 100),
                        arrowprops=dict(arrowstyle="-|>", color="#333333", alpha=0.65,
                                        lw=1.4, shrinkA=5, shrinkB=5, mutation_scale=20),
                        zorder=2.5)
        for method, color, short, marker in series:
            md = panel.filter(pl.col("method") == method).sort("library_id")
            if len(md) < 2:
                continue
            x = md["mean_diversity"].to_numpy()
            y = md["mean_rec"].to_numpy() * 100
            slope, intercept, r, p, se = stats.linregress(x, y)
            xf = np.linspace(x.min(), x.max(), 50)
            ax.scatter(x, y, color=color, marker=marker, s=110, alpha=0.85,
                       edgecolor="black", linewidth=0.7, zorder=3,
                       label=f"{short} (n={len(x)}, slope={slope:+.3f}, R²={r**2:.2f})")
            ax.plot(xf, slope * xf + intercept, color=color, linewidth=2.5, alpha=0.7, zorder=2)
        ax.set_xlabel(f"Total unique reagents in top-{TOPN}", fontsize=13, color="black")
        ax.set_ylabel(f"Mean Top-{TOPN} Recovery (%)", fontsize=13, color="black")
        ax.set_title(f"{nc}-Component ROCS Libraries (n={n_libs})", fontsize=14,
                     fontweight="bold", color="black")
        ax.tick_params(colors="black", labelsize=12)
        ax.grid(alpha=0.3, color="grey", zorder=1)
        for sp in ax.spines.values():
            sp.set_color("black")
        ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.14), ncol=1, fontsize=11,
                  facecolor="white", edgecolor="black", labelcolor="black", framealpha=0.95)
    fig.suptitle(title, fontsize=14, fontweight="bold", color="black", y=1.02)
    fig.tight_layout(rect=[0, 0.08, 1, 0.96])
    _save(fig, stem)


def delta_plot(challenger, baseline, ch_color, ch_label, bs_label, title, stem):
    fig, axes = plt.subplots(1, 2, figsize=(18, 8), facecolor="white", sharey=False)
    for panel_idx, nc in enumerate([2, 3]):
        ax = axes[panel_idx]
        ax.set_facecolor("white")
        panel = zhao_data.filter(pl.col("n_components") == nc)
        ch = panel.filter(pl.col("method") == challenger).sort("library_id")
        bs = panel.filter(pl.col("method") == baseline).sort("library_id")
        paired = ch.join(bs, on=["library_id"], suffix="_bs")
        if paired.height < 2:
            continue
        x = paired["mean_diversity"].to_numpy()
        y = (paired["mean_rec"].to_numpy() - paired["mean_rec_bs"].to_numpy()) * 100
        slope, intercept, r, p, se = stats.linregress(x, y)
        xf = np.linspace(x.min(), x.max(), 50)
        ax.axhline(0, color="black", linewidth=1, linestyle="--", alpha=0.5, zorder=1)
        ax.scatter(x, y, color=ch_color, marker="D", s=110, alpha=0.85, edgecolor="black",
                   linewidth=0.7, zorder=3,
                   label=f"Δ (n={len(x)}, slope={slope:+.3f}, R²={r**2:.2f})")
        ax.plot(xf, slope * xf + intercept, color=ch_color, linewidth=2.5, alpha=0.7, zorder=2)
        ax.set_xlabel(f"Total unique reagents in top-{TOPN}", fontsize=13, color="black")
        ax.set_ylabel(f"Δ Recovery (%): {ch_label} − {bs_label}", fontsize=13, color="black")
        ax.set_title(f"{nc}-Component ROCS Libraries (n={len(x)})", fontsize=14,
                     fontweight="bold", color="black")
        ax.tick_params(colors="black", labelsize=12)
        ax.grid(alpha=0.3, color="grey", zorder=1)
        for sp in ax.spines.values():
            sp.set_color("black")
        ax.legend(loc="best", fontsize=11, facecolor="white", edgecolor="black",
                  labelcolor="black", framealpha=0.95)
        _slopes.append((stem, f"{nc}-comp", slope, r**2))
    fig.suptitle(title, fontsize=14, fontweight="bold", color="black", y=1.02)
    fig.tight_layout()
    _save(fig, stem)


# TACTICS-method color convention (line-plot palette): TT-TS #E45756, T-RWS #4C78A8;
# baselines Legacy RWS #B07AA1, Legacy Greedy #76B7B2.
SPECS = [
    # (kind, challenger, baseline, ch_color, bs_color, ch_label, bs_label, title, stem)
    ("pair", "TACTICS Enhanced-TT-TS (GMIC)", "Legacy Enhanced-RWS", "#E45756", "#B07AA1",
     "TACTICS TT-TS (GMIC)", "Legacy RWS (Zhao 2025)",
     f"Top-{TOPN} Recovery vs Library Diversity — TACTICS TT-TS vs Legacy RWS (Zhao 2025)",
     "diversity_plot_TT-TS_legacy-RWS"),
    ("pair", "TACTICS Enhanced-RWS (GMIC)", "Legacy Enhanced-RWS", "#4C78A8", "#B07AA1",
     "TACTICS RWS (GMIC)", "Legacy RWS (Zhao 2025)",
     f"Top-{TOPN} Recovery vs Library Diversity — TACTICS RWS vs Legacy RWS (Zhao 2025)",
     "diversity_plot_T-RWS_legacy-RWS"),
    ("pair", "TACTICS Enhanced-TT-TS (GMIC)", "Legacy Standard-Greedy", "#E45756", "#76B7B2",
     "TACTICS TT-TS (GMIC)", "Legacy Greedy (Klarich 2024 TS)",
     f"Top-{TOPN} Recovery vs Library Diversity — TACTICS TT-TS vs Legacy Greedy (Klarich TS)",
     "diversity_plot_TT-TS_legacy-greedy"),
    ("pair", "TACTICS Enhanced-RWS (GMIC)", "Legacy Standard-Greedy", "#4C78A8", "#76B7B2",
     "TACTICS RWS (GMIC)", "Legacy Greedy (Klarich 2024 TS)",
     f"Top-{TOPN} Recovery vs Library Diversity — TACTICS RWS vs Legacy Greedy (Klarich TS)",
     "diversity_plot_T-RWS_legacy-greedy"),
    ("delta", "TACTICS Enhanced-TT-TS (GMIC)", "Legacy Enhanced-RWS", "#E45756", None,
     "TACTICS TT-TS (GMIC)", "Legacy RWS (Zhao 2025)",
     f"Δ Top-{TOPN} Recovery vs Library Diversity — TACTICS TT-TS − Legacy RWS (Zhao 2025)",
     "delta_diversity_plot_TT-TS_legacy-RWS"),
    ("delta", "TACTICS Enhanced-RWS (GMIC)", "Legacy Enhanced-RWS", "#4C78A8", None,
     "TACTICS RWS (GMIC)", "Legacy RWS (Zhao 2025)",
     f"Δ Top-{TOPN} Recovery vs Library Diversity — TACTICS RWS − Legacy RWS (Zhao 2025)",
     "delta_diversity_plot_T-RWS_legacy-RWS"),
    ("delta", "TACTICS Enhanced-TT-TS (GMIC)", "Legacy Standard-Greedy", "#E45756", None,
     "TACTICS TT-TS (GMIC)", "Legacy Greedy (Klarich 2024 TS)",
     f"Δ Top-{TOPN} Recovery vs Library Diversity — TACTICS TT-TS − Legacy Greedy (Klarich TS)",
     "delta_diversity_plot_TT-TS_legacy-greedy"),
    ("delta", "TACTICS Enhanced-RWS (GMIC)", "Legacy Standard-Greedy", "#4C78A8", None,
     "TACTICS RWS (GMIC)", "Legacy Greedy (Klarich 2024 TS)",
     f"Δ Top-{TOPN} Recovery vs Library Diversity — TACTICS RWS − Legacy Greedy (Klarich TS)",
     "delta_diversity_plot_T-RWS_legacy-greedy"),
]

for spec in SPECS:
    kind = spec[0]
    if kind == "pair":
        _, ch, bs, chc, bsc, chl, bsl, title, stem = spec
        pairwise_plot(ch, bs, chc, bsc, chl, bsl, title, stem)
    else:
        _, ch, bs, chc, _bsc, chl, bsl, title, stem = spec
        delta_plot(ch, bs, chc, chl, bsl, title, stem)

# ---------------------------------------------------------------------------
# MAIN §3.4 figures: TACTICS vs the STRONGER legacy method in each regime.
# At top-250 the legacy ranking flips with arity: Legacy Greedy is stronger on
# 2-component libraries (Legacy RWS decays at wide top-N — §3.3), Legacy RWS is
# stronger on 3-component libraries (Greedy is blind to the enriched reagents).
# So each panel uses its arity's best legacy baseline. The uniform-baseline
# figures above are the SI companions.
BEST = {  # n_components -> (method, color, label)
    2: ("Legacy Standard-Greedy", "#76B7B2", "Legacy Greedy (Klarich 2024 TS)"),
    3: ("Legacy Enhanced-RWS", "#B07AA1", "Legacy RWS (Zhao 2025)"),
}


def mixed_pairwise(challenger, ch_color, ch_label, title, stem):
    fig, axes = plt.subplots(1, 2, figsize=(18, 8), facecolor="white", sharey=False)
    for panel_idx, nc in enumerate([2, 3]):
        baseline, bs_color, bs_label = BEST[nc]
        ax = axes[panel_idx]
        ax.set_facecolor("white")
        panel = zhao_data.filter(pl.col("n_components") == nc)
        n_libs = panel.filter(pl.col("method") == challenger).height
        ch_libs = panel.filter(pl.col("method") == challenger).sort("library_id")
        bs_libs = panel.filter(pl.col("method") == baseline).sort("library_id")
        paired = ch_libs.join(bs_libs, on=["library_id"], suffix="_bs")
        for row in paired.iter_rows(named=True):
            ax.annotate("", xy=(row["mean_diversity"], row["mean_rec"] * 100),
                        xytext=(row["mean_diversity"], row["mean_rec_bs"] * 100),
                        arrowprops=dict(arrowstyle="-|>", color="#333333", alpha=0.65,
                                        lw=1.4, shrinkA=5, shrinkB=5, mutation_scale=20),
                        zorder=2.5)
        for method, color, short in ((challenger, ch_color, ch_label), (baseline, bs_color, bs_label)):
            md = panel.filter(pl.col("method") == method).sort("library_id")
            if len(md) < 2:
                continue
            x = md["mean_diversity"].to_numpy()
            y = md["mean_rec"].to_numpy() * 100
            slope, intercept, r, p, se = stats.linregress(x, y)
            xf = np.linspace(x.min(), x.max(), 50)
            ax.scatter(x, y, color=color, marker="o", s=110, alpha=0.85,
                       edgecolor="black", linewidth=0.7, zorder=3,
                       label=f"{short} (n={len(x)}, slope={slope:+.3f}, R²={r**2:.2f})")
            ax.plot(xf, slope * xf + intercept, color=color, linewidth=2.5, alpha=0.7, zorder=2)
        ax.set_xlabel(f"Total unique reagents in top-{TOPN}", fontsize=13, color="black")
        ax.set_ylabel(f"Mean Top-{TOPN} Recovery (%)", fontsize=13, color="black")
        ax.set_title(f"{nc}-Component ROCS Libraries (n={n_libs}) — vs {bs_label.split(' (')[0]}",
                     fontsize=13, fontweight="bold", color="black")
        ax.tick_params(colors="black", labelsize=12)
        ax.grid(alpha=0.3, color="grey", zorder=1)
        for sp in ax.spines.values():
            sp.set_color("black")
        ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.14), ncol=1, fontsize=11,
                  facecolor="white", edgecolor="black", labelcolor="black", framealpha=0.95)
    fig.suptitle(title, fontsize=14, fontweight="bold", color="black", y=1.02)
    fig.tight_layout(rect=[0, 0.08, 1, 0.96])
    _save(fig, stem)


def mixed_delta(challenger, ch_color, ch_label, title, stem):
    fig, axes = plt.subplots(1, 2, figsize=(18, 8), facecolor="white", sharey=False)
    for panel_idx, nc in enumerate([2, 3]):
        baseline, _bsc, bs_label = BEST[nc]
        ax = axes[panel_idx]
        ax.set_facecolor("white")
        panel = zhao_data.filter(pl.col("n_components") == nc)
        ch = panel.filter(pl.col("method") == challenger).sort("library_id")
        bs = panel.filter(pl.col("method") == baseline).sort("library_id")
        paired = ch.join(bs, on=["library_id"], suffix="_bs")
        if paired.height < 2:
            continue
        x = paired["mean_diversity"].to_numpy()
        y = (paired["mean_rec"].to_numpy() - paired["mean_rec_bs"].to_numpy()) * 100
        slope, intercept, r, p, se = stats.linregress(x, y)
        xf = np.linspace(x.min(), x.max(), 50)
        ax.axhline(0, color="black", linewidth=1, linestyle="--", alpha=0.5, zorder=1)
        ax.scatter(x, y, color=ch_color, marker="D", s=110, alpha=0.85, edgecolor="black",
                   linewidth=0.7, zorder=3,
                   label=f"Δ vs {bs_label.split(' (')[0]} (n={len(x)}, slope={slope:+.3f}, R²={r**2:.2f})")
        ax.plot(xf, slope * xf + intercept, color=ch_color, linewidth=2.5, alpha=0.7, zorder=2)
        ax.set_xlabel(f"Total unique reagents in top-{TOPN}", fontsize=13, color="black")
        ax.set_ylabel(f"Δ Recovery (%): {ch_label} − best legacy", fontsize=13, color="black")
        ax.set_title(f"{nc}-Component ROCS Libraries (n={len(x)}) — vs {bs_label.split(' (')[0]}",
                     fontsize=13, fontweight="bold", color="black")
        ax.tick_params(colors="black", labelsize=12)
        ax.grid(alpha=0.3, color="grey", zorder=1)
        for sp in ax.spines.values():
            sp.set_color("black")
        ax.legend(loc="best", fontsize=11, facecolor="white", edgecolor="black",
                  labelcolor="black", framealpha=0.95)
        _slopes.append((stem, f"{nc}-comp vs {bs_label.split(' (')[0]}", slope, r**2, float(y.mean())))
    fig.suptitle(title, fontsize=14, fontweight="bold", color="black", y=1.02)
    fig.tight_layout()
    _save(fig, stem)


MIXED = [
    ("TACTICS Enhanced-TT-TS (GMIC)", "#E45756", "TACTICS TT-TS (GMIC)",
     "Top-250 Recovery vs Library Diversity — TACTICS TT-TS vs best legacy per regime",
     "diversity_plot_TT-TS_best-legacy",
     "Δ Top-250 Recovery vs Library Diversity — TACTICS TT-TS − best legacy per regime",
     "delta_diversity_plot_TT-TS_best-legacy"),
    ("TACTICS Enhanced-RWS (GMIC)", "#4C78A8", "TACTICS RWS (GMIC)",
     "Top-250 Recovery vs Library Diversity — TACTICS RWS vs best legacy per regime",
     "diversity_plot_T-RWS_best-legacy",
     "Δ Top-250 Recovery vs Library Diversity — TACTICS RWS − best legacy per regime",
     "delta_diversity_plot_T-RWS_best-legacy"),
]
for ch, chc, chl, ptitle, pstem, dtitle, dstem in MIXED:
    mixed_pairwise(ch, chc, chl, ptitle, pstem)
    mixed_delta(ch, chc, chl, dtitle, dstem)


# ---------------------------------------------------------------------------
# COMBINED §3.4 figure: the two mixed_pairwise figures stacked into one 2x2.
# Row = TACTICS selection method (TT-TS, RWS), column = library arity (and hence
# the best legacy baseline for that arity). Axis limits are shared down each
# column so the two rows are directly comparable — the point of the figure is
# that TT-TS and RWS land on the same scatter.
COMBINED_ROWS = [  # (challenger, color, label)
    ("TACTICS Enhanced-TT-TS (GMIC)", "#E45756", "TACTICS TT-TS (GMIC)"),
    ("TACTICS Enhanced-RWS (GMIC)", "#4C78A8", "TACTICS RWS (GMIC)"),
]
PANEL_LETTERS = [["a", "b"], ["c", "d"]]


def combined_4panel(stem):
    fig, axes = plt.subplots(2, 2, figsize=(18, 16), facecolor="white")
    for row_idx, (challenger, ch_color, ch_label) in enumerate(COMBINED_ROWS):
        for panel_idx, nc in enumerate([2, 3]):
            baseline, bs_color, bs_label = BEST[nc]
            ax = axes[row_idx, panel_idx]
            ax.set_facecolor("white")
            panel = zhao_data.filter(pl.col("n_components") == nc)
            n_libs = panel.filter(pl.col("method") == challenger).height
            ch_libs = panel.filter(pl.col("method") == challenger).sort("library_id")
            bs_libs = panel.filter(pl.col("method") == baseline).sort("library_id")
            paired = ch_libs.join(bs_libs, on=["library_id"], suffix="_bs")
            for row in paired.iter_rows(named=True):
                ax.annotate("", xy=(row["mean_diversity"], row["mean_rec"] * 100),
                            xytext=(row["mean_diversity"], row["mean_rec_bs"] * 100),
                            arrowprops=dict(arrowstyle="-|>", color="#333333", alpha=0.65,
                                            lw=1.4, shrinkA=5, shrinkB=5, mutation_scale=20),
                            zorder=2.5)
            for method, color, short in ((challenger, ch_color, ch_label),
                                         (baseline, bs_color, bs_label)):
                md = panel.filter(pl.col("method") == method).sort("library_id")
                if len(md) < 2:
                    continue
                x = md["mean_diversity"].to_numpy()
                y = md["mean_rec"].to_numpy() * 100
                slope, intercept, r, p, se = stats.linregress(x, y)
                xf = np.linspace(x.min(), x.max(), 50)
                ax.scatter(x, y, color=color, marker="o", s=110, alpha=0.85,
                           edgecolor="black", linewidth=0.7, zorder=3,
                           label=f"{short} (n={len(x)}, slope={slope:+.3f}, R²={r**2:.2f})")
                ax.plot(xf, slope * xf + intercept, color=color, linewidth=2.5,
                        alpha=0.7, zorder=2)
                if method == challenger:
                    _slopes.append((stem, f"({PANEL_LETTERS[row_idx][panel_idx]}) {ch_label} "
                                          f"{nc}-comp", slope, r**2))
            ax.set_xlabel(f"Total unique reagents in top-{TOPN}", fontsize=13, color="black")
            ax.set_ylabel(f"Mean Top-{TOPN} Recovery (%)", fontsize=13, color="black")
            ax.set_title(f"({PANEL_LETTERS[row_idx][panel_idx]}) {nc}-Component ROCS Libraries "
                         f"(n={n_libs}) — vs {bs_label.split(' (')[0]}",
                         fontsize=13, fontweight="bold", color="black")
            ax.tick_params(colors="black", labelsize=12)
            ax.grid(alpha=0.3, color="grey", zorder=1)
            for sp in ax.spines.values():
                sp.set_color("black")
            ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.11), ncol=1, fontsize=11,
                      facecolor="white", edgecolor="black", labelcolor="black", framealpha=0.95)

    # Shared limits down each column so the two method rows are visually comparable.
    for col in range(2):
        col_axes = [axes[0, col], axes[1, col]]
        xlims = [a.get_xlim() for a in col_axes]
        ylims = [a.get_ylim() for a in col_axes]
        xlo, xhi = min(l[0] for l in xlims), max(l[1] for l in xlims)
        ylo, yhi = min(l[0] for l in ylims), max(l[1] for l in ylims)
        for a in col_axes:
            a.set_xlim(xlo, xhi)
            a.set_ylim(ylo, yhi)

    fig.suptitle(f"Top-{TOPN} Recovery vs Library Diversity — TACTICS TT-TS (top row) and "
                 f"TACTICS RWS (bottom row) vs best legacy per regime",
                 fontsize=15, fontweight="bold", color="black", y=0.965)
    fig.subplots_adjust(left=0.08, right=0.97, top=0.91, bottom=0.10, wspace=0.18, hspace=0.34)
    # Rotated row headers naming the TACTICS selection method for each row.
    for row_idx, (_ch, ch_color, ch_label) in enumerate(COMBINED_ROWS):
        pos = axes[row_idx, 0].get_position()
        fig.text(0.022, 0.5 * (pos.y0 + pos.y1), ch_label, rotation=90, va="center",
                 ha="center", fontsize=16, fontweight="bold", color=ch_color)
    _save(fig, stem)


combined_4panel("diversity_combined_4panel")

print(f"\n=== Δ-slope / R² at top-{TOPN} (for outline captions) ===")
for rec in _slopes:
    if len(rec) == 4:
        stem, panel, slope, r2 = rec
        print(f"  {stem:44s} {panel:26s} slope={slope:+.3f}  R²={r2:.2f}")
    else:
        stem, panel, slope, r2, meandelta = rec
        print(f"  {stem:44s} {panel:26s} slope={slope:+.3f}  R²={r2:.2f}  meanΔ={meandelta:+.2f}pp")
