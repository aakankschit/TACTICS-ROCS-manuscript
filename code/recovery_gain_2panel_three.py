"""Combined two-panel three-component recovery figure for §3.5.2.

Vertically stacked so the enrichment bins line up on a shared x-axis:
  (a) per-tier recovery-RATE gain of each TACTICS method over Legacy RWS (mean +/- SD
      across the 10 libraries) -- the 'raw' view, which looks like the low tiers are helped most;
  (b) each tier's SHARE of the total recovery gain (the value-weighted contribution normalised
      to 100%, library-averaged means) -- which shows the 16+ tier supplies about half the gain.

Reads SI_recovery_decomposition_3comp.csv (written by recovery_decomposition.py), so it is
offline and consistent with the text numbers. The raw per-tier contribution in percentage
points, with error bars, is the separate SI figure (recovery_decomposition_gain_three.png).

Run:  python code/recovery_gain_2panel_three.py
"""
from __future__ import annotations
from pathlib import Path
import numpy as np
import polars as pl
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

REPO = Path(__file__).resolve().parent.parent
CSV = REPO / "outputs" / "full_benchmark_2pct" / "analysis" / "SI_recovery_decomposition_3comp.csv"
TIERS = ["1", "2-3", "4-7", "8-15", "16+"]
C_TT = "#E45756"   # TACTICS TT-TS
C_TR = "#4C78A8"   # TACTICS RWS

R = pl.read_csv(CSV)
def col(name):
    return np.array([float(R.filter(pl.col("enrichment") == t)[name].item()) for t in TIERS])
rate_tt, rate_tt_sd = col("TTTS_minus_RWS_rate_mean"), col("TTTS_minus_RWS_rate_sd")
rate_tr, rate_tr_sd = col("TRWS_minus_RWS_rate_mean"), col("TRWS_minus_RWS_rate_sd")
c_tt = col("TTTS_minus_RWS_contrib_mean"); sh_tt = c_tt / c_tt.sum() * 100
c_tr = col("TRWS_minus_RWS_contrib_mean"); sh_tr = c_tr / c_tr.sum() * 100

x = np.arange(len(TIERS)); w = 0.38
ek = dict(capsize=3, capthick=1.0, elinewidth=1.0, ecolor="black")
fig, (aTop, aBot) = plt.subplots(2, 1, figsize=(8.4, 8.6), sharex=True, facecolor="white")

# (a) recovery-rate gain
aTop.bar(x - w / 2, rate_tt, w, yerr=rate_tt_sd, color=C_TT, edgecolor="black", lw=0.4, error_kw=ek, label="TACTICS TT-TS")
aTop.bar(x + w / 2, rate_tr, w, yerr=rate_tr_sd, color=C_TR, edgecolor="black", lw=0.4, error_kw=ek, label="TACTICS RWS")
aTop.axhline(0, color="black", lw=0.8)
aTop.set_ylabel("Δ recovery rate vs Legacy RWS (%)", fontsize=11)
aTop.set_title("a  Recovery-rate gain over Legacy RWS", fontsize=11.5, fontweight="bold", loc="left")
aTop.legend(fontsize=10, frameon=False)
aTop.grid(axis="y", alpha=0.3)

# (b) share of the total gain
b1 = aBot.bar(x - w / 2, sh_tt, w, color=C_TT, edgecolor="black", lw=0.4)
b2 = aBot.bar(x + w / 2, sh_tr, w, color=C_TR, edgecolor="black", lw=0.4)
for bars in (b1, b2):
    for rect in bars:
        h = rect.get_height()
        aBot.annotate(f"{h:.0f}%", (rect.get_x() + rect.get_width() / 2, h), xytext=(0, 2),
                      textcoords="offset points", ha="center", va="bottom", fontsize=8.5)
aBot.set_ylabel("Share of the recovery gain (%)", fontsize=11)
aBot.set_title("b  Share of the total gain from each tier", fontsize=11.5, fontweight="bold", loc="left")
aBot.grid(axis="y", alpha=0.3)
aBot.set_xticks(x); aBot.set_xticklabels(TIERS)
aBot.set_xlabel("Reagent enrichment (number of top-250 products,\nacross all queries and libraries)", fontsize=11)

for ax in (aTop, aBot):
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)
fig.tight_layout()
p = REPO / "figures" / "mechanism" / "recovery_gain_2panel_three.png"
fig.savefig(p, dpi=200); fig.savefig(p.with_suffix(".pdf"))
print(f"[FIG] -> {p.relative_to(REPO)}  (16+ share: TT-TS {sh_tt[-1]:.0f}%, RWS {sh_tr[-1]:.0f}%)")
