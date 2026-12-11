"""Revised Figure 4: observed vs expected false rejection per control event (Table 3 rules).
Usage: python3 -I fig4_revised.py <table3_retro_wilson.csv> <outdir>"""
import sys, pandas as pd, numpy as np, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
d = pd.read_csv(sys.argv[1]); d = d[d.analyte != "All"]
REN = {"Hemoglobin": "Haemoglobin", "Hematocrit": "Haematocrit", "Reticulocyte hemoglobin": "Ret-He"}
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 8, "axes.linewidth": 0.6, "legend.fontsize": 7, "pdf.fonttype": 42})
MM = 1 / 25.4
fig, ax = plt.subplots(figsize=(140 * MM, 110 * MM))
ax.plot([0, 0.5], [0, 0.5], color="#888888", lw=0.8, zorder=0)
off = 0.004
for _, r in d.iterrows():
    x = r.expected_event
    above = r.C_ev_lo > x
    col = "#D55E00" if above else "#0072B2"
    ax.errorbar(x - off, r.C_ev, yerr=[[r.C_ev - r.C_ev_lo], [r.C_ev_hi - r.C_ev]], fmt="o", ms=4.5, color=col,
                mfc=col, mec=col, elinewidth=0.7, capsize=1.5, zorder=3)
    ax.errorbar(x + off, r.D_ev, yerr=[[r.D_ev - r.D_ev_lo], [r.D_ev_hi - r.D_ev]], fmt="o", ms=4.5, color="#777777",
                mfc="white", mec="#777777", elinewidth=0.5, capsize=1.2, zorder=2)
    if above:
        ax.annotate(REN.get(r.analyte, r.analyte), (x - off, r.C_ev), xytext=((-7, 0) if x > 0.3 else (6, 0)), textcoords="offset points",
                    fontsize=6.5, va="center", ha=("right" if x > 0.3 else "left"), color=col)
ax.axhline(1.5, color="#999999", lw=0.6, ls=":"); ax.text(0.005, 1.53, "False-rejection budget 1.5%", fontsize=6.5, color="#666666")
ax.set_xlim(-0.02, 0.5); ax.set_ylim(-0.05, 2.2)
ax.set_xlabel("Expected false rejection per control event (%)"); ax.set_ylabel("Observed rejection per control event (%)")
for s in ("top", "right"): ax.spines[s].set_visible(False)
h = [Line2D([], [], marker="o", ls="", color="#0072B2", label="Re-centred shared target, consistent with expected"),
     Line2D([], [], marker="o", ls="", color="#D55E00", label="Re-centred shared target, above expected"),
     Line2D([], [], marker="o", ls="", mfc="white", mec="#777777", color="#777777", label="Analyser-specific target")]
ax.legend(handles=h, loc="upper right", frameon=False)
fig.tight_layout()
for ext in ("pdf", "png"): fig.savefig(f"{sys.argv[2]}/Figure_4_revised.{ext}", dpi=300)
fig.savefig(f"{sys.argv[2]}/Figure_4_revised.tif", dpi=600, pil_kwargs={"compression": "tiff_lzw"})
print(d[d.C_ev_lo > d.expected_event].analyte.tolist())
