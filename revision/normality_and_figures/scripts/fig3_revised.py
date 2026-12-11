"""Revised Figure 3 from instrument_deviation_70948.csv (same design as the original).
Usage: python3 -I fig3_revised.py <instrument_deviation_70948.csv> <outdir>"""
import sys, pandas as pd, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 8, "axes.linewidth": 0.6, "legend.fontsize": 7, "pdf.fonttype": 42})
MM = 1 / 25.4
REN = {"Hemoglobin": "Haemoglobin", "Hematocrit": "Haematocrit", "Reticulocyte hemoglobin": "Reticulocyte haemoglobin"}
dev = pd.read_csv(sys.argv[1]); dev["analyte"] = dev.analyte.map(lambda s: REN.get(s, s))
order = dev.groupby("analyte").deviation_sd.apply(lambda s: s.abs().max()).sort_values(ascending=False).index
INST = {"XR1": ("o", "#0072B2"), "XR2": ("s", "#E69F00"), "XR3": ("^", "#009E73")}
fig, ax = plt.subplots(figsize=(190 * MM, 150 * MM))
y = 0; ticks = []; labs = []
for an in order:
    for lv in ("L1", "L2", "L3"):
        sub = dev[(dev.analyte == an) & (dev.level == lv)]
        if len(sub):
            ax.plot([sub.deviation_sd.min(), sub.deviation_sd.max()], [y, y], color="#BBBBBB", lw=0.8, zorder=1)
            for _, r in sub.iterrows():
                mk, col = INST[r.analyser]
                ax.scatter(r.deviation_sd, y, marker=mk, s=16, facecolor=col, edgecolor="black", linewidths=0.3, zorder=3)
            ticks.append(y); labs.append(f"{an}  {lv}" if lv == "L1" else lv)
        y -= 1
    y -= 0.6
for x in (-2, -1, 1, 2): ax.axvline(x, color="#CCCCCC", lw=0.6, ls=":", zorder=0)
ax.axvline(0, color="black", lw=0.7, zorder=0)
ax.set_yticks(ticks); ax.set_yticklabels(labs, fontsize=6.5); ax.set_ylim(y + 0.6, 1)
ax.set_xlabel("Deviation of the analyser mean from the target in force (SD units)")
for s in ("top", "right"): ax.spines[s].set_visible(False)
ax.legend(handles=[Line2D([], [], marker=m, ls="", markerfacecolor=c, markeredgecolor="black", markeredgewidth=0.3, markersize=5, label=k)
                   for k, (m, c) in INST.items()], loc="lower right", frameon=False)
fig.tight_layout()
for ext in ("pdf", "png"): fig.savefig(f"{sys.argv[2]}/Figure_3_revised.{ext}", dpi=300)
fig.savefig(f"{sys.argv[2]}/Figure_3_revised.tif", dpi=600, pil_kwargs={"compression": "tiff_lzw"})
