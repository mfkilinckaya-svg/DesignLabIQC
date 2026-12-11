"""Revised Figures 1 and 2 (reproducibility CV). Usage: python3 -I figs_revised.py <tiers.csv> <table2_eqshift.csv> <outdir>"""
import sys, numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from scipy.stats import norm
tiers, t2, OUT = pd.read_csv(sys.argv[1]), pd.read_csv(sys.argv[2]), sys.argv[3]
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 8, "axes.linewidth": 0.6, "legend.fontsize": 7,
                     "pdf.fonttype": 42})
MM = 1 / 25.4
REN = {"Hemoglobin": "Haemoglobin", "Hematocrit": "Haematocrit", "Reticulocyte hemoglobin": "Reticulocyte haemoglobin"}
OI = {"blue": "#0072B2", "green": "#009E73", "purple": "#CC79A7", "verm": "#D55E00"}
def save(fig, name):
    for ext in ("pdf", "png"): fig.savefig(f"{OUT}/{name}.{ext}", dpi=300)
    fig.savefig(f"{OUT}/{name}.tif", dpi=600, pil_kwargs={"compression": "tiff_lzw"}); plt.close(fig)

# Figure 1: sigma (TEa / highest-level reproducibility CV) under each specification
SRC = [("sig_optimal", "BV optimal", "o", OI["blue"], "none"), ("sig_desirable", "BV desirable", "o", OI["blue"], "half"),
       ("sig_minimum", "BV minimum", "o", OI["blue"], "full"), ("sig_noklus", "Noklus EQA", "^", OI["green"], "full"),
       ("sig_clia", "CLIA", "D", OI["purple"], "full"), ("sig_rili", "Rili-BAEK", "v", OI["verm"], "full")]
order = t2.analyte.tolist()
d = tiers.set_index("analyte").loc[order]
adopted = t2.set_index("analyte").sigma_R
fig, ax = plt.subplots(figsize=(190 * MM, 120 * MM))
ax.axvspan(0.3, 3, color="#F3F3F3", zorder=0)
ys = np.arange(len(order))[::-1]
for an, y in zip(order, ys):
    vals = [d.loc[an, c] for c, *_ in SRC if pd.notna(d.loc[an, c])]
    ax.plot([min(vals), max(vals)], [y, y], color="#BBBBBB", lw=0.8, zorder=1)
    for c, lab, mk, col, fill in SRC:
        v = d.loc[an, c]
        if pd.notna(v):
            ax.scatter(v, y, marker=mk, s=22, facecolor=("white" if fill == "none" else col), edgecolor=col,
                       linewidths=0.8, alpha=0.45 if fill == "half" else 1, zorder=3)
    ax.scatter(adopted[an], y, marker="|", s=90, color="black", linewidths=1.6, zorder=4)
for x in (3, 4, 6):
    ax.axvline(x, color="#999999", lw=0.6, ls=":", zorder=0)
ax.set_xscale("log"); ax.set_xlim(0.3, 15)
ax.set_xticks([0.5, 1, 2, 3, 4, 6, 10]); ax.set_xticklabels(["0.5", "1", "2", "3", "4", "6", "10"])
ax.set_yticks(ys); ax.set_yticklabels([REN.get(a, a) for a in order]); ax.set_ylim(-0.7, len(order) - 0.3)
ax.set_xlabel("Sigma metric, TEa / reproducibility CV (logarithmic scale)")
for s in ("top", "right"): ax.spines[s].set_visible(False)
h = [Line2D([], [], marker=mk, ls="", markerfacecolor=("white" if f == "none" else col), markeredgecolor=col,
            alpha=0.45 if f == "half" else 1, markersize=5, label=lab) for _, lab, mk, col, f in SRC]
h.append(Line2D([], [], marker="|", ls="", color="black", markersize=9, markeredgewidth=1.6, label="Specification used"))
ax.legend(handles=h, loc="upper center", bbox_to_anchor=(0.5, -0.11), ncol=4, frameon=False, handletextpad=0.3)
fig.tight_layout(); save(fig, "Figure_1_revised")

# Figure 2: operating specifications for MCHC, BV minimum vs Noklus EQA limit
m = t2.set_index("analyte").loc["MCHC"]
K = [float(x) for x in m.K.split("/")]; n = [int(x) for x in m.n.split("/")]
cvA = [float(x) for x in m.cvA.split("/")]; cvR = [float(x) for x in m.cvR.split("/")]
def d90(k, nn): return k - norm.ppf(1 - 0.9 ** (1 / nn))   # shift (analyser SD) detected with P = 0.90
tea_min = tiers.set_index("analyte").loc["MCHC", "tea_minimum"]
fig, axs = plt.subplots(1, 2, figsize=(190 * MM, 80 * MM))
for ax, tea, title in zip(axs, (tea_min, 10.0), ("Biological variation, minimum", "External quality assessment limit (Noklus)")):
    xmax = 2.2
    x = np.linspace(0, xmax, 300)
    for i, (ls, col, mk) in enumerate(zip(("-", "--", ":"), ("#000000", "#555555", "#000000"), ("o", "s", "^"))):
        r = cvA[i] / cvR[i]
        y = tea - (1.65 + d90(K[i], n[i]) * r) * x   # x = reproducibility CV, limits in analyser SD
        ax.plot(x, np.clip(y, 0, None), ls=ls, color=col, lw=1, label=f"L{i+1}: K {K[i]:g}, n {n[i]}")
        ax.scatter(cvR[i], 0, marker=mk, s=32, facecolor="white", edgecolor="black", linewidths=1, zorder=4, clip_on=False)
        ax.annotate(f"L{i+1}", (cvR[i], 0), xytext=[(0, 7), (0, 7), (-6, 7)][i], textcoords="offset points", ha="center", fontsize=7)
    ax.set_xlim(0, xmax); ax.set_ylim(0, tea * 1.08)
    ax.set_xlabel("Reproducibility CV (%)"); ax.set_ylabel("Systematic error (%)")
    ax.set_title(f"{title}\nTEa {tea:.2f}%" if tea < 5 else f"{title}\nTEa {tea:.0f}%")
    ax.legend(frameon=False, loc="upper right")
    for s in ("top", "right"): ax.spines[s].set_visible(False)
fig.tight_layout(); save(fig, "Figure_2_revised")
print("MCHC", K, n, cvA, cvR, "TEa min", round(tea_min, 2))
