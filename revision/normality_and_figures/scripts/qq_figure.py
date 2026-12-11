"""Supplementary Figure: normal Q-Q plots of within-lot standardised control results, one panel per measurand
(all levels, analysers and lots pooled). Usage: python3 -I qq_figure.py <qc_csv> <out_png>"""
import sys, numpy as np, pandas as pd, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
from scipy import stats
d = pd.read_csv(sys.argv[1]); d = d[d.analyte != 'NRBC abs.']
d['z'] = d.groupby(['analyte', 'level', 'analyser', 'lot']).result.transform(lambda x: (x - x.mean()) / x.std(ddof=1))
an = sorted(d.analyte.unique())
fig, ax = plt.subplots(3, 6, figsize=(15, 8), sharex=True, sharey=True)
for a, axi in zip(an, ax.flat):
    z = np.sort(d.loc[d.analyte == a, 'z'].dropna().values)
    q = stats.norm.ppf((np.arange(1, len(z) + 1) - 0.5) / len(z))
    axi.plot(q, z, '.', ms=2, color='#1f5f8b', alpha=0.5)
    axi.plot([-4, 4], [-4, 4], color='#444', lw=0.8)
    axi.set_title(a, fontsize=9); axi.set_xlim(-4.2, 4.2); axi.set_ylim(-5, 5)
    for k in (-3, 3): axi.axhline(k, color='#bbb', lw=0.5, ls=':')
fig.supxlabel('Theoretical normal quantile'); fig.supylabel('Standardised control result (within analyser and lot)')
fig.tight_layout(); fig.savefig(sys.argv[2], dpi=200)
