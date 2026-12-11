"""Normality of control results. Usage: python3 -I normality.py <qc_csv> <outdir>
Within each measurand x level x analyser x lot, results are standardised (z = (x - mean)/SD).
Per measurand x level (pooled z): skewness, excess kurtosis, share of |z|>2 and |z|>3 vs normal
(4.55%, 0.27%), Shapiro-Wilk p per analyser x lot cell (share p<0.05), and resolution
(reporting step / SD) because coarse rounding makes data discrete."""
import sys, numpy as np, pandas as pd
from scipy import stats
d = pd.read_csv(sys.argv[1]); out = sys.argv[2]
d = d[d.analyte != 'NRBC abs.']
rows = []; cells = []
for (a, l), g in d.groupby(['analyte', 'level']):
    zs = []
    for (an, lot), h in g.groupby(['analyser', 'lot']):
        if len(h) < 20: continue
        x = h.result.values.astype(float); s = x.std(ddof=1)
        if s == 0: continue
        z = (x - x.mean()) / s; zs.append(z)
        p = stats.shapiro(x).pvalue if len(x) <= 5000 else np.nan
        steps = np.diff(np.unique(np.round(x, 6)))
        cells.append(dict(analyte=a, level=l, analyser=an, lot=lot, n=len(x), sw_p=p,
                          step_over_sd=(steps.min() / s) if len(steps) else np.nan))
    z = np.concatenate(zs)
    c = pd.DataFrame([r for r in cells if r['analyte'] == a and r['level'] == l])
    rows.append(dict(analyte=a, level=l, n=len(z), skew=stats.skew(z), ex_kurt=stats.kurtosis(z),
                     pct_gt2=100 * np.mean(abs(z) > 2), pct_gt3=100 * np.mean(abs(z) > 3),
                     sw_cells=len(c), sw_reject_pct=100 * np.mean(c.sw_p < 0.05),
                     step_over_sd_median=c.step_over_sd.median()))
r = pd.DataFrame(rows); r.to_csv(f'{out}/normality_by_level.csv', index=False)
pd.DataFrame(cells).to_csv(f'{out}/normality_cells.csv', index=False)
allz = r
print(r.round(2).to_string())
print('median skew', r['skew'].median(), 'range', r['skew'].min(), r['skew'].max())
print('median exkurt', r.ex_kurt.median(), 'range', r.ex_kurt.min(), r.ex_kurt.max())
print('pct>3 median', r.pct_gt3.median(), 'range', r.pct_gt3.min(), r.pct_gt3.max())
print('pct>2 median', r.pct_gt2.median(), 'range', r.pct_gt2.min(), r.pct_gt2.max())
print('SW reject overall %', 100*np.mean(pd.DataFrame(cells).sw_p < 0.05), len(cells))
c = pd.DataFrame(cells)
tot = sum(r.n); print('pooled pct>3', (r.pct_gt3*r.n).sum()/tot, 'pct>2', (r.pct_gt2*r.n).sum()/tot, 'N', tot)
print('SW reject in cells with step/SD>=0.5:', 100*np.mean(c[c.step_over_sd>=0.5].sw_p<0.05), len(c[c.step_over_sd>=0.5]),
      ' <0.5:', 100*np.mean(c[c.step_over_sd<0.5].sw_p<0.05), len(c[c.step_over_sd<0.5]))
print('levels with |skew|>0.5:', (abs(r['skew'])>0.5).sum(), ' |exkurt|>1:', (abs(r.ex_kurt)>1).sum())
