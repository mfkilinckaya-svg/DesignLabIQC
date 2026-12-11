"""Analyser deviation from the LIS target in force, rerun on the deposited result file (18 measurands, NRBC excluded).
Same definitions as analysis/deviation.py: deviation in units of the pooled within-lot, within-analyser SD;
common offset = mean of analyser deviations; residual = deviation - common offset; pct_fixable = 100*(1 - max|residual|/max|total|).
Also LIS-defined SD vs observed SD ratio. Usage: python3 -I deviation_rerun.py <qc_csv> <outdir>"""
import sys, numpy as np, pandas as pd
d = pd.read_csv(sys.argv[1]); out = sys.argv[2]
d = d[d.analyte != 'NRBC abs.'].copy()
d['dev'] = d.result - d.target_in_force
def pooled_sd(g):
    ss = df = 0
    for _, h in g.groupby(['analyser', 'lot']):
        v = h.result.values
        if len(v) > 1: ss += ((v - v.mean())**2).sum(); df += len(v) - 1
    return np.sqrt(ss / df)
sp = d.groupby(['analyte', 'level']).apply(pooled_sd, include_groups=False)
rows = []
for (a, l, i), g in d.groupby(['analyte', 'level', 'analyser']):
    s = sp.loc[(a, l)]
    rows.append(dict(analyte=a, level=l, analyser=i, n=len(g), deviation_sd=g.dev.mean() / s,
                     sd_defined_mean=g.sd_defined_in_lis.mean(), sd_pooled=s))
dev = pd.DataFrame(rows); dev.to_csv(f'{out}/instrument_deviation_70948.csv', index=False)
a = dev.deviation_sd.abs()
print(len(dev), 'combinations; |dev| median %.2f IQR %.2f-%.2f max %.2f' % (a.median(), a.quantile(.25), a.quantile(.75), a.max()))
print('>0.5 SD %.0f%%, >1 SD %.0f%%' % (100 * (a > .5).mean(), 100 * (a > 1).mean()))
print(dev.groupby('analyser').deviation_sd.mean().round(2).to_dict())
dec = []
for (an, l), g in dev.groupby(['analyte', 'level']):
    c = g.deviation_sd.mean(); r = g.deviation_sd - c
    mt, mr = g.deviation_sd.abs().max(), r.abs().max()
    dec.append(dict(analyte=an, level=l, n_analysers=len(g), common_offset=c, max_abs_total=mt, max_abs_residual=mr,
                    pct_fixable=100 * (1 - mr / mt)))
dec = pd.DataFrame(dec); dec.to_csv(f'{out}/deviation_decomposition_70948.csv', index=False)
print('median max|total| %.2f -> median max|residual| %.2f (%.0f%% reduction); residual>1 SD: %d of %d'
      % (dec.max_abs_total.median(), dec.max_abs_residual.median(),
         100 * (1 - dec.max_abs_residual.median() / dec.max_abs_total.median()), (dec.max_abs_residual > 1).sum(), len(dec)))
print(dec[dec.analyte.isin(['Reticulocyte hemoglobin', 'Platelets', 'MCH'])].round(2).to_string())
# LIS SD vs observed (per analyte: median over level x analyser of defined/observed within-lot SD)
obs = d.groupby(['analyte', 'level', 'analyser', 'lot']).agg(sd_obs=('result', 'std'), sd_def=('sd_defined_in_lis', 'mean'), n=('result', 'size'))
obs = obs[obs.n > 1]; obs['ratio'] = obs.sd_def / obs.sd_obs
rr = obs.groupby('analyte').ratio.median().sort_values()
print('SD ratio defined/observed by measurand (median):'); print(rr.round(2).to_string())
print('cells with ratio<1: %d of %d' % ((obs.ratio < 1).sum(), len(obs)))
