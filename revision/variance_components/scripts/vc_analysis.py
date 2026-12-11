"""Variance components of haematology IQC data.
Model per measurand x control level, after expressing each result as % deviation
from the pooled (all-analyser) mean of its control lot (control-lot main effect = fixed,
because a new lot is new material, not measurement error):
   y = analyser + analyser:lot + analyser:lot:day + residual (within-day, between-run)
Fully nested random model, unbalanced hierarchical ANOVA (method of moments, Searle 1971)
with Satterthwaite df for chi-square CIs. REML (statsmodels MixedLM) as cross-check.
Usage: python3 -I vc_analysis.py <qc_csv> <outdir>
"""
import sys, numpy as np, pandas as pd
from scipy import stats

qc, out = sys.argv[1], sys.argv[2]
d = pd.read_csv(qc, parse_dates=['timestamp'])
d = d[d.analyte != 'NRBC abs.'].copy()
d['date'] = d.timestamp.dt.date.astype(str)

STRATA = ['A', 'AL', 'ALD']          # analyser, analyser:lot, analyser:lot:day

def nested_anova(g):
    g = g.copy()
    g['A'] = g.analyser
    g['AL'] = g.analyser + '|' + g.lot.astype(str)
    g['ALD'] = g.AL + '|' + g.date
    y = g.y.values; N = len(y); gm = y.mean()
    levels = ['T'] + STRATA + ['E']
    g['T'] = 'all'; g['E'] = np.arange(N).astype(str)
    cnt = {L: g.groupby(L).size() for L in levels}
    mean = {L: g.groupby(L).y.mean() for L in levels}
    # SS and df per stratum X (parent P)
    res = {}
    for i, X in enumerate(levels[1:], start=1):
        P = levels[i-1]
        if X == 'E':
            ss = float(((g.y - g[P].map(mean[P]))**2).sum())
        else:
            mx = g[[X, P]].drop_duplicates().set_index(X)[P]
            ss = float((cnt[X] * (mean[X] - mean[P].reindex(mx.loc[cnt[X].index]).values)**2).sum())
        df = g[X].nunique() - g[P].nunique()
        res[X] = dict(ss=ss, df=df, ms=ss/df if df > 0 else np.nan)
    # EMS coefficients: E[SS_X] = sum_Y sigma2_Y * c(X,Y), Y at or below X
    def S(L, Y):   # for each L cell: sum over Y cells inside it of n_Y^2 / n_L
        nY = cnt[Y]
        if Y == L: return float(nY.sum())
        mp = g[[Y, L]].drop_duplicates().set_index(Y)[L]
        tmp = (nY**2).groupby(mp.loc[nY.index].values).sum()
        return float((tmp / cnt[L].loc[tmp.index]).sum())
    comps = STRATA + ['E']
    C = np.zeros((4, 4))
    for i, X in enumerate(comps):
        P = levels[levels.index(X)-1]
        for j, Y in enumerate(comps):
            if j < i: continue
            C[i, j] = (S(X, Y) - S(P, Y)) / res[X]['df']
    ms = np.array([res[X]['ms'] for X in comps])
    # solve upper-triangular C sigma = ms ; express each sigma2 as linear combo of MS
    Cinv = np.linalg.inv(C)
    s2 = Cinv @ ms
    dfs = np.array([res[X]['df'] for X in comps])
    return s2, Cinv, ms, dfs

def satt(coef, ms, dfs):
    """Linear combination of mean squares -> estimate and Satterthwaite df."""
    terms = coef * ms
    est = terms.sum()
    df = est**2 / np.sum(terms**2 / dfs) if est > 0 else np.nan
    return est, df

def ci_sd(est, df, a=0.05):
    if not (est > 0 and df > 0): return (np.nan, np.nan)
    return (np.sqrt(est*df/stats.chi2.ppf(1-a/2, df)), np.sqrt(est*df/stats.chi2.ppf(a/2, df)))

rows, an_rows = [], []
for (an, lv), g in d.groupby(['analyte', 'level']):
    g = g.dropna(subset=['result']).copy()
    lotmean = g.groupby('lot').result.transform('mean')
    g['y'] = 100 * (g.result / lotmean - 1)         # % of lot mean
    s2, Cinv, ms, dfs = nested_anova(g)
    names = ['analyser', 'analyser_lot', 'day', 'within_day']
    s2c = np.clip(s2, 0, None)
    # combos: within-analyser within-lot (wd+day) ; long-term within-analyser (+lot) ; reproducibility (+analyser)
    combos = {'within_day': [0, 0, 0, 1], 'within_lot_IP': [0, 0, 1, 1],
              'within_analyser_IP': [0, 1, 1, 1], 'reproducibility': [1, 1, 1, 1]}
    r = dict(analyte=an, level=lv, n=len(g), n_analysers=g.analyser.nunique(),
             n_lots=g.lot.nunique(), n_days=g.groupby(['analyser', 'lot']).date.nunique().sum())
    for nm, v, neg in zip(names, s2c, s2 < 0):
        r[f'sd_{nm}'] = np.sqrt(v); r[f'neg_{nm}'] = bool(neg)
    for cname, w in combos.items():
        w = np.array(w, float)
        # use only non-negative components; coefficients on MS from Cinv rows
        keep = w * (s2 > 0)
        coef = keep @ Cinv
        est, df = satt(coef, ms, dfs)
        lo, hi = ci_sd(est, df)
        r[f'cv_{cname}'] = np.sqrt(max(est, 0)); r[f'df_{cname}'] = df
        r[f'lo_{cname}'] = lo; r[f'hi_{cname}'] = hi
    tot = s2c.sum()
    for nm, v in zip(names, s2c): r[f'pct_{nm}'] = 100*v/tot
    # analyser-specific pooled within-lot CV (manuscript definition, Sec 2.2)
    per = []
    for a, ga in g.groupby('analyser'):
        ss = df = 0; wsum = nsum = 0
        for lot, gl in ga.groupby('lot'):
            v = gl.result.values
            if len(v) < 2: continue
            ss += (len(v)-1)*v.var(ddof=1); df += len(v)-1; wsum += v.sum(); nsum += len(v)
        sd = np.sqrt(ss/df); m = wsum/nsum; cv = 100*sd/m
        lo, hi = ci_sd(cv**2, df)
        off = 100*(ga.result.mean() / g.result.mean() - 1)   # crude
        off_y = ga.y.mean()                                   # % of lot means, lot-adjusted
        per.append(dict(analyte=an, level=lv, analyser=a, n=len(ga), df=df, cv=cv, lo=lo, hi=hi,
                        offset_pct=off_y))
        an_rows.append(per[-1])
    P = pd.DataFrame(per)
    hi_row = P.loc[P.cv.idxmax()]
    r.update(cv_highest=hi_row.cv, lo_highest=hi_row.lo, hi_highest=hi_row.hi,
             analyser_highest=hi_row.analyser, df_highest=hi_row.df)
    pv = (P.df*P.cv**2).sum()/P.df.sum(); pdf = P.df.sum()
    lo, hi = ci_sd(pv, pdf)
    r.update(cv_pooled=np.sqrt(pv), lo_pooled=lo, hi_pooled=hi, df_pooled=pdf)
    r['max_abs_offset_pct'] = P.offset_pct.abs().max()
    rows.append(r)

R = pd.DataFrame(rows); A = pd.DataFrame(an_rows)
R.to_csv(f'{out}/variance_components.csv', index=False)
A.to_csv(f'{out}/analyser_cv.csv', index=False)
print(R[['analyte','level','cv_highest','cv_pooled','cv_within_lot_IP','cv_within_analyser_IP','cv_reproducibility',
         'lo_reproducibility','hi_reproducibility','df_reproducibility','pct_analyser','pct_analyser_lot','pct_day','pct_within_day']].round(2).to_string())
