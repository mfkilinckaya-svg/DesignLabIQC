"""Derive single +/-K SD rules under three imprecision estimates, using an implementation
independent of DesignLabIQC (scipy.stats.norm; vectorised grid search).
Usage: python3 -I rules_by_cv.py <variance_components.csv> <final_TEa_and_rules.csv> <out.csv>"""
import sys, numpy as np, pandas as pd
from scipy.stats import norm
VC = pd.read_csv(sys.argv[1]); FT = pd.read_csv(sys.argv[2]); AN = pd.read_csv(sys.argv[1].replace('variance_components','analyser_cv'))
GRID = np.round(np.arange(1.5, 6.0001, 0.1), 1); BUDGET = 0.015

def p_rej(k, n, d=0.0):
    """P(at least one of n results outside +/-k SD) with mean displaced by d SD."""
    inside = norm.cdf(k - d) - norm.cdf(-k - d)
    return 1 - inside**n

def evaluate(K, N, CV, tea):
    pf = [p_rej(k, n) for k, n in zip(K, N)]
    pd_ = [p_rej(k, n, max(tea/c - 1.65, 0)) if tea/c - 1.65 > 0 else 0.0 for k, n, c in zip(K, N, CV)]
    return 1-np.prod([1-p for p in pf]), 1-np.prod([1-p for p in pd_]), pd_

def optimise(N, CV, tea):
    """Max combined Ped (0.1 pp resolution) s.t. combined Pfr <= 1.5 %; ties -> lowest Pfr."""
    PF = np.array([[p_rej(k, n) for k in GRID] for n in N])
    PD = np.array([[p_rej(k, n, tea/c-1.65) if tea/c-1.65 > 0 else 0. for k in GRID] for n, c in zip(N, CV)])
    a, b, c = np.ix_(range(len(GRID)), range(len(GRID)), range(len(GRID)))
    cpf = 1-(1-PF[0][a])*(1-PF[1][b])*(1-PF[2][c])
    cpd = 1-(1-PD[0][a])*(1-PD[1][b])*(1-PD[2][c])
    ok = cpf <= BUDGET + 1e-12
    score = np.where(ok, np.round(cpd*1000), -1)
    best = score.max()
    cand = np.where(score == best, cpf, np.inf)
    i, j, k = np.unravel_index(np.argmin(cand), cand.shape)
    return [GRID[i], GRID[j], GRID[k]], cpf[i, j, k], cpd[i, j, k]

rows = []
for _, f in FT.iterrows():
    a = f['Analyte']; tea = f['TEa %']; req = f['Ped requirement']
    N = [int(f[f'n L{i}']) for i in (1, 2, 3)]; Kad = [f[f'K L{i}'] for i in (1, 2, 3)]
    v = VC[VC.analyte == a].set_index('level').loc[['L1', 'L2', 'L3']]
    sc = {'highest': v.cv_highest.values, 'pooled': v.cv_pooled.values, 'reproducibility': v.cv_reproducibility.values}
    lo = {'highest': v.lo_highest.values, 'pooled': v.lo_pooled.values, 'reproducibility': v.lo_reproducibility.values}
    hi = {'highest': v.hi_highest.values, 'pooled': v.hi_pooled.values, 'reproducibility': v.hi_reproducibility.values}
    r = dict(analyte=a, tea=tea, ped_req=req, n=str(N), K_adopted=str(Kad))
    for s, CV in sc.items():
        j = int(np.argmax(CV))
        r[f'sigma_{s}'] = tea/CV.max()
        r[f'sigma_{s}_lo'] = tea/hi[s][j]; r[f'sigma_{s}_hi'] = tea/lo[s][j]
        P, D, _ = evaluate(Kad, N, CV, tea)
        r[f'pfr_adoptedK_{s}'] = 100*P; r[f'ped_adoptedK_{s}'] = 100*D
        K, P, D = optimise(N, CV, tea)
        r[f'K_opt_{s}'] = str(K); r[f'pfr_opt_{s}'] = 100*P; r[f'ped_opt_{s}'] = 100*D
        r[f'meets_req_{s}'] = (np.isnan(req) or 100*D >= req - 1e-9)
    # rules designed on reproducibility SD but run on an individual analyser (pooled within-analyser SD)
    KR = eval(r['K_opt_reproducibility']); CVR = sc['reproducibility']; CVA = sc['pooled']
    keff = [k*cr/ca for k, cr, ca in zip(KR, CVR, CVA)]
    pf = [p_rej(k, n) for k, n in zip(keff, N)]
    pdd = [p_rej(k, n, tea/ca-1.65) if tea/ca-1.65 > 0 else 0 for k, n, ca in zip(keff, N, CVA)]
    r['Keff_R_on_analyser'] = str([round(x, 2) for x in keff])
    r['pfr_R_on_analyser'] = 100*(1-np.prod([1-p for p in pf])); r['ped_R_on_analyser'] = 100*(1-np.prod([1-p for p in pdd]))
    # (a) analyser-specific: own pooled within-lot CV, own target (analyser mean),
    # offset from the pooled all-analyser mean consumes part of TEa: dSEc = (TEa-|bias|)/CV_A - 1.65
    peds, pfrs = [], []
    for an_, ga in AN[AN.analyte == a].groupby('analyser'):
        ga = ga.set_index('level').reindex(['L1', 'L2', 'L3'])
        pf = [p_rej(k, n) for k, n in zip(Kad, N)]
        pdd = []
        for k, n, cv, b in zip(Kad, N, ga.cv.values, ga.offset_pct.values):
            sec = (tea - abs(b))/cv - 1.65
            pdd.append(p_rej(k, n, sec) if sec > 0 else 0.)
        peds.append((an_, 100*(1-np.prod([1-x for x in pdd]))))
        pfrs.append(100*(1-np.prod([1-x for x in pf])))
    w = min(peds, key=lambda t: t[1])
    r['ped_analyser_specific_min'] = w[1]; r['ped_analyser_specific_min_which'] = w[0]
    r['ped_analyser_specific_max'] = max(t[1] for t in peds)
    r['max_abs_bias_pct'] = AN[AN.analyte == a].offset_pct.abs().max()
    rows.append(r)
R = pd.DataFrame(rows); R.to_csv(sys.argv[3], index=False)
pd.set_option('display.width', 250)
print(R[['analyte','tea','sigma_highest','sigma_pooled','sigma_reproducibility','pfr_adoptedK_highest','ped_adoptedK_highest',
         'ped_adoptedK_reproducibility','K_opt_highest','ped_opt_highest','K_opt_reproducibility','ped_opt_reproducibility','ped_req',
         'Keff_R_on_analyser','pfr_R_on_analyser','ped_R_on_analyser']].round(2).to_string())
