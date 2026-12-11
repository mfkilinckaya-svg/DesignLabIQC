"""Adopted framework: control limits in units of the analyser's own SD (highest analyser-specific CV,
conservative); sigma and critical systematic error from the reproducibility CV:
  sigma = TEa/CV_R ; dSEc(%) = TEa - 1.65*CV_R ; in analyser SD units: dSEc(%)/CV_A.
Usage: python3 -I framework.py <variance_components.csv> <final_TEa_and_rules.csv> <out.csv>"""
import sys, numpy as np, pandas as pd
from scipy.stats import norm
VC = pd.read_csv(sys.argv[1]); FT = pd.read_csv(sys.argv[2])
GRID = np.round(np.arange(1.5, 6.0001, 0.1), 1); BUDGET = 0.015
p_rej = lambda k, n, d=0.: 1 - (norm.cdf(k-d) - norm.cdf(-k-d))**n
comb = lambda ps: 1 - np.prod([1-p for p in ps])
rows = []
for _, f in FT.iterrows():
    a, tea, req = f['Analyte'], f['TEa %'], f['Ped requirement']
    N = [int(f[f'n L{i}']) for i in (1,2,3)]; Kad = [f[f'K L{i}'] for i in (1,2,3)]
    v = VC[VC.analyte == a].set_index('level').loc[['L1','L2','L3']]
    CVA, CVR = v.cv_highest.values, v.cv_reproducibility.values
    sec = [max((tea - 1.65*cr)/ca, 0) for cr, ca in zip(CVR, CVA)]
    pf = comb([p_rej(k, n) for k, n in zip(Kad, N)]); pdd = [p_rej(k, n, s) if s > 0 else 0 for k, n, s in zip(Kad, N, sec)]
    j = int(np.argmax(CVR))
    r = dict(analyte=a, tea=tea, ped_req=req, sigma_R=tea/CVR.max(),
             sigma_R_lo=tea/v.hi_reproducibility.values[j], sigma_R_hi=tea/v.lo_reproducibility.values[j],
             dSEc_L1=sec[0], dSEc_L2=sec[1], dSEc_L3=sec[2], K_adopted='/'.join(f'{k:.1f}' for k in Kad),
             pfr_adopted=100*pf, ped_adopted=100*comb(pdd), ped_levels_adopted='/'.join(f'{100*x:.1f}' for x in pdd))
    r['meets_adopted'] = bool(np.isnan(req) or r['ped_adopted'] >= req - 1e-9)
    PF = np.array([[p_rej(k, n) for k in GRID] for n in N])
    PD = np.array([[p_rej(k, n, s) if s > 0 else 0 for k in GRID] for n, s in zip(N, sec)])
    A, B, C = np.ix_(*(range(len(GRID)),)*3)
    cpf = 1-(1-PF[0][A])*(1-PF[1][B])*(1-PF[2][C]); cpd = 1-(1-PD[0][A])*(1-PD[1][B])*(1-PD[2][C])
    score = np.where(cpf <= BUDGET+1e-12, np.round(cpd*1000), -1)
    i, jj, k = np.unravel_index(np.argmin(np.where(score == score.max(), cpf, np.inf)), cpf.shape)
    r.update(K_rederived=f'{GRID[i]:.1f}/{GRID[jj]:.1f}/{GRID[k]:.1f}', pfr_rederived=100*cpf[i,jj,k], ped_rederived=100*cpd[i,jj,k])
    r['meets_rederived'] = bool(np.isnan(req) or r['ped_rederived'] >= req - 1e-9)
    rows.append(r)
R = pd.DataFrame(rows); R.to_csv(sys.argv[3], index=False)
pd.set_option('display.width', 250); print(R.round(2).to_string())
