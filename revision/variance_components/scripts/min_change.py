"""'Closest to the rules in force' criterion (initial derivation (v1.2.0), Sec 2.4) with the in-force
Sysmex XR rule sheet (kontrollregler v1.1). Among K sets with combined Pfr <= 1.5% and combined
Ped >= requirement (where set), choose the smallest sum |K - K_in_force|; ties -> higher Ped, lower Pfr.
Run under (H) highest analyser CV (check: should reproduce the initial Table 2) and
(F) adopted framework: limits in analyser SD, critical SE from reproducibility CV.
Usage: python3 -I min_change.py <variance_components.csv> <final_TEa_and_rules.csv> <out.csv> [--ref initial]
With --ref initial the reference K are those of the initial derivation (v1.2.0) (Table 2) instead of the v1.1 sheet."""
import sys, numpy as np, pandas as pd
from scipy.stats import norm
VC = pd.read_csv(sys.argv[1]); FT = pd.read_csv(sys.argv[2])
INFORCE = {'Leukocytes':(4,3,3),'Hemoglobin':(3.7,3,3),'Erythrocytes':(3.3,3.5,3.8),'Hematocrit':(3,3.5,3),
 'MCV':(4.1,4.1,4.1),'MCH':(3,3,3),'MCHC':(3,3,3),'RDW-CV':(4,4,4),'MPV':(3,3,3),'Reticulocyte hemoglobin':(5,5,5),
 'Platelets fluorescent':(4,5,6),'Platelets':(4,4.5,4.5),'Lymphocytes abs.':(3.5,3.5,3.5),'Neutrophils abs.':(3.5,3.5,4),
 'Monocytes abs.':(4,4,4.2),'Eosinophils abs.':(3.5,3.5,3.5),'Basophils abs.':(3.5,3.5,4.5),'Reticulocytes':(3.4,3.3,3.5)}
GRID = np.round(np.arange(1.5, 6.0001, 0.1), 1); BUDGET = 0.015
p_rej = lambda k, n, d=0.: 1 - (norm.cdf(k-d) - norm.cdf(-k-d))**n
rows = []
for _, f in FT.iterrows():
    a, tea, req = f['Analyte'], f['TEa %'], f['Ped requirement']
    N = [int(f[f'n L{i}']) for i in (1,2,3)]
    inc = tuple(f[f'K L{i}'] for i in (1,2,3)) if '--ref' in sys.argv else INFORCE[a]
    v = VC[VC.analyte == a].set_index('level').loc[['L1','L2','L3']]
    CVA, CVR = v.cv_highest.values, v.cv_reproducibility.values
    r = dict(analyte=a, tea=tea, ped_req=req, K_in_force='/'.join(f'{k:.1f}' for k in inc),
             K_initial='/'.join(f"{f[f'K L{i}']:.1f}" for i in (1,2,3)))
    for tag, sec in (('H', [tea/c-1.65 for c in CVA]), ('F', [(tea-1.65*cr)/ca for cr, ca in zip(CVR, CVA)])):
        PF = np.array([[p_rej(k, n) for k in GRID] for n in N])
        PD = np.array([[p_rej(k, n, s) if s > 0 else 0 for k in GRID] for n, s in zip(N, sec)])
        A, B, C = np.ix_(*(range(len(GRID)),)*3)
        cpf = 1-(1-PF[0][A])*(1-PF[1][B])*(1-PF[2][C]); cpd = 1-(1-PD[0][A])*(1-PD[1][B])*(1-PD[2][C])
        cost = np.abs(GRID[A]-inc[0]) + np.abs(GRID[B]-inc[1]) + np.abs(GRID[C]-inc[2])
        ok = cpf <= BUDGET + 1e-12
        if not np.isnan(req): ok &= cpd*100 >= req - 1e-9
        if not ok.any():
            r[f'K_{tag}'] = 'none'; continue
        cmin = np.round(cost[ok].min(), 6)
        cand = ok & (np.round(cost, 6) == cmin)
        key = np.where(cand, -np.round(cpd*1e4) * 10 + cpf, np.inf)   # higher Ped first, then lower Pfr
        i, j, k = np.unravel_index(np.argmin(key), key.shape)
        r[f'K_{tag}'] = f'{GRID[i]:.1f}/{GRID[j]:.1f}/{GRID[k]:.1f}'; r[f'change_{tag}'] = cmin
        r[f'pfr_{tag}'] = 100*cpf[i,j,k]; r[f'ped_{tag}'] = 100*cpd[i,j,k]
    rows.append(r)
R = pd.DataFrame(rows); R.to_csv(sys.argv[3], index=False)
pd.set_option('display.width', 250); print(R.round(2).to_string())
