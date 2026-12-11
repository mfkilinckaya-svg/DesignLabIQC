"""Markdown tables for the P2 doc. Usage: python3 -I p2_tables.py <out/eq/ped_sensitivity.csv> <out/ped_sensitivity.csv> <retro.csv> <variance_components.csv> <which>"""
import sys, pandas as pd
E=pd.read_csv(sys.argv[1]); P=pd.read_csv(sys.argv[2]); RT=pd.read_csv(sys.argv[3]); VC=pd.read_csv(sys.argv[4]); w=sys.argv[5]
nm={'Hemoglobin':'Haemoglobin','Hematocrit':'Haematocrit','Reticulocyte hemoglobin':'Ret-He','Platelets fluorescent':'Platelets (fluorescent)'}
N=lambda a:nm.get(a,a)
spec={'EFLM desirable':'BV desirable','EFLM minimum':'BV minimum','Noklus (fallback)':'Noklus EQA (fallback)†'}
yn=lambda b:'Yes' if b else '**No**'
if w=='t2':
    print('| Measurand | Ped req. (%) | TEa (%), specification | Sigma (95% CI) | K (L1/L2/L3) | Pfr (%) | Ped per level (%) | Ped combined, equal shift (%) | Ped, shift at one level only (%) | Req. met |')
    print('|---|---|---|---|---|---|---|---|---|---|')
    for (_,r),(_,o) in zip(E.iterrows(),P.iterrows()):
        K=r.K+(' *' if r.K!=r.K_old else '')
        print(f"| {N(r.analyte)} | {r.ped_req:.0f} | {r.tea:.2f}, {spec[r.source]} | {r.sigma_R:.2f} ({r.sigma_lo:.2f}–{r.sigma_hi:.2f}) | {K} | {r.pfr:.2f} | {r.ped_crit_levels} | {r.ped_eq_comb:.1f} | {r.ped_single_worst:.1f} ({r.worst_level}) | {yn(r.ped_eq_comb>=r.ped_req-1e-9)} |")
elif w=='s5':
    print('| Measurand | Tier | CV_R max (%) vs allowable CV (%) | Critical SE, smallest level (%) | Allowable bias (%) | Ped at critical SE (%) | Ped at allowable bias (%) | Best Ped at allowable bias within budget (%) |')
    print('|---|---|---|---|---|---|---|---|')
    for _,r in E.iterrows():
        cvr=max(float(x) for x in r.cvR.split('/'))
        print(f"| {N(r.analyte)} | {r.tier} | {cvr:.2f} vs {r.cv_allow:.2f} | {r.ped_eq_shift:.2f} | {r.bias_allow:.2f} | {r.ped_eq_comb:.1f} | {r.ped_allow_comb:.1f} | {r.max_ped_allow_budget:.1f} |")
elif w=='s6':
    print('| Measurand | Req. | Per-level critical SE (initial derivation): K / Ped | Equal proportional shift: K / Ped | Max Ped within budget, equal shift (%) | Max lowest-level Ped within budget (K) |')
    print('|---|---|---|---|---|---|')
    for (_,r),(_,o) in zip(E.iterrows(),P.iterrows()):
        print(f"| {N(r.analyte)} | {r.ped_req:.0f} | {o.K} / {o.ped_crit_comb:.1f} | {r.K} / {r.ped_eq_comb:.1f} | {r.max_ped_eqshift_budget:.1f} | {r.max_minlevel_ped_budget:.1f} ({r.K_max_minlevel}) |")
elif w=='t3':
    f=lambda r,c:f"{r[c+'_ev']:.2f} ({r[c+'_ev_lo']:.2f}–{r[c+'_ev_hi']:.2f})"
    print('| Measurand | Events | Expected (%) | LIS target as is | Shared target re-centred | Analyser-specific target |')
    print('|---|---|---|---|---|---|')
    for _,r in RT.iterrows():
        print(f"| {N(r.analyte) if r.analyte!='All' else '**All**'} | {int(r.n_events):,} | {r.expected_event:.2f} | {f(r,'B')} | {f(r,'C')} | {f(r,'D')} |")
elif w=='t1':
    print('| Measurand | Level | CV highest analyser (95% CI) | Analyser | CV pooled (95% CI) | CV reproducibility (95% CI) |')
    print('|---|---|---|---|---|---|')
    for a in E.analyte:
        for _,v in VC[VC.analyte==a].sort_values('level').iterrows():
            print(f"| {N(a)} | {v.level} | {v.cv_highest:.2f} ({v.lo_highest:.2f}–{v.hi_highest:.2f}) | {v.analyser_highest} | {v.cv_pooled:.2f} ({v.lo_pooled:.2f}–{v.hi_pooled:.2f}) | {v.cv_reproducibility:.2f} ({v.lo_reproducibility:.2f}–{v.hi_reproducibility:.2f}) |")
