import sys, pandas as pd
A=pd.read_csv(sys.argv[1]); which=sys.argv[2]
nm={'Hemoglobin':'Haemoglobin','Hematocrit':'Haematocrit','Reticulocyte hemoglobin':'Ret-He','Platelets fluorescent':'Platelets (fluorescent)'}
f=lambda x:'–' if pd.isna(x) else f'{x:g}'
if which=='tr':
    print('| Ölçülen büyüklük | Akut karar | TEa istenen % (σ) | TEa minimum % (σ) | Durum | Noklus / CLIA / Rili-BAEK % | Eski TEa (kaynak) |')
    print('|---|---|---|---|---|---|---|')
    for _,r in A.iterrows():
        st='İstenen karşılanıyor' if r.design_source=='EFLM desirable' else ('Yalnız minimum karşılanıyor' if pd.isna(r.flag) else '**BV minimumunun altında**')
        reg=' / '.join(f(x) for x in (r.tea_noklus,r.tea_clia,r.tea_rili))
        print(f"| {nm.get(r.analyte,r.analyte)} | {'Evet' if r.acute else 'Hayır'} | {r.tea_desirable:.2f} ({r.sigma_R_desirable:.2f}) | {r.tea_minimum:.2f} ({r.sigma_R_minimum:.2f}) | {st} | {reg} | {r.tea_old:g} ({r.src_old}) |")
else:
    print('| Measurand | Ped req. (%) | TEa (%) | Specification | Sigma (R) | K (L1/L2/L3) | Pfr (%) | Ped combined (%) | Ped per level (%) | Requirement met |')
    print('|---|---|---|---|---|---|---|---|---|---|')
    for _,r in A.iterrows():
        spec={'EFLM desirable':'BV desirable','EFLM minimum':'BV minimum','Noklus (fallback)':'Noklus EQA (fallback)'}[r.design_source]
        sig=f'{r.sigma_R_clinical:.2f}' + ('' if r.design_source!='Noklus (fallback)' else f' ({r.sigma_R_design:.1f})')
        tea=f'{r.design_tea:.2f}' if r.design_source!='Noklus (fallback)' else f'{r.design_tea:g} (BV min {r.tea_minimum:.2f})'
        mark='' if pd.isna(r.flag) else '†'
        K=r.K + (' *' if r.K!=r.K_old else '')
        print(f"| {nm.get(r.analyte,r.analyte)}{mark} | {'–' if pd.isna(r.ped_req) else f'{r.ped_req:.0f}'} | {tea} | {spec} | {sig} | {K} | {r.pfr:.2f} | {r.ped:.1f} | {r.ped_levels} | {('n.a.' if pd.isna(r.ped_req) else 'Yes') if r.meets else '**No**'} |")
