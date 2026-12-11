"""Table 2 with TEa chosen by clinical need (EFLM BV hierarchy), framework: limits in highest
analyser-specific SD; sigma and critical SE from reproducibility CV.
Hierarchy (option A): EFLM desirable; if sigma_R < 3 at any level -> EFLM minimum; if still < 3 ->
flagged 'below BV minimum' and rules designed on the state-of-the-art EQA limit (Noklus) where one exists,
otherwise on the BV minimum.  Option B: desirable for all.  Option C: desirable for acute, minimum otherwise.
Usage: python3 -I table2_clinical.py <variance_components.csv> <final_TEa_and_rules.csv> <tiers.csv> <option> <out.csv> [<in_force_rules.csv> <pedclass: lab|proposed>]
With in_force_rules.csv the incumbent K for the min-change criterion are the rules in force (lab rule sheet v1.1);
pedclass lab = 90% for WBC, RBC, Hb, PLT, PLT-F (lab procedure), 70% otherwise."""
import sys, numpy as np, pandas as pd
from scipy.stats import norm
VC=pd.read_csv(sys.argv[1]); FT=pd.read_csv(sys.argv[2]).set_index('Analyte'); TI=pd.read_csv(sys.argv[3]).set_index('analyte'); OPT=sys.argv[4]
GRID=np.round(np.arange(1.5,6.0001,0.1),1); BUDGET=0.015
ACUTE={'Leukocytes','Neutrophils abs.','Hemoglobin','Platelets','Platelets fluorescent'}
INF=None; NOREQ=set()
if len(sys.argv)>6:
    INF=pd.read_csv(sys.argv[6]).set_index('analyte')
    if sys.argv[7]=='lab': ACUTE={'Leukocytes','Erythrocytes','Hemoglobin','Platelets','Platelets fluorescent'}
p_rej=lambda k,n,d=0.:1-(norm.cdf(k-d)-norm.cdf(-k-d))**n
rows=[]
for a,t in TI.iterrows():
    v=VC[VC.analyte==a].set_index('level').loc[['L1','L2','L3']]
    CVA,CVR=v.cv_highest.values,v.cv_reproducibility.values
    N=[int(FT.loc[a,f'n L{i}']) for i in (1,2,3)]
    req=float('nan') if a in NOREQ else (90. if a in ACUTE else 70.)
    sd,sm=t.tea_desirable/CVR.max(),t.tea_minimum/CVR.max()
    flag=''
    if OPT=='B' or (OPT=='C' and a in ACUTE): src,tea='EFLM desirable',t.tea_desirable
    elif OPT=='C': src,tea='EFLM minimum',t.tea_minimum
    elif sd>=3: src,tea='EFLM desirable',t.tea_desirable
    elif sm>=3: src,tea='EFLM minimum',t.tea_minimum
    else:
        flag='below BV minimum'
        if not np.isnan(t.tea_noklus): src,tea='Noklus (fallback)',t.tea_noklus
        else: src,tea='EFLM minimum',t.tea_minimum
    clin_tea = tea if 'fallback' not in src else t.tea_minimum
    sig_clin=clin_tea/CVR.max()
    if sig_clin<3 and not flag: flag='sigma<3'
    sec=[max((tea-1.65*cr)/ca,0) for cr,ca in zip(CVR,CVA)]
    PF=np.array([[p_rej(k,n) for k in GRID] for n in N]); PD=np.array([[p_rej(k,n,s) if s>0 else 0 for k in GRID] for n,s in zip(N,sec)])
    A,B,C=np.ix_(*(range(len(GRID)),)*3)
    cpf=1-(1-PF[0][A])*(1-PF[1][B])*(1-PF[2][C]); cpd=1-(1-PD[0][A])*(1-PD[1][B])*(1-PD[2][C])
    Kc=np.array([FT.loc[a,f'K L{q}'] for q in (1,2,3)]) if INF is None else INF.loc[a,['K1','K2','K3']].values.astype(float)
    chg=np.abs(GRID[A]-Kc[0])+np.abs(GRID[B]-Kc[1])+np.abs(GRID[C]-Kc[2])
    ok=(cpf<=BUDGET+1e-12)&((cpd>=req/100-1e-12) if req==req else True)
    if ok.any():   # manuscript criterion: smallest total change from rules in use; ties -> lower Pfr
        obj=np.where(ok,chg*1e3+cpf,np.inf); crit='min change'
    else:          # requirement unattainable: maximise combined Ped within budget
        sc=np.where(cpf<=BUDGET+1e-12,np.round(cpd*1000),-1); obj=np.where(sc==sc.max(),cpf,np.inf); crit='max Ped'
    i,j,k=np.unravel_index(np.argmin(obj),cpf.shape)
    # current rules evaluated under the new TEa
    pc=[p_rej(kk,n) for kk,n in zip(Kc,N)]; dc=[p_rej(kk,n,s) if s>0 else 0 for kk,n,s in zip(Kc,N,sec)]
    ped_cur=100*(1-np.prod([1-x for x in dc]))
    lv=[PD[0][i],PD[1][j],PD[2][k]]
    rows.append(dict(analyte=a,acute=a in ACUTE,ped_req=req,tea_desirable=t.tea_desirable,tea_minimum=t.tea_minimum,
        sigma_R_desirable=sd,sigma_R_minimum=sm,design_source=src,design_tea=tea,sigma_R_design=tea/CVR.max(),
        sigma_R_clinical=sig_clin,flag=flag,K=f'{GRID[i]:.1f}/{GRID[j]:.1f}/{GRID[k]:.1f}',n='/'.join(map(str,N)),
        dSEc='/'.join(f'{s:.2f}' for s in sec),pfr=100*cpf[i,j,k],ped=100*cpd[i,j,k],
        ped_levels='/'.join(f'{100*x:.1f}' for x in lv),ped_min_level=100*min(lv),meets=bool(req!=req or 100*cpd[i,j,k]>=req-1e-9),criterion=crit,ped_current_rules=ped_cur,current_meets=bool(req!=req or ped_cur>=req-1e-9),
        K_old='/'.join(f'{x:.1f}' for x in Kc),tea_old=FT.loc[a,'TEa %'],src_old=FT.loc[a,'Adopted source'],
        tea_noklus=t.tea_noklus,tea_clia=t.tea_clia,tea_rili=t.tea_rili))
R=pd.DataFrame(rows); R.to_csv(sys.argv[5],index=False)
pd.set_option('display.width',300); print(R[['analyte','ped_req','design_source','design_tea','sigma_R_design','sigma_R_clinical','flag','K','pfr','ped','ped_levels','meets','criterion','K_old','ped_current_rules','tea_old','src_old']].round(2).to_string())
