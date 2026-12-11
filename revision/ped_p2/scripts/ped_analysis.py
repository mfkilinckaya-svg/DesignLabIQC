"""Error-detection analyses for the final rule table (manuscript Table 1).
Usage: python3 -I ped_analysis.py <table2_final.csv> <variance_components.csv> <tiers.csv> <outdir>
Framework (decided): limits in highest analyser-specific SD (CV_A); sigma and critical SE from reproducibility CV (CV_R).
allowable SE = BV allowable bias of the clinical tier (kB*sqrt(CVI^2+CVG^2); kB 0.25 desirable, 0.375 minimum;
      measurands below the BV minimum use the minimum tier), in SD units B/CV_A per level.
per-level Ped at each level's own critical SE; combined Ped (as in Table 2, critical SE at every level);
      equal proportional shift = one shift in % equal to the smallest level-specific critical SE, applied to all levels;
      single-level shift = shift at one level only (Ped of that level alone); worst case = lowest level.
Rule grid 1.5-6.0 step 0.1, combined Pfr budget 1.5% per event."""
import sys, numpy as np, pandas as pd
from scipy.stats import norm
T=pd.read_csv(sys.argv[1]); VC=pd.read_csv(sys.argv[2]); TI=pd.read_csv(sys.argv[3]).set_index('analyte'); OUT=sys.argv[4]
GRID=np.round(np.arange(1.5,6.0001,0.1),1); BUDGET=0.015
p_rej=lambda k,n,d=0.:1-(norm.cdf(k-d)-norm.cdf(-k-d))**n
def comb(p): return 1-np.prod([1-x for x in p])
def grid_tables(N,shifts):
    PF=np.array([[p_rej(k,n) for k in GRID] for n in N]); PD=np.array([[p_rej(k,n,s) if s>0 else 0. for k in GRID] for n,s in zip(N,shifts)])
    A,B,C=np.ix_(*(range(len(GRID)),)*3)
    cpf=1-(1-PF[0][A])*(1-PF[1][B])*(1-PF[2][C]); cpd=1-(1-PD[0][A])*(1-PD[1][B])*(1-PD[2][C])
    mn=np.minimum(np.minimum(PD[0][A],PD[1][B]),PD[2][C])
    return cpf,cpd,mn,PD
rows=[]
for _,r in T.iterrows():
    a=r.analyte; v=VC[VC.analyte==a].set_index('level').loc[['L1','L2','L3']]
    CVA,CVR=v.cv_highest.values,v.cv_reproducibility.values
    CVR_lo,CVR_hi=v.lo_reproducibility.values,v.hi_reproducibility.values
    K=np.array([float(x) for x in r.K.split('/')]); N=[int(x) for x in r.n.split('/')]
    tea=r.design_tea; req=r.ped_req/100
    cvi,cvg=TI.loc[a,'CVI'],TI.loc[a,'CVG']
    tier='desirable' if r.design_source=='EFLM desirable' else 'minimum'
    kB,kI={'desirable':(0.25,0.5),'minimum':(0.375,0.75)}[tier]
    bias=kB*np.hypot(cvi,cvg); cv_allow=kI*cvi
    crit_pct=np.maximum(tea-1.65*CVR,0)                  # critical SE in %
    dsec=crit_pct/CVA; dsea=bias/CVA
    ped_c=[p_rej(k,n,s) if s>0 else 0 for k,n,s in zip(K,N,dsec)]
    ped_a=[p_rej(k,n,s) for k,n,s in zip(K,N,dsea)]
    # equal proportional shift (smallest critical % applied to all levels)
    eq=crit_pct.min(); ped_eq_lv=[p_rej(k,n,eq/c) if eq>0 else 0 for k,n,c in zip(K,N,CVA)]
    eqa_lv=ped_a  # allowable bias is a single % for all levels: equal shift by construction
    pfr=comb([p_rej(k,n) for k,n in zip(K,N)])
    # uncertainty: Ped (critical SE) with CV_R at its 95% CI limits
    def pedR(cvr): return comb([p_rej(k,n,max(tea-1.65*c,0)/ca) if tea-1.65*c>0 else 0 for k,n,c,ca in zip(K,N,cvr,CVA)])
    def pedEq(cvr):
        e_=max((tea-1.65*cvr).min(),0); return comb([p_rej(k,n,e_/ca) if e_>0 else 0 for k,n,ca in zip(K,N,CVA)])
    # attainability under budget
    cpf,cpd,mn,_=grid_tables(N,dsec); ok=cpf<=BUDGET+1e-12
    maxped=cpd[ok].max(); i=np.unravel_index(np.argmax(np.where(ok,cpd*1e6-cpf,-np.inf)),cpd.shape)
    maxmin=mn[ok].max(); j=np.unravel_index(np.argmax(np.where(ok,mn*1e6-cpf,-np.inf)),cpd.shape)
    cpfA,cpdA,mnA,_=grid_tables(N,dsea); okA=cpfA<=BUDGET+1e-12
    maxpedA=cpdA[okA].max(); iA=np.unravel_index(np.argmax(np.where(okA,cpdA*1e6-cpfA,-np.inf)),cpdA.shape)
    # re-derivation under the equal-proportional-shift scenario (min change from the initial K, as Table 2)
    cpfE,cpdE,_,_=grid_tables(N,[eq/c for c in CVA]); okE=(cpfE<=BUDGET+1e-12)&(cpdE>=req-1e-12)
    Ko=np.array([float(x) for x in r.K_old.split('/')]); A_,B_,C_=np.ix_(*(range(len(GRID)),)*3)
    chg=np.abs(GRID[A_]-Ko[0])+np.abs(GRID[B_]-Ko[1])+np.abs(GRID[C_]-Ko[2])
    if okE.any(): obj=np.where(okE,chg*1e3+cpfE,np.inf); critE='min change'
    else: sc=np.where(cpfE<=BUDGET+1e-12,np.round(cpdE*1000),-1); obj=np.where(sc==sc.max(),cpfE,np.inf); critE='max Ped'
    e=np.unravel_index(np.argmin(obj),cpfE.shape)
    kstr=lambda ix:'/'.join(f'{GRID[x]:.1f}' for x in ix)
    lvl=['L1','L2','L3'][int(np.argmin(ped_c))]
    rows.append(dict(analyte=a,ped_req=r.ped_req,tea=tea,source=r.design_source,tier=tier,K=r.K,K_old=r.K_old,n=r.n,pfr=100*pfr,
        cvA='/'.join(f'{x:.2f}' for x in CVA),cvR='/'.join(f'{x:.2f}' for x in CVR),cv_allow=cv_allow,bias_allow=bias,
        crit_pct='/'.join(f'{x:.2f}' for x in crit_pct),dSEc='/'.join(f'{x:.2f}' for x in dsec),dSEa='/'.join(f'{x:.2f}' for x in dsea),
        ped_crit_levels='/'.join(f'{100*x:.1f}' for x in ped_c),ped_crit_comb=100*comb(ped_c),
        ped_eq_shift=eq,ped_eq_levels='/'.join(f'{100*x:.1f}' for x in ped_eq_lv),ped_eq_comb=100*comb(ped_eq_lv),
        ped_single_worst=100*min(ped_c),worst_level=lvl,
        ped_allow_levels='/'.join(f'{100*x:.1f}' for x in ped_a),ped_allow_comb=100*comb(ped_a),
        meets_crit=100*comb(ped_c)>=r.ped_req-1e-9,meets_eq=100*comb(ped_eq_lv)>=r.ped_req-1e-9,
        meets_single=100*min(ped_c)>=r.ped_req-1e-9,meets_allow=100*comb(ped_a)>=r.ped_req-1e-9,
        max_ped_budget=100*maxped,K_max_ped=kstr(i),pfr_K_max_ped=100*cpf[i],
        max_minlevel_ped_budget=100*maxmin,K_max_minlevel=kstr(j),
        max_ped_allow_budget=100*maxpedA,K_max_ped_allow=kstr(iA),allow_attainable=100*maxpedA>=r.ped_req-1e-9,
        K_eqshift=kstr(e),max_ped_eqshift_budget=100*cpdE[cpfE<=BUDGET+1e-12].max(),pfr_eqshift=100*cpfE[e],ped_eqshift=100*cpdE[e],crit_eqshift=critE,
        single_attainable=100*maxmin>=r.ped_req-1e-9,
        ped_crit_CVRhi=100*pedR(CVR_hi),ped_crit_CVRlo=100*pedR(CVR_lo),
        ped_eq_CVRhi=100*pedEq(CVR_hi),ped_eq_CVRlo=100*pedEq(CVR_lo),
        sigma_R=tea/CVR.max(),sigma_lo=tea/CVR_hi[np.argmax(CVR)],sigma_hi=tea/CVR_lo[np.argmax(CVR)]))
R=pd.DataFrame(rows); R.to_csv(f'{OUT}/ped_sensitivity.csv',index=False)
pd.set_option('display.width',400)
print(R[['analyte','ped_req','tier','K','cvR','cv_allow','crit_pct','bias_allow','ped_crit_comb','ped_allow_comb','meets_allow','max_ped_allow_budget','K_max_ped_allow']].round(2).to_string())
print(R[['analyte','ped_req','ped_crit_levels','ped_crit_comb','ped_eq_levels','ped_eq_comb','ped_single_worst','worst_level','max_minlevel_ped_budget','K_max_minlevel','max_ped_budget','K_max_ped','ped_crit_CVRhi','ped_crit_CVRlo']].round(1).to_string())

for c in ['meets_crit','meets_eq','meets_single','meets_allow','allow_attainable','single_attainable']: print(c,int(R[c].sum()),'/18')
print(R[['analyte','K','K_eqshift','pfr_eqshift','ped_eqshift','crit_eqshift']].round(2).to_string())
