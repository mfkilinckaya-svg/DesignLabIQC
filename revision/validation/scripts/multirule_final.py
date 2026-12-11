"""Sensitivity analysis for the final rules (manuscript Table 1, Table S2): level-specific 1ks rules
vs a 1_3s/2_2s/R_4s multirule applied within one control event across all levels (numpy Monte Carlo,
1e6 events per condition, seed 20261211). Results are in each level's analyser-specific SD units.
All levels shifted = equal proportional shift (smallest level-specific critical SE in %, divided by CV_A).
One level shifted = only one level displaced by its own critical SE; the level with the lowest
detection under the adopted rules is reported.
Usage: python3 -I multirule_final.py <ped_p2/results/table2_eqshift.csv> <variance_components.csv> <out.csv> [sigma_limit=4]"""
import sys, numpy as np, pandas as pd
from scipy.stats import norm
if len(sys.argv)<4: sys.exit(__doc__)
T=pd.read_csv(sys.argv[1]); V=pd.read_csv(sys.argv[2]); lim=float(sys.argv[4]) if len(sys.argv)>4 else 4.0
rng=np.random.default_rng(20261211); R=1_000_000
f3=lambda s:np.array([float(x) for x in str(s).split('/')])
def sim(K,N,sh):
    z=rng.standard_normal((R,int(sum(N))))+np.repeat(sh,N)
    single=(np.abs(z)>np.repeat(K,N)).any(1)
    multi=(np.abs(z)>3).any(1)|((z>2).sum(1)>=2)|((z<-2).sum(1)>=2)|((z>2).any(1)&(z<-2).any(1))
    return single.mean()*100, multi.mean()*100
inside=lambda k,s:norm.cdf(k-s)-norm.cdf(-k-s)
def exact(K,N,sh):
    keep=1
    for k,n,s in zip(K,N,sh): keep=keep*inside(k,s)**n
    return (1-keep)*100
GRID=np.round(np.arange(1.5,6.01,0.1),1)
rows=[]
for _,r in T[T.sigma_R<lim].iterrows():
    K=f3(r.K); N=f3(r.n).astype(int)
    v=V[V.analyte==r.analyte].sort_values('level'); cvA=v.cv_highest.values; cvR=v.cv_reproducibility.values
    crit=r.tea-1.65*cvR; dsec=crit/cvA; eq=crit.min()/cvA
    pf1,pfm=sim(K,N,np.zeros(3)); pa1,pam=sim(K,N,eq)
    one=[]
    for i in range(3):
        sh=np.zeros(3); sh[i]=max(dsec[i],0); one.append((i,)+sim(K,N,sh))
    w=min(one,key=lambda t:t[1])
    # best 1ks set with combined Pfr <= multirule Pfr (exact)
    k0=[inside(GRID,0)**n for n in N]; kS=[inside(GRID,s)**n for n,s in zip(N,eq)]
    P0=1-k0[0][:,None,None]*k0[1][None,:,None]*k0[2][None,None,:]
    PS=1-kS[0][:,None,None]*kS[1][None,:,None]*kS[2][None,None,:]
    ped=np.where(P0*100<=pfm,PS,-1); idx=np.unravel_index(ped.argmax(),ped.shape); Km=GRID[list(idx)]
    sh=np.zeros(3); sh[w[0]]=max(dsec[w[0]],0)
    rows.append(dict(measurand=r.analyte,sigma=round(r.sigma_R,2),K=r.K,n=r.n,
        Pfr_1ks=pf1,Pfr_multi=pfm,Ped_all_1ks=pa1,Ped_all_multi=pam,
        Ped_all_1ks_matched=PS[idx]*100,K_matched='/'.join(f'{k:.1f}' for k in Km),
        level_one=f'L{w[0]+1}',Ped_one_1ks=w[1],Ped_one_multi=w[2],Ped_one_1ks_matched=exact(Km,N,sh),
        exact_Pfr_1ks=exact(K,N,np.zeros(3)),exact_Ped_all_1ks=exact(K,N,eq)))
d=pd.DataFrame(rows); d.to_csv(sys.argv[3],index=False)
pd.set_option('display.width',250); print(d.round(2).to_string())
