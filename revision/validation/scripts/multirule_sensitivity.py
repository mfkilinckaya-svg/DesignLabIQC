"""Sensitivity analysis: adopted level-specific 1ks rules vs 1_3s/2_2s/R_4s multirule
applied within one control event across all levels (independent numpy Monte Carlo).
Each result is expressed in its own level's SD units: z ~ N(shift_i, 1)."""
import sys, numpy as np, pandas as pd
from scipy.stats import norm
repo=sys.argv[1]
CV={'Hematocrit':(1.60,1.13,1.11),'MCV':(1.07,0.83,0.81),'Platelets':(4.24,2.47,1.56),
    'Platelets fluorescent':(2.29,3.49,1.94),'Neutrophils abs.':(3.40,2.74,2.49),
    'Monocytes abs.':(8.16,7.43,5.71),'Reticulocytes':(3.51,3.43,4.76)}
fin=pd.read_csv(f'{repo}/results/final_TEa_and_rules.csv').set_index('Analyte')
rng=np.random.default_rng(20261211); R=1_000_000
def sim(K,N,shifts):
    lv=np.repeat(np.arange(3),N); z=rng.standard_normal((R,len(lv)))+np.repeat(shifts,N)
    single=(np.abs(z)>np.repeat(K,N)).any(1)
    hi=(z>2).sum(1)>=2; lo=(z<-2).sum(1)>=2; r4=(z>2).any(1)&(z<-2).any(1)
    multi=(np.abs(z)>3).any(1)|hi|lo|r4
    return single.mean(), multi.mean()
def exact_single(K,N,shifts):
    keep=1
    for k,n,s in zip(K,N,shifts): keep*=(norm.cdf(k-s)-norm.cdf(-k-s))**n
    return 1-keep
rows=[]
for a,cv in CV.items():
    f=fin.loc[a]; tea=f['TEa %']; K=np.array([f['K L1'],f['K L2'],f['K L3']]); N=[int(f['n L1']),int(f['n L2']),int(f['n L3'])]
    sec=np.array([tea/c-1.65 for c in cv]); sec=np.clip(sec,0,None)
    p0s,p0m=sim(K,N,np.zeros(3))
    pas,pam=sim(K,N,sec)
    one=[]
    for i in range(3):
        sh=np.zeros(3); sh[i]=sec[i]; one.append((i+1,)+sim(K,N,sh))
    worst=min(one,key=lambda t:t[1])
    rows.append(dict(measurand=a,TEa=tea,sigma=round(tea/max(cv),2),K='/'.join(f'{k:g}' for k in K),N='/'.join(map(str,N)),
        Pfr_1ks=p0s*100,Pfr_multi=p0m*100,Ped_all_1ks=pas*100,Ped_all_multi=pam*100,
        worst_level=f'L{worst[0]}',Ped_one_1ks=worst[1]*100,Ped_one_multi=worst[2]*100,
        check_exact_Pfr=exact_single(K,N,np.zeros(3))*100,check_exact_Ped=exact_single(K,N,sec)*100))
d=pd.DataFrame(rows); d.to_csv('out/multirule_sensitivity.csv',index=False)
pd.set_option('display.width',250); print(d.round(2).to_string())

# Matched-Pfr comparison: best level-specific 1ks set (K 1.5-6.0) whose combined Pfr <= multirule Pfr
GRID=np.round(np.arange(1.5,6.01,0.1),1)
def inside(k,s): return norm.cdf(k-s)-norm.cdf(-k-s)
m=[]
for r in rows:
    a=r['measurand']; cv=CV[a]; f=fin.loc[a]; tea=f['TEa %']; N=[int(f['n L1']),int(f['n L2']),int(f['n L3'])]
    sec=np.clip([tea/c-1.65 for c in cv],0,None)
    keep0=[inside(GRID,0)**n for n in N]; keepS=[inside(GRID,s)**n for n,s in zip(N,sec)]
    K0=keep0[0][:,None,None]*keep0[1][None,:,None]*keep0[2][None,None,:]
    KS=keepS[0][:,None,None]*keepS[1][None,:,None]*keepS[2][None,None,:]
    ok=(1-K0)<=r['Pfr_multi']/100
    ped=np.where(ok,1-KS,-1); i=np.unravel_index(ped.argmax(),ped.shape)
    m.append(dict(measurand=a,K_matched='/'.join(f'{GRID[j]:g}' for j in i),Pfr_matched=(1-K0[i])*100,Ped_all_matched=ped[i]*100))
mm=pd.DataFrame(m); d=d.merge(mm,on='measurand'); d.to_csv('out/multirule_sensitivity.csv',index=False)
print(mm.round(2).to_string())
# one-level-shift Ped for the matched 1ks set (worst level)
w=[]
for _,r in d.iterrows():
    a=r.measurand; cv=CV[a]; f=fin.loc[a]; tea=f['TEa %']; N=[int(f['n L1']),int(f['n L2']),int(f['n L3'])]
    K=[float(x) for x in r.K_matched.split('/')]; sec=np.clip([tea/c-1.65 for c in cv],0,None)
    vals=[]
    for i in range(3):
        keep=1
        for j in range(3): keep*=inside(K[j],sec[j] if j==i else 0)**N[j]
        vals.append(1-keep)
    w.append(min(vals)*100)
d['Ped_one_matched']=w; d.to_csv('out/multirule_sensitivity.csv',index=False)
print(d[['measurand','Ped_one_1ks','Ped_one_multi','Ped_one_matched']].round(1).to_string())
