"""Independent reference for DesignLabIQC: scipy analytic + numpy Monte Carlo."""
import sys, math, numpy as np, pandas as pd
from scipy.stats import norm
repo=sys.argv[1]
# --- analytic reference (scipy, independent of the tool's erfc code) ---
def inside(k,d): return norm.cdf(k-d)-norm.cdf(-k-d)
def p_rej(k,n,d=0.0): return 1-inside(k,d)**n
# --- the Python implementation used for the manuscript numbers (hier2.py, top part only) ---
src=open(f'{repo}/analysis/hier2.py').read()
ns={}; exec(src[:src.index('CV={')],ns)   # gser,gcf,erfc_,pf
g=pd.read_csv('out/tool_grid.csv')
g['ref']=[p_rej(k,int(n),s) for k,n,s in zip(g.k,g.n,g['shift'])]
def safe(k,n,s):
    try: return ns['pf'](k,n,s)
    except ValueError: return float('nan')   # hier2.erfc_ fails at argument exactly 0 (k == shift)
g['hier2']=[safe(k,int(n),s) for k,n,s in zip(g.k,g.n,g['shift'])]
print('hier2.py raised ValueError at', int(g.hier2.isna().sum()), 'grid points (k == shift exactly)')
for c in ['jsx','html','hier2']:
    g[c+'_diff_pp']=(g[c]-g['ref'])*100
g.to_csv('out/grid_compare.csv',index=False)
print('analytic grid: max |diff| (percentage points)')
for c in ['jsx','html','hier2']: print(f'  {c:6s} {g[c+"_diff_pp"].abs().max():.2e}')
# relative error in the far tail (k>=4, shift 0)
t=g[(g['shift']==0)]
print('  max relative diff at shift 0:', ((t.jsx-t.ref).abs()/t.ref).max())
# --- Monte Carlo, 1e6 runs per condition ---
rng=np.random.default_rng(20261211); R=1_000_000
mc=[]
for k in [2.0,2.5,3.0,3.5,4.0]:
  for n in [1,2,3]:
    for s in [0,1,2,3,4]:
      x=rng.standard_normal((R,n))+s
      p=(np.abs(x)>k).any(axis=1).mean()
      se=math.sqrt(p*(1-p)/R)
      mc.append(dict(rule=f'1_{k:g}s',n=n,shift=s,mc=p,mc_se=se,ref=p_rej(k,n,s)))
# multirules, within-run N=2 (the tool does not implement these; this checks the simulator)
def mr_ref(rule,s):
    u=norm.sf(2-s); l=norm.cdf(-2-s)
    a=norm.cdf(3-s)-norm.cdf(2-s); b=norm.cdf(-2-s)-norm.cdf(-3-s); c=inside(3,s)
    return {'2_2s':u*u+l*l,'R_4s':2*u*l,'1_3s/2_2s/R_4s':1-(c*c-(a+b)**2)}[rule]
for s in [0,1,2,3,4]:
    x=rng.standard_normal((R,2))+s
    hi=(x>2).all(1); lo=(x<-2).all(1); r4=((x>2).any(1)&(x<-2).any(1)); o3=(np.abs(x)>3).any(1)
    for rule,rej in [('2_2s',hi|lo),('R_4s',r4),('1_3s/2_2s/R_4s',o3|hi|lo|r4)]:
        p=rej.mean(); mc.append(dict(rule=rule,n=2,shift=s,mc=p,mc_se=math.sqrt(p*(1-p)/R),ref=mr_ref(rule,s)))
mc=pd.DataFrame(mc); mc['diff_pp']=(mc.mc-mc.ref)*100; mc['z']=(mc.mc-mc.ref)/mc.mc_se.replace(0,np.nan)
mc.to_csv('out/mc_compare.csv',index=False)
print('MC: max |diff| pp =',mc.diff_pp.abs().max().round(4),' max |z| =',mc.z.abs().max().round(2), ' n=',len(mc))
# tool vs MC
tm=mc[mc.rule.str.match(r'^1_[0-9.]+s$')].copy()
tm['k']=tm.rule.str.extract(r'1_([\d.]+)s').astype(float)
tm['shift']=tm['shift'].astype(float); tm['n']=tm['n'].astype(int)
g2=g.copy(); g2['k']=g2.k.round(1)
m=tm.drop(columns='ref').merge(g2,on=['k','n','shift'])
m.to_csv('out/tool_vs_mc.csv',index=False)
print('tool(html) vs MC max |diff| pp =',((m.html-m.mc)*100).abs().max().round(4), 'rows',len(m))
