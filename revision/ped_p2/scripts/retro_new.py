"""Retrospective rejection with the revised rules, Wilson 95% CIs.
Usage: python3 -I retro_new.py <qc_measurements.csv> <variance_components.csv> <rules.csv: analyte,K> <out.csv>
Limits: target +/- K x SD, SD = highest analyser-specific CV x pooled lot mean (the SD that would be entered in the LIS;
same SD for all configurations, so only the centring differs).  Targets: B = target in force (LIS);
C = pooled mean of all analysers for the measurand, level and lot; D = analyser's own mean for that lot.
Event = all results of one measurand on one analyser with the same timestamp.  Expected rejection per event under
stability = mean over events of 1 - prod(1 - 2(1-Phi(K_level))) over the results in the event."""
import sys, numpy as np, pandas as pd
from scipy.stats import norm
from statsmodels.stats.proportion import proportion_confint
d=pd.read_csv(sys.argv[1]); VC=pd.read_csv(sys.argv[2]).set_index(['analyte','level']); RU=pd.read_csv(sys.argv[3]).set_index('analyte')
d=d[d.analyte.isin(RU.index)].dropna(subset=['result']).copy()
d['K']=[float(RU.loc[a,'K'].split('/')[int(l[1])-1]) for a,l in zip(d.analyte,d.level)]
d['cvA']=[VC.loc[(a,l),'cv_highest'] for a,l in zip(d.analyte,d.level)]
d['t_C']=d.groupby(['analyte','level','lot']).result.transform('mean')
d['t_D']=d.groupby(['analyte','level','lot','analyser']).result.transform('mean')
d['SD']=d.cvA/100*d.t_C
d['p1']=2*norm.sf(d.K)
d['ev']=d.groupby(['analyte','analyser','timestamp']).ngroup()
for c,t in [('B','target_in_force'),('C','t_C'),('D','t_D')]: d['r'+c]=(d.result-d[t]).abs()>d.K*d.SD
E=d.groupby(['analyte','ev']).agg(rB=('rB','max'),rC=('rC','max'),rD=('rD','max'),q=('p1',lambda p:1-np.prod(1-p))).reset_index()
w=lambda x,n:proportion_confint(x,n,method='wilson')
rows=[]
for a,g in E.groupby('analyte'):
    m=d[d.analyte==a]; row=dict(analyte=a,K=RU.loc[a,'K'],n_results=len(m),n_events=len(g),expected_event=100*g.q.mean(),expected_meas=100*m.p1.mean())
    for c in 'BCD':
        x=int(g['r'+c].sum()); lo,hi=w(x,len(g)); row.update({f'{c}_ev_n':x,f'{c}_ev':100*x/len(g),f'{c}_ev_lo':100*lo,f'{c}_ev_hi':100*hi})
        x=int(m['r'+c].sum()); lo,hi=w(x,len(m)); row.update({f'{c}_meas_n':x,f'{c}_meas':100*x/len(m),f'{c}_meas_lo':100*lo,f'{c}_meas_hi':100*hi})
    rows.append(row)
R=pd.DataFrame(rows); 
tot=dict(analyte='All',n_results=len(d),n_events=len(E),expected_event=100*E.q.mean(),expected_meas=100*d.p1.mean())
for c in 'BCD':
    x=int(E['r'+c].sum()); lo,hi=w(x,len(E)); tot.update({f'{c}_ev_n':x,f'{c}_ev':100*x/len(E),f'{c}_ev_lo':100*lo,f'{c}_ev_hi':100*hi})
    x=int(d['r'+c].sum()); lo,hi=w(x,len(d)); tot.update({f'{c}_meas_n':x,f'{c}_meas':100*x/len(d),f'{c}_meas_lo':100*lo,f'{c}_meas_hi':100*hi})
R=pd.concat([R,pd.DataFrame([tot])]); R.to_csv(sys.argv[4],index=False)
# LIS rules in force, for comparison
x=int(d.lis_rejected.sum()); print('LIS in force: results',x,len(d), 100*x/len(d), 'events', int(d.groupby('ev').lis_rejected.max().sum()), 100*d.groupby('ev').lis_rejected.max().mean(), w(int(d.groupby('ev').lis_rejected.max().sum()),len(E)))
pd.set_option('display.width',300); print(R[['analyte','K','n_events','expected_event','B_ev','B_ev_lo','B_ev_hi','C_ev','C_ev_lo','C_ev_hi','D_ev','D_ev_lo','D_ev_hi','B_meas','C_meas','D_meas']].round(2).to_string())
