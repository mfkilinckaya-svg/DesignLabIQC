"""Sigma (reproducibility CV, worst level) and highest-analyser sigma per TEa source."""
import sys, math, numpy as np, pandas as pd
VC = pd.read_csv(sys.argv[1])
EFLM={'Leukocytes':(11.1,16.9),'Erythrocytes':(2.6,7),'Hemoglobin':(2.7,6.1),'Hematocrit':(2.8,5.5),
'MCV':(0.8,4),'MCH':(0.8,4.7),'MCHC':(1,1.4),'RDW-CV':(1.7,4.9),'Platelets':(7.3,18.6),
'Platelets fluorescent':(7.3,18.6),'MPV':(2.3,7.1),'Neutrophils abs.':(12.5,25.9),
'Lymphocytes abs.':(10.5,22.8),'Monocytes abs.':(14,23),'Eosinophils abs.':(15.1,67.4),
'Basophils abs.':(12.6,28.6),'Reticulocytes':(9.7,27.1),'Reticulocyte hemoglobin':(1.7,3.4)}
NOK={'MCV':10.,'MCH':10.,'MCHC':10.,'Leukocytes':10.,'RDW-CV':10.,'Reticulocyte hemoglobin':10.,'Platelets':20.}
CLIA={'Erythrocytes':4.,'Hematocrit':4.,'Hemoglobin':4.,'Leukocytes':10.,'Platelets':25.,'Platelets fluorescent':25.}
RILI={'Leukocytes':6.5,'Erythrocytes':4.,'Hemoglobin':4.,'Hematocrit':5.}
T=lambda c,g,ka,kb:1.65*ka*c+kb*math.sqrt(c*c+g*g)
TIER={'optimal':(.25,.125),'desirable':(.50,.25),'minimum':(.75,.375)}
rows=[]
for a,(ci,cg) in EFLM.items():
    v=VC[VC.analyte==a].set_index('level').loc[['L1','L2','L3']]
    cvr=v.cv_reproducibility.max(); cva=v.cv_highest.max()
    r=dict(analyte=a,CVI=ci,CVG=cg,cvR_max=cvr,cvA_max=cva)
    for t,(ka,kb) in TIER.items():
        te=T(ci,cg,ka,kb); r[f'tea_{t}']=te; r[f'sig_{t}']=te/cvr
    for n,d in (('noklus',NOK),('clia',CLIA),('rili',RILI)):
        r[f'tea_{n}']=d.get(a,np.nan); r[f'sig_{n}']=d.get(a,np.nan)/cvr
    rows.append(r)
R=pd.DataFrame(rows); R.to_csv(sys.argv[2],index=False)
pd.set_option('display.width',250)
print(R[['analyte','cvR_max','tea_optimal','tea_desirable','sig_desirable','tea_minimum','sig_minimum','tea_noklus','tea_clia','tea_rili']].round(2).to_string())
