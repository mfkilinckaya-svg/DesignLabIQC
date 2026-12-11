"""Fill the Kontrolregler template with test inputs, recalc in LibreOffice, compare with scipy."""
import sys, shutil, subprocess, itertools, openpyxl, pandas as pd
from scipy.stats import norm
tpl=sys.argv[1]
wb=openpyxl.load_workbook(tpl); ws=wb['Ver1.1']
rows=[r for r in range(6,103) if isinstance(ws.cell(r,11).value,str) and ws.cell(r,11).value.startswith('=1-(NORMDIST')]
cases=list(itertools.product([2.0,2.5,3.0,3.5,4.0],[1,2,3],[0.5,1,2,3,4,5]))
cases=cases[:len(rows)]
for r,(k,n,s) in zip(rows,cases):
    ws.cell(r,3).value=100; ws.cell(r,4).value=1.0; ws.cell(r,5).value=s+1.65
    ws.cell(r,7).value=0; ws.cell(r,9).value=n; ws.cell(r,10).value=k
wb.save('out/excel_in.xlsx')
subprocess.run(['soffice','--headless','--calc','--convert-to','xlsx','--outdir','out/recalc','out/excel_in.xlsx'],check=True,capture_output=True)
v=openpyxl.load_workbook('out/recalc/excel_in.xlsx',data_only=True)['Ver1.1']
inside=lambda k,d: norm.cdf(k-d)-norm.cdf(-k-d)
out=[]
for r,(k,n,s) in zip(rows,cases):
    out.append(dict(row=r,k=k,n=n,shift=s,se_xl=v.cell(r,8).value,pfr_xl=v.cell(r,11).value,ped_xl=v.cell(r,12).value,
        pfr_ref=1-inside(k,0)**n,ped_ref=1-inside(k,s)**n))
d=pd.DataFrame(out)
d['pfr_pp']=(d.pfr_xl-d.pfr_ref)*100; d['ped_pp']=(d.ped_xl-d.ped_ref)*100; d['se_diff']=d.se_xl-d['shift']
# combined columns M/N on the first row of each analyte block
comb=[]
for r in rows:
    m=v.cell(r,13).value
    if m is not None:
        blk=[x for x in out if r<=x['row']<=r+2]
        cp=1;cd=1
        for x in blk: cp*=1-x['pfr_ref']; cd*=1-x['ped_ref']
        comb.append(dict(row=r,pfr_comb_pp=(m-(1-cp))*100,ped_comb_pp=(v.cell(r,14).value-(1-cd))*100))
c=pd.DataFrame(comb)
d.to_csv('out/excel_compare.csv',index=False); c.to_csv('out/excel_combined_compare.csv',index=False)
print('excel rows tested',len(d),' max|Pfr diff| pp',d.pfr_pp.abs().max(),' max|Ped diff| pp',d.ped_pp.abs().max(),' max|SE diff|',d.se_diff.abs().max())
print('combined blocks',len(c),' max',c.abs().max().to_dict())
