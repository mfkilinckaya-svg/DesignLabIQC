// Tool's own (compiled HTML) functions: Westgard anchors and reproduction of results/final_TEa_and_rules.csv
const fs=require('fs');const [htmlPath,csvPath,outDir]=process.argv.slice(2);
const html=fs.readFileSync(htmlPath,'utf8');
const hs=html.indexOf('function Xme('), he=html.indexOf('function Tv(e)');
const T=new Function('const jB=.5723649429247001;'+html.slice(hs,he)+'\nreturn {pfr:Qb,ped:Os};')();
const A=[ // rule k, N, shift, published value, source note
 [2,1,0,0.05,'W-L4/L15'],[2,2,0,0.09,'W-L15'],[2,3,0,0.14,'W-L15'],[2,4,0,0.18,'W-L4/L15'],
 [3,1,0,0.0026,'W-L4 (normal table)'],
 [3,1,1,0.028,'W-L4 (likely typo for 0.0228)'],[3,1,2,0.1587,'W-L4'],[3,1,3,0.50,'W-L4'],[3,1,4,0.8413,'W-L4'],[3,1,5,0.9772,'W-L4'],[3,1,6,0.9989,'W-L4'],
 [2,1,3,0.83,'W-L4'],[4,1,3,0.16,'W-L4']];
let o='rule,N,shift_SD,published,tool,diff_pp,source\n';
for(const [k,n,s,p,src] of A){const t=s===0?T.pfr(k,n):T.ped(k,n,s);o+=`1_${k}s,${n},${s},${p},${t.toFixed(5)},${((t-p)*100).toFixed(3)},${src}\n`;}
fs.writeFileSync(outDir+'/westgard_anchors.csv',o);console.log(o);
// panel reproduction
const CV={'Leukocytes':[2.38,1.89,1.75],'Erythrocytes':[1.08,0.77,0.73],'Hemoglobin':[1.04,0.70,0.65],'Hematocrit':[1.60,1.13,1.11],'MCV':[1.07,0.83,0.81],'MCH':[1.05,0.88,0.75],'MCHC':[1.41,1.13,1.04],'RDW-CV':[0.94,0.72,0.65],'Platelets':[4.24,2.47,1.56],'Platelets fluorescent':[2.29,3.49,1.94],'MPV':[2.42,1.63,1.25],'Neutrophils abs.':[3.40,2.74,2.49],'Lymphocytes abs.':[3.51,2.74,2.14],'Monocytes abs.':[8.16,7.43,5.71],'Eosinophils abs.':[6.71,6.71,6.92],'Basophils abs.':[4.48,3.42,3.04],'Reticulocytes':[3.51,3.43,4.76],'Reticulocyte hemoglobin':[1.10,1.15,1.45]};
const lines=fs.readFileSync(csvPath,'utf8').trim().split('\n');let p='analyte,TEa,sigma_pub,sigma_tool,pfr_pub,pfr_tool,ped_pub,ped_tool\n';
for(const L of lines.slice(1)){const c=L.split(',');const a=c[0],tea=+c[1],K=[+c[3],+c[4],+c[5]],N=[+c[6],+c[7],+c[8]];const cv=CV[a];
 let kp=1,km=1;for(let i=0;i<3;i++){kp*=1-T.pfr(K[i],N[i]);const sh=tea/cv[i]-1.65;km*=1-(sh>0?T.ped(K[i],N[i],sh):0);}
 const sig=tea/Math.max(...cv);p+=`${a},${tea},${c[9]},${sig.toFixed(2)},${c[10]},${((1-kp)*100).toFixed(2)},${c[11]},${((1-km)*100).toFixed(1)}\n`;}
fs.writeFileSync(outDir+'/panel_reproduction.csv',p);console.log(p);
