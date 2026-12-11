// Evaluate DesignLabIQC's own statistics code (JSX source and compiled HTML bundle) on a grid.
const fs=require('fs');
const [jsxPath,htmlPath,outPath]=process.argv.slice(2);
const jsx=fs.readFileSync(jsxPath,'utf8');
const s=jsx.indexOf('const LN_GAMMA_HALF'), e=jsx.indexOf('// Sigma bands');
const J=new Function(jsx.slice(s,e)+'\nreturn {falseRejection,errorDetection,combine};')();
const html=fs.readFileSync(htmlPath,'utf8');
const hs=html.indexOf('function Xme('), he=html.indexOf('function Tv(e)');
const jbm=html.match(/jB=([0-9.e-]+)/);
const H=new Function('const jB='+jbm[1]+';'+html.slice(hs,he)+'\nreturn {falseRejection:Qb,errorDetection:Os};')();
const rows=[];
for(let k10=15;k10<=60;k10++){const k=k10/10;
 for(let n=1;n<=3;n++){
  for(let s4=0;s4<=24;s4++){const sh=s4/4;
   const jx = sh===0?J.falseRejection(k,n):J.errorDetection(k,n,sh);
   const ht = sh===0?H.falseRejection(k,n):H.errorDetection(k,n,sh);
   rows.push([k,n,sh,jx,ht]);}}}
fs.writeFileSync(outPath,'k,n,shift,jsx,html\n'+rows.map(r=>r.join(',')).join('\n'));
console.log('rows',rows.length,'LN_GAMMA_HALF(html)=',jbm[1]);
