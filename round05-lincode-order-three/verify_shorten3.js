const fs=require('fs'),path=require('path');
const src=fs.readFileSync(path.join(__dirname,'shorten45.js'),'utf8').split('let out=[];')[0];
// Generic recursive systematic-span enumeration, distinct from pair/triple test.
eval(src+`
let results=[];
for(let rec of R.records.filter(r=>r.results.some(x=>x.status==='excluded'))){
 let labels=[...rec.F.A,...rec.F.B,...rec.F.C];
 let fwords=Fm.map(s=>{let t=0;for(let i=0;i<11;i++)if(s>>i&1)t^=labels[i];return [s,3*wt[s]+wt[t]];});
 let allowed=new Uint8Array(2048);for(let u=1;u<2048;u++)if(wt[u]>=5&&fwords.every(([s,b])=>b+2*wt[u]-4*wt[s&u]>=9))allowed[u]=1;
 for(let q of rec.results.filter(x=>x.status==='excluded')){
 let res=solve(allowed,q.J,3,Date.now()+30000);
 if(res.status!=='excluded')throw Error(JSON.stringify(res));
 console.log('PASS',rec.index,q.J,res);
 results.push({index:rec.index,J:q.J,...res});
 }
}
if(results.length!==2)throw Error('wrong count');
fs.writeFileSync(path.join(__dirname,'verified_shorten3.json'),JSON.stringify(results,null,2));
`);
