const fs=require('fs'),path=require('path');
const R=JSON.parse(fs.readFileSync(path.join(__dirname,'shorten3_results.json')));
const wt=new Uint8Array(2048);for(let i=1;i<2048;i++)wt[i]=wt[i>>1]+(i&1);
const supp=new Uint8Array(4096),tw=new Uint16Array(4096);
for(let v=0;v<4096;v++){let s=0,y=0;for(let j=0;j<6;j++){let a=(v>>(2*j))&3;if(a)s|=1<<j;y|=([0,2,3,1][a])<<(2*j);}supp[v]=s;tw[v]=y;}
const Fm=[];for(let m=1;m<2048;m++)if((wt[m&15]&1)===(wt[(m>>4)&15]&1)&&(wt[m&15]&1)===(wt[m>>8]&1))Fm.push(m);
const start=Date.now(),limit=45000;let calls=0;
function solve(allowed,J,d,budget){
 let all=Array.from({length:2048},(_,i)=>i).filter(x=>(x&J)===x&&wt[x]===d);
 // Try info sets whose first systematic row has few permitted supports.
 function num(m,I){let n=0;for(let s=J^I;;s=(s-1)&(J^I)){n+=allowed[s|m];if(!s)break;}return n;}
 all=all.map(I=>({I,counts:Array.from({length:11},(_,i)=>i).filter(i=>I>>i&1).map(i=>[num(1<<i,I),i]).sort((a,b)=>a[0]-b[0])})).sort((a,b)=>a.counts[0][0]-b.counts[0][0]);
 let infos=0,nodes=0,tries=0,aborted=false;
 for(let {I,counts} of all){
   if(Date.now()>budget){aborted=true;break;}
   infos++;
   const ib=counts.map(x=>1<<x[1]),P=Array.from({length:11},(_,i)=>i).filter(i=>(J^I)>>i&1);
   const bits=new Uint16Array(64);for(let s=1;s<64;s++)bits[s]=bits[s&(s-1)]|(1<<P[31-Math.clz32(s&-s)]);
   const ok=Array.from({length:1<<d},(_,m)=>{let u=0;for(let i=0;i<d;i++)if(m>>i&1)u|=ib[i];return Uint8Array.from(bits,v=>allowed[v|u]);});
   const rows=Array.from({length:d},(_,i)=>Array.from({length:4096},(_,x)=>x).filter(x=>ok[1<<i][supp[x]]));
   if(rows.some(r=>!r.length))continue;
   const canon=(x,mask)=>{for(let i=0;i<6;i++)if(!(mask>>i&1)&&((x>>(2*i))&3)>1)return false;return true;};
   const selected=[];
   function dfs(k,span,mask){
     nodes++;if(k===d)return true;
     let bit=1<<k;
     for(let x of rows[k]){
       tries++;if((tries&65535)===0&&Date.now()>budget){aborted=true;return false;}
       if(!canon(x,mask))continue;
       let good=true;
       for(let z of span)if(!ok[bit|z[1]][supp[x^z[0]]]){good=false;break;}
       if(!good)continue;
       // Every new projective word has coefficient 1 on the last row.
       // To extend later, retain every actual vector in the enlarged span.
       selected.push(x);
       let span2=span.slice();
       for(let z of span)for(let u of [x,tw[x],x^tw[x]])span2.push([z[0]^u,z[1]|bit]);
       if(dfs(k+1,span2,mask|supp[x]))return true;
       selected.pop();if(aborted)return false;
     }
     return false;
   }
   if(dfs(0,[[0,0]],0))return {status:'possible',infos,nodes,tries,info:ib,parity:P,rows:selected};
   if(aborted)break;
 }
 return {status:aborted?'unknown':'excluded',infos,nodes,tries};
}
let out=[];
for(let rec of R.records.filter(r=>r.results.every(a=>a.status==='possible'))){
 let labels=[...rec.F.A,...rec.F.B,...rec.F.C];
 let fwords=Fm.map(s=>{let t=0;for(let i=0;i<11;i++)if(s>>i&1)t^=labels[i];return [s,3*wt[s]+wt[t]];});
 let allowed=new Uint8Array(2048);for(let u=1;u<2048;u++)if(wt[u]>=5&&fwords.every(([s,b])=>b+2*wt[u]-4*wt[s&u]>=9))allowed[u]=1;
 let result={index:rec.index,tests:[]};out.push(result);
 for(let j=0;j<11;j++){
   if(Date.now()-start>limit)break;
   let J=2047^(1<<j);let ans=solve(allowed,J,4,Math.min(start+limit,Date.now()+1000));result.tests.push({J,d:4,...ans});calls++;
   if(ans.status==='excluded')break;
 }
 if(!result.tests.some(a=>a.status==='excluded')&&Date.now()-start<limit){
   let ans=solve(allowed,2047,5,Math.min(start+limit,Date.now()+4500));result.tests.push({J:2047,d:5,...ans});calls++;
   if(ans.status==='possible'){
     console.log('FULL E WITNESS',rec.index,ans);
     fs.writeFileSync(path.join(__dirname,'full_witness.json'),JSON.stringify({F:rec.F,E:ans},null,2));
   }
 }
 console.log('CASE',rec.index,'counts',result.tests.reduce((a,b)=>(a[b.status]=(a[b.status]||0)+1,a),{}),'last',result.tests.at(-1));
 fs.writeFileSync(path.join(__dirname,'shorten45_results.json'),JSON.stringify({calls,elapsed:Date.now()-start,records:out},null,2));
 if(Date.now()-start>limit)break;
}
console.log('DONE',calls,Date.now()-start);
