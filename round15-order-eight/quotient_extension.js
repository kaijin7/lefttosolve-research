// Necessary F/E submodule tests for the two long-block profiles.
// Exact weighted metric, equivariant graph; no assumption on other parts of C.
const fs=require('fs'),path=require('path');
const R=JSON.parse(fs.readFileSync(path.join(__dirname,'quotient8_results.json')));
const W=Uint8Array.from({length:64},(_,x)=>x.toString(2).replace(/0/g,'').length);
const parts=[[4,2],[4,1,1],[2,2,2],[2,2,1,1],[2,1,1,1,1],[1,1,1,1,1,1]];
function ract(x,p){let z=0,i=0;for(let l of p){let m=(1<<l)-1,y=(x>>i)&m;z|=(((y<<1)&m)|(y>>(l-1)))<<i;i+=l;}return z;}
function run(P,L,part){
 let D=P.D,A=P.act,n=D.length;
 let Q=N=>A[N]^N,S=Array.from({length:64},(_,x)=>x^ract(x,part));
 let mask=n-1,shift=Math.log2(n),N=x=>Q(x&mask)|(S[x>>shift]<<shift);
 let ok=x=> (x&mask)!==0 && 2*D[x&mask]+W[x>>shift]>=9;
 let rows=new Map(),checks=0;
 for(let l of new Set(L)){
  let arr=[],seen=new Set();
  for(let x=1;x<n*64;x++){
   if(!ok(x))continue;
   let span=[0],y=x,k=0;
   while(k<l&&y){
    let next=span.map(z=>z^y);
    if(next.some(z=>!ok(z)))break;
    span.push(...next);y=N(y);k++;
   }
   if(k!==l||y!==0)continue;
   // Projection has rank l: every nonzero element has nonzero long syndrome.
   let key=span.slice().sort((a,b)=>a-b).join(',');
   if(seen.has(key))continue;seen.add(key);arr.push(span);
  }
  rows.set(l,arr);
  if(!arr.length)return {pass:false,checks};
 }
 function go(j,span){
  if(j===L.length)return true;
  for(let B of rows.get(L[j])){
   checks++;let V=[],valid=true;
   outer:for(let x of span)for(let y of B.slice(1)){let z=x^y;if(!ok(z)){valid=false;break outer;}V.push(z);}
   if(valid&&go(j+1,span.concat(V)))return true;
  }return false;
 }
 return {pass:go(0,[0]),checks};
}
let results=[],start=Date.now(),deadline=start+45000;
for(let i=0;i<2;i++){
 let shapes=i===0?[[3],[2,1]]:[[4,1],[3,1,1],[2,2,1]];
 for(let L of shapes){
  let stats=[];
  for(let part of parts){
   let count={groups:0,covered:0,passGroups:0,passCodes:0,checks:0,unknown:false};
   for(let P of R[i].profiles){
    if(Date.now()>deadline){count.unknown=true;break;}
    let z=run(P,L,part);count.groups++;count.covered+=P.count;count.checks+=z.checks;
    if(z.pass){count.passGroups++;count.passCodes+=P.count;}
   }
   stats.push({part,...count});console.log(JSON.stringify({L,part,...count}));
   if(count.unknown)break;
  }
  results.push({lengths:R[i].lengths,L,stats});
  fs.writeFileSync(path.join(__dirname,'quotient_extension_results.json'),JSON.stringify(results,null,2));
  if(Date.now()>deadline)break;
 }
 if(Date.now()>deadline)break;
}
