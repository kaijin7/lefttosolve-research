// Necessary cyclic graph subcodes for order 16 on a [38,19,9] binary code.
const fs=require('fs'),path=require('path');
const W=new Uint8Array(65536);for(let x=1;x<W.length;x++)W[x]=W[x>>1]+(x&1);
const rot=x=>((x<<1)&65535)|(x>>>15);
const N=x=>x^rot(x);
function np(x,k){while(k--)x=N(x);return x;}
const result=[];
for(let s of [15,16]){
 const q=20-s,dim=s-4;
 const basis=Array.from({length:dim},(_,i)=>np(1<<i,q));
 let A=[0];for(let v of basis)A.push(...A.map(x=>x^v));
 if(new Set(A).size!==2**dim)throw Error('basis rank');
 // Choose x with first local coordinate t^q. Any second coordinate in t^q R
 // has unique representation sum r_i x^i t^q, modulo t^(16-q).
 // Graph of all cyclic multiples of this x.
 const input=Array.from({length:A.length-1},(_,i)=>i+1).sort((i,j)=>W[A[i]]-W[A[j]]);
 let survives=[],hist={};
 for(let y of A){
  let B=[0],z=y;for(let i=0;i<dim;i++){B.push(...B.map(x=>x^z));z=rot(z);}
  let min=32;
  for(let i of input){let w=W[A[i]]+W[B[i]];if(w<min)min=w;if(min<10)break;}
  hist[min]=(hist[min]||0)+1;if(min>=10)survives.push({y,min});
 }
 let r={s,q,dim,choices:A.length,survives,hist};result.push(r);console.log(JSON.stringify({s,q,dim,choices:A.length,survivors:survives.length,hist}));
}
fs.writeFileSync(path.join(__dirname,'order16_results.json'),JSON.stringify(result,null,2));
