// Standalone second implementation: cyclic polynomial multiplication,
// direct binary weights, projective-line enumeration of the GF4 subspaces.
const fs=require('fs'),path=require('path');
const W=Uint8Array.from({length:4096},(_,i)=>i.toString(2).replace(/0/g,'').length);
function shift(a){return ((a<<1)&63)^((a&32)?9:0);}
function mul(a,b){let c=0;for(let i=0;i<6;i++){if(b>>i&1)c^=a;a=shift(a);}return c;}
const M=Array.from({length:64},(_,a)=>Uint8Array.from({length:64},(_,b)=>mul(a,b)));
let powers=[1];for(let i=1;i<63;i++)powers.push(M[3][powers[i-1]]);
if(new Set(powers).size!==63||M[3][powers[62]]!==1)throw Error('field');
const emb=Array.from({length:64},(_,a)=>a^(a<<3));
const masks=emb.map(a=>(a&73?1:0)|(a&146?2:0)|(a&292?4:0));
const mult2=x=>{let z=0;for(let i=0;i<4;i++)z|=([0,2,3,1][(x>>(2*i))&3])<<(2*i);return z;};
const scale=(x,a)=>a===1?x:a===2?mult2(x):x^mult2(x);
const ex=x=>{let z=0;for(let i=0;i<4;i++)z|=([0,3,6,5][(x>>(2*i))&3])<<(3*i);return z;};
const pts=Array.from({length:255},(_,i)=>i+1).filter(x=>x<mult2(x)&&x<(x^mult2(x)));
if(pts.length!==85)throw Error('projective points');
let spaces2=new Map();
for(let a of pts)for(let b of pts)if(a<b){
 let A=[0,a,mult2(a),a^mult2(a)],B=[0,b,mult2(b),b^mult2(b)];
 let v=A.flatMap(x=>B.map(y=>x^y)).sort((x,y)=>x-y);
 if(new Set(v).size!==16||v.slice(1).some(x=>W[ex(x)]<4))continue;
 spaces2.set(v.join(','),v.map(ex));
}
const spaces3=[];
for(let h of pts){
 let good=[];
 for(let v=0;v<256;v++){
  let d=0;for(let i=0;i<4;i++){
   let a=(h>>(2*i))&3,b=(v>>(2*i))&3;
   if(a&&b)d^=a===1?b:a===2?[0,2,3,1][b]:[0,3,1,2][b];
  }if(!d)good.push(ex(v));
 }
 if(good.slice(1).every(s=>W[s]>=4))spaces3.push(good);
}
if(spaces2.size!==279||spaces3.length!==27)throw Error('space count');
let fs0=[];
for(let h=1;h<16;h++)fs0.push({k:3,S:Array.from({length:16},(_,i)=>i).filter(i=>!(W[i&h]%2))});
for(let h=1;h<16;h++)fs0.push({k:1,S:[0,h]});
function rep(x){return (x&1?7:0)|(x&2?56:0)|(x&4?448:0)|(x&8?3584:0);}
let tested=0,inner=0,e0pass=0,optimistic=0,full=0,checks=0;
let e0hist={},badOptimistic=[],surv=[];
for(let t=2;t<64;t++)for(let i=0;i<7;i++)for(let j=0;j<7;j++)for(let k=0;k<7;k++){
 tested++;
 let e=[0,i,j,k],c=[1,powers[i],powers[j],powers[k]];
 let support=new Uint8Array(4096),good=true;
 // Test actual messages rather than scalar coset-weight formula.
 outer:for(let a=0;a<64;a++)for(let b=0;b<64;b++)if(a||b){
   let v=[a,M[b][c[1]],M[a^b][c[2]],M[a^M[t][b]][c[3]]];
   if(v.reduce((s,x)=>s+W[emb[x]],0)<10){good=false;break outer;}
   support[masks[v[0]]|(masks[v[1]]<<3)|(masks[v[2]]<<6)|(masks[v[3]]<<9)]=1;
 }
 if(!good)continue;inner++;
 const us=Array.from({length:4096},(_,i)=>i).filter(i=>support[i]);
 const cache=new Int8Array(4096);cache.fill(-1);cache[0]=0;
 function need(s){
  if(cache[s]>=0)return cache[s];
  let w=3*W[s],m=w;
  for(let u of us){m=Math.min(m,w+2*W[u]-4*W[u&s]);if(m<7)break;}
  checks++;return cache[s]=Math.max(0,9-m);
 }
 const g2=[...spaces2.values()].filter(S=>S.every(s=>need(s)===0));
 e0hist[g2.length]=(e0hist[g2.length]||0)+1;
 if(!g2.length)continue;e0pass++;
 let g3=spaces3.filter(S=>S.every(s=>need(s)===0));
 let flag=false,actual=false;
 for(let f of fs0)for(let G of f.k===3?g2:g3){
  let needs=f.S.map(s=>Math.max(...G.map(u=>need(rep(s)^u))));
  if(needs.some(n=>n>2))continue;flag=true;
  // Directly enumerate all assignments to a basis and check linearity
  // by extending the mapping over the entire subspace.
  let b=[],span=[0];for(let s of f.S)if(!span.includes(s)){b.push(s);span.push(...span.map(x=>x^s));}
  for(let map=0;map<4**f.k;map++){
   let ok=true;
   for(let m=0;m<span.length;m++){
    let v=0;for(let h=0;h<f.k;h++)if(m>>h&1)v^=(map>>(2*h))&3;
    if(W[v]<needs[f.S.indexOf(span[m])]){ok=false;break;}
   }
   if(ok){actual=true;break;}
  }
 }
 if(flag){optimistic++;badOptimistic.push([t,e]);}
 if(actual){full++;surv.push([t,e]);}
}
const result={tested,inner,e0pass,optimistic,full,e0hist,checks,badOptimistic,surv};
console.log(JSON.stringify(result));
if(tested!==21266||inner!==6648||e0pass!==240||full!==0)throw Error('independent verification mismatch');
fs.writeFileSync(path.join(__dirname,'verified_order9.json'),JSON.stringify(result,null,2));
