// Check compatibility of the degree-six constituent with the cube-fixed part.
const fs=require('fs'),path=require('path');
const data=JSON.parse(fs.readFileSync(path.join(__dirname,'order9_results.json')));
function mul(a,b,m,top){let z=0;while(b){if(b&1)z^=a;b>>=1;a<<=1;if(a&top)a^=m;}return z;}
const M=Array.from({length:64},(_,a)=>Uint8Array.from({length:64},(_,b)=>mul(a,b,73,64)));
const Q=Array.from({length:4},(_,a)=>Uint8Array.from({length:4},(_,b)=>mul(a,b,7,4)));
let pow=[1];for(let i=1;i<63;i++)pow.push(M[pow[i-1]][data.generator]);
const W=new Uint8Array(4096);for(let i=1;i<4096;i++)W[i]=W[i>>1]+(i&1);
const S64=Array.from({length:64},(_,a)=>{let z=a^(a<<3),s=0;for(let i=0;i<3;i++)if(z&((1<<i)|(1<<(i+3))|(1<<(i+6))))s|=1<<i;return s;});
// Under a physical rotation, the three compressed bits rotate cyclically.
// Represent GF4 by the even triple with basis masks 011 and 110.
const S4=[0,3,6,5]; // multiplication by x: 1->2->3->1
function expand4(x){let s=0;for(let j=0;j<4;j++)s|=S4[(x>>(2*j))&3]<<(3*j);return s;}
function scale(x,a){let y=0;for(let j=0;j<4;j++)y|=Q[(x>>(2*j))&3][a]<<(2*j);return y;}
function projectiveRows(k){
 let out=[];
 function choose(p,start){if(p.length===k){let free=[];for(let i=0;i<k;i++)for(let j=p[i]+1;j<4;j++)if(!p.includes(j))free.push([i,j]);
  for(let v=0;v<4**free.length;v++){let r=p.map(j=>1<<(2*j));for(let h=0;h<free.length;h++){let [i,j]=free[h];r[i]|=((v>>(2*h))&3)<<(2*j);}
   let span=[0];for(let x of r){let old=span.slice();for(let a=1;a<4;a++)for(let z of old)span.push(z^scale(x,a));}
   if(span.slice(1).some(x=>W[expand4(x)]<4))continue;
   out.push({r,masks:span.map(expand4)});
  }return;}
  for(let j=start;j<=4-k+p.length;j++)choose([...p,j],j+1);
 }choose([],0);return out;
}
const G2=projectiveRows(2),G3=projectiveRows(3);
console.log('E0 options',G2.length,G3.length);
const fixed=[];
for(let n=1;n<16;n++){let sub=Array.from({length:16},(_,s)=>s).filter(s=>!(W[s&n]&1));fixed.push({dim:3,sub});}
for(let u=1;u<16;u++)fixed.push({dim:1,sub:[0,u]});
function rep(s){let z=0;for(let i=0;i<4;i++)if(s>>i&1)z|=7<<(3*i);return z;}
// Precompute bit masks of all F words incompatible with each U for fixed t=0,1,2.
// Use only S with 3*wt(S)+t>=9; include S=0 for the pure E check separately.
const bad=Array.from({length:4096},()=>new Uint32Array(3*128));
for(let u=1;u<4096;u++){let w=W[u];if(w<5)continue;for(let s=1;s<4096;s++){let v=3*W[s]+2*w-4*W[s&u];for(let t=0;t<3;t++)if(v+t<9)bad[u][128*t+(s>>>5)]|=1<<(s&31);}}
const count={tested:0,withE0:0,withF:0},surv=[],byE0={},start=Date.now();
for(let [t,e] of data.survivors){
 let es=new Uint8Array(4096);const c=e.map(i=>pow[i]);
 for(let a=0;a<64;a++)for(let b=0;b<64;b++)if(a||b){
  const s=S64[M[a][c[0]]]|(S64[M[b][c[1]]]<<3)|(S64[M[a^b][c[2]]]<<6)|(S64[M[a^M[t][b]][c[3]]]<<9);
  if(W[s]<5)throw Error('bad E word');es[s]=1;
 }
 let B=new Uint32Array(384);
 for(let u=1;u<4096;u++)if(es[u])for(let j=0;j<384;j++)B[j]|=bad[u][j];
 const ok=(s,t)=>s===0||(!(B[128*t+(s>>>5)]&(1<<(s&31)))&&3*W[s]+t>=9);
 let opts2=G2.filter(g=>g.masks.every(s=>ok(s,0)));
 count.tested++;byE0[opts2.length]=(byE0[opts2.length]||0)+1;
 if(!opts2.length)continue;count.withE0++;
 const opts3=G3.filter(g=>g.masks.every(s=>ok(s,0)));
 // A fixed part (3 or 1 dimensions on four block bits) has any linear
 // map to two fixed coordinates; test all such maps using a basis.
 let found=null;
 for(let f of fixed){
  const gs=f.dim===3?opts2:opts3;if(!gs.length)continue;
  let basis=[],span=[0];for(let x of f.sub){if(!span.includes(x)){basis.push(x);span.push(...span.map(y=>x^y));}}
  for(let E0 of gs){
   // For each F0 block pattern find the allowed fixed-coordinate weights.
   const minT=span.map(s=>{for(let t=0;t<3;t++)if(E0.masks.every(u=>ok(rep(s)^u,t)))return t;return 3;});
   if(minT.some(t=>t===3))continue;
   for(let a=0;a<4**f.dim;a++){
    let good=true;for(let m=0;m<span.length;m++){let x=0;for(let j=0;j<f.dim;j++)if(m>>j&1)x^=(a>>(2*j))&3;if(W[x]<minT[m]){good=false;break;}}
    if(good){found={f:f.sub,E0:E0.r,map:a};break;}
   }
   if(found)break;
  }
  if(found)break;
 }
 if(found){count.withF++;surv.push({t,e,found});}
}
console.log('RESULT',count,'E0 histogram',byE0,'ms',Date.now()-start);
fs.writeFileSync(path.join(__dirname,'order9_compat_results.json'),JSON.stringify({count,byE0,surv},null,2));
