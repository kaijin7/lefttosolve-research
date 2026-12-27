// Complete order-19 two-cycle family reduces to [I_19|circulant] by swapping blocks if needed.
const fs=require('fs'),path=require('path');
const n=19,N=1<<n,mask=N-1;
const wt=new Uint8Array(N);for(let i=1;i<N;i++)wt[i]=wt[i>>1]+(i&1);
function rot(x,k){return ((x<<k)|(x>>>(n-k)))&mask;}
let seen=new Uint8Array(N);
function orbit(x){
 for(let a=1;a<n;a++){
  let y=0;for(let i=0;i<n;i++)if(x>>i&1)y|=1<<((a*i)%n);
  for(let b=0;b<n;b++)seen[rot(y,b)]=1;
 }
}
function dmin(x,target){
 const r=Array.from({length:n},(_,i)=>rot(x,i));
 let best=1+wt[x];
 if(best<target)return best;
 // Translation symmetry of message supports: normalize one selected bit to zero.
 // Test low message weights early.
 for(let i=1;i<n;i++){let d=2+wt[r[0]^r[i]];best=Math.min(best,d);if(best<target)return best;}
 for(let i=1;i<n;i++)for(let j=i+1;j<n;j++){let d=3+wt[r[0]^r[i]^r[j]];best=Math.min(best,d);if(best<target)return best;}
 // Exact all nonzero linear combinations via Gray code.
 let y=0;
 for(let t=1;t<N;t++){
  const j=31-Math.clz32(t&-t);y^=r[j];
  const d=wt[t^(t>>1)]+wt[y];
  if(d<best){best=d;if(best<target)return best;}
 }
 return best;
}
let count=0,pass9=0,pass8=0,control=null,coverage=0;
for(let x=0;x<N;x++){
 if(seen[x])continue;orbit(x);
 if(wt[x]<7)continue;
 count++;
 if(wt[x]>=8&&dmin(x,9)>=9){pass9++;console.log('WITNESS',x);}
 if(dmin(x,8)>=8){pass8++;if(control===null)control=x;}
}
for(let x=0;x<N;x++)coverage+=seen[x];if(coverage!==N)throw Error('coverage');
console.log({count,pass9,pass8,control,coverage});
if(control===null)throw Error('missing d8 control');
fs.writeFileSync(path.join(__dirname,'p19_circulant_results.json'),JSON.stringify({count,pass9,pass8,control,coverage},null,2));
