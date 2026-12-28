// Search exact interval covers of all nonzero multipliers, stronger than H1/H2.
const fs=require('fs'),path=require('path');
const N=100000,sieve=new Uint8Array(N+1);
for(let i=2;i*i<=N;i++)if(!sieve[i])for(let j=i*i;j<=N;j+=i)sieve[j]=1;
let R=[],t0=Date.now(),limit=45000,maxL=0,failed=[];
function run(p){
 let h=(p-1)>>1,inv=new Int32Array(h+1);inv[1]=1;
 // Compute central binomial sequence by recurrence without dividing nonunits.
 // Modular inverses up to h require p%i <= i (hence already computed).
 let b=new Int32Array(h+1);b[0]=1;
 let A=Array.from({length:p-1},(_,i)=>i+1),B=A.slice(),ls1=[],ls2=[];
 for(let l=0;l<=h;l++){
  if(l){if(l>1)inv[l]=p-(Math.floor(p/l)*inv[p%l])%p;b[l]=b[l-1]*(4*l-2)%p*inv[l]%p;}
  let c=b[l],a=A.length,e=B.length;
  let q=0;for(let i=0;i<a;i++){let x=A[i],v=x*c%p;if(!(p<4*v&&2*v<p))A[q++]=x;}A.length=q;
  q=0;for(let i=0;i<e;i++){let x=B[i],v=x*c%p;if(!(p<2*v&&4*v<3*p))B[q++]=x;}B.length=q;
  if(A.length<a)ls1.push(l);if(B.length<e)ls2.push(l);
  if(!A.length&&!B.length){maxL=Math.max(maxL,l);return {p,ls1,ls2,last:l};}
 }
 // Some multipliers might not occur as central binomial residues.
 let vals=new Set(b),missing1=A.filter(x=>vals.has(x)),missing2=B.filter(x=>vals.has(x));
 return {p,ls1,ls2,allMissing1:A,allMissing2:B,missing1,missing2,last:h};
}
for(let p=43;p<=N;p++)if(!sieve[p]){
 let r=run(p);R.push(r);if(r.allMissing1||r.allMissing2)failed.push(r);
 if(R.length%500===0){console.log(p,R.length,maxL,failed.length,Date.now()-t0);fs.writeFileSync(path.join(__dirname,'cover_results.json'),JSON.stringify({records:R,maxL,failed,elapsed:Date.now()-t0}));}
 if(Date.now()-t0>limit)break;
}
let res={records:R,maxL,failed,elapsed:Date.now()-t0};
fs.writeFileSync(path.join(__dirname,'cover_results.json'),JSON.stringify(res));
console.log('DONE',R.length,'last prime',R.at(-1)?.p,'maxL',maxL,'exceptions',failed.map(r=>[r.p,r.allMissing1?.length,r.allMissing2?.length,r.missing1?.length,r.missing2?.length]),'ms',res.elapsed);
