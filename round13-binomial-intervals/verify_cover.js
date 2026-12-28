// Independent certificate checker: exact integer binomials and inverse images of intervals.
const fs=require('fs'),path=require('path');
const D=JSON.parse(fs.readFileSync(path.join(__dirname,'cover_results.json'))),R=D.records;
const prime=p=>{if(p<2)return false;for(let d=2;d*d<=p;d++)if(p%d===0)return false;return true;};
const choose=(n,k)=>{let c=1n;for(let i=1;i<=k;i++){c*=BigInt(n-i+1);if(c%BigInt(i))throw Error('division');c/=BigInt(i);}return c;};
const C=Array.from({length:D.maxL+1},(_,l)=>choose(2*l,l));
function inverse(a,p){let b=p,u=1,v=0;while(b){let q=Math.floor(a/b);[a,b]=[b,a-q*b];[u,v]=[v,u-q*v];}if(a!==1)throw Error('nonunit');return (u%p+p)%p;}
function check(p,L,lo,hi){
 const seen=new Uint8Array(p);let left=p-1;
 for(let l of L){
  if(!Number.isInteger(l)||l<0||2*l>=p)throw Error('bad index');
  let b=Number(C[l]%BigInt(p));let inv=inverse(b,p),x=inv*lo%p;
  // Inverse map sends every integer v in the open target interval to the
  // unique nonzero multiplier a with a*C_l = v mod p.
  for(let v=lo;v<=hi;v++){
   if(!seen[x]){seen[x]=1;left--;}
   x+=inv;if(x>=p)x-=p;
  }
 }
 if(left!==0)throw Error('uncovered '+[p,left]);
}
let expected=[];for(let p=43;p<=R.at(-1).p;p++)if(prime(p))expected.push(p);
if(expected.join(',')!==R.map(r=>r.p).join(',')||D.failed.length)throw Error('prime coverage');
let total=0,t=Date.now(),n=0;
for(let r of R){
 let p=r.p;
 check(p,r.ls1,Math.floor(p/4)+1,Math.floor(p/2));
 check(p,r.ls2,Math.floor(p/2)+1,Math.floor(3*p/4));
 total+=p-1;n++;
 if(n%1000===0)console.log('verified',n,p,Date.now()-t);
}
let res={primes:n,maxPrime:R.at(-1).p,multipliers:total,intervalCases:2*total,maxIndex:D.maxL,elapsed:Date.now()-t};
console.log('PASS',JSON.stringify(res));fs.writeFileSync(path.join(__dirname,'verified_cover.json'),JSON.stringify(res,null,2));
