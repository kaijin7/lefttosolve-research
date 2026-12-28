// Exact modular factor-degree sieve for Q_n = sum binom(2k,k)^2/(k+1) X^k.
// If reduction is squarefree and has unchanged degree, any rational factor
// degree is a subset sum of the finite-field irreducible factor degrees.
const fs=require('fs'),path=require('path');
const prime=p=>p>=2&&Array.from({length:Math.floor(Math.sqrt(p))-1},(_,i)=>i+2).every(d=>p%d);
let C=[1n],bin=1n;
for(let k=1;k<=127;k++){bin=bin*BigInt(4*k-2)/BigInt(k);let a=bin*bin;if(a%BigInt(k+1))throw Error('integer coefficient');C.push(a/BigInt(k+1));}
function work(n,p){
 const mod=x=>((x%p)+p)%p;
 const inv=new Int32Array(p);inv[1]=1;for(let i=2;i<p;i++)inv[i]=mod(-Math.floor(p/i)*inv[p%i]);
 const trim=a=>{while(a.length&&a.at(-1)===0)a.pop();return a;};
 const monic=a=>{a=trim(a);if(!a.length)return a;let c=inv[a.at(-1)];return a.map(x=>x*c%p);};
 function rem(a,b){a=a.slice();let t=inv[b.at(-1)];for(let i=a.length-b.length;i>=0;i--){let c=a[i+b.length-1]*t%p;if(c)for(let j=0;j<b.length;j++)a[i+j]=mod(a[i+j]-c*b[j]);}return trim(a);}
 function gcd(a,b){while(b.length){let r=rem(a,b);a=b;b=r;}return monic(a);}
 function divide(a,b){a=a.slice();let q=Array(a.length-b.length+1).fill(0);let t=inv[b.at(-1)];for(let i=q.length-1;i>=0;i--){let c=a[i+b.length-1]*t%p;q[i]=c;if(c)for(let j=0;j<b.length;j++)a[i+j]=mod(a[i+j]-c*b[j]);}if(trim(a).length)throw Error('division');return trim(q);}
 function mul(a,b,f){if(!a.length||!b.length)return [];let z=Array(a.length+b.length-1).fill(0);for(let i=0;i<a.length;i++)if(a[i])for(let j=0;j<b.length;j++)z[i+j]+=a[i]*b[j];for(let i=0;i<z.length;i++)z[i]%=p;return rem(z,f);}
 function pow(a,k,f){let x=[1];while(k){if(k&1)x=mul(x,a,f);k>>=1;if(k)a=mul(a,a,f);}return x;}
 let f=C.slice(0,n+1).map(x=>Number(x%BigInt(p)));if(f.at(-1)===0)return null;f=monic(f);
 if(gcd(f,f.slice(1).map((v,i)=>v*(i+1)%p)).length>1)return null;
 let g=f,x=[0,1],degrees=[];
 for(let d=1;g.length-1>=2*d;d++){
  x=pow(x,p,g);
  let h=x.slice();while(h.length<2)h.push(0);h[1]=mod(h[1]-1);
  let b=gcd(g,trim(h)),m=b.length-1;if(m%d)throw Error('DDF');
  for(let i=0;i<m;i+=d)degrees.push(d);
  if(m){g=divide(g,b);if(g.length>1)x=rem(x,g);}
 }
 if(g.length>1)degrees.push(g.length-1);
 if(degrees.reduce((a,b)=>a+b,0)!==n)throw Error('degree sum');
 return degrees;
}
let records=[],started=Date.now(),limit=60000;
for(let n=13;n<=127;n+=2){
 let r=Math.floor(Math.log2(n)),m=n-2**r;if(m<5)continue;
 let targets=Array.from({length:Math.floor(n/2)-2**(r-1)},(_,j)=>2**(r-1)+1+j).filter(j=>j%2);
 if(!targets.length)continue;let remaining=targets.slice(),certs=[],tries=0;
 for(let p=2;p<=601;p++)if(prime(p)){
  if(Date.now()-started>limit)break;
  tries++;let D=work(n,p);if(!D)continue;
  let mask=1n;for(let d of D)mask|=mask<<BigInt(d);
  let R=remaining.filter(k=>(mask>>BigInt(k))&1n);
  if(R.length<remaining.length){certs.push({p,degrees:D,eliminated:remaining.filter(k=>!R.includes(k))});remaining=R;}
  if(!remaining.length)break;
 }
 records.push({n,r,m,targets,certs,remaining,tries});
 console.log(n,targets.length,remaining.length,certs.map(c=>c.p).join(','));
 fs.writeFileSync(path.join(__dirname,'upper_band_results.json'),JSON.stringify({records,elapsed:Date.now()-started},null,2));
 if(Date.now()-started>limit)break;
}
console.log('DONE',records.length,records.filter(r=>!r.remaining.length).length,'degree cases',records.reduce((s,r)=>s+r.targets.length,0),'remaining',records.reduce((s,r)=>s+r.remaining.length,0));
