// Independent verifier: fixed-modulus Frobenius matrix + gcd-degree identities.
// No DDF or quotient removal; coefficients from Pascal binomial recursion.
const fs=require('fs'),path=require('path');
const R=JSON.parse(fs.readFileSync(path.join(__dirname,'upper_band_results.json'))).records;
const choose=(n,k)=>{let b=1n;for(let i=1;i<=k;i++)b=b*BigInt(n-i+1)/BigInt(i);return b;};
const C=Array.from({length:128},(_,k)=>{let b=choose(2*k,k);if(b*b%BigInt(k+1))throw Error('integrality');return b*b/BigInt(k+1);});
function verify(n,p,D){
 if(p<2||Array.from({length:Math.floor(Math.sqrt(p))-1},(_,i)=>i+2).some(d=>p%d===0))throw Error('not prime');
 const mod=x=>((x%p)+p)%p;
 const inverses=Array.from({length:p},(_,x)=>{if(!x)return 0;for(let y=1;y<p;y++)if(x*y%p===1)return y;throw Error('inverse');});
 const trim=a=>{while(a.length&&!a.at(-1))a.pop();return a;};
 let f=C.slice(0,n+1).map(v=>Number(v%BigInt(p)));if(!f[n])throw Error('degree loss');
 f=f.map(v=>v*inverses[f[n]]%p);
 function remainder(a,b){a=a.slice();while(trim(a).length>=b.length){let j=a.length-b.length,c=a.at(-1)*inverses[b.at(-1)]%p;for(let i=0;i<b.length;i++)a[i+j]=mod(a[i+j]-c*b[i]);}return a;}
 function gcdDegree(a,b){a=trim(a.slice());b=trim(b.slice());while(b.length){let z=remainder(a,b);a=b;b=z;}return a.length-1;}
 if(gcdDegree(f,f.slice(1).map((v,i)=>v*(i+1)%p))!==0)throw Error('not squarefree');
 // Column i is x^(p*i) modulo f. Iterate multiplication by x directly.
 const cols=[];let v=new Int32Array(n);v[0]=1;
 for(let k=0;k<=(n-1)*p;k++){
  if(k%p===0)cols.push(v.slice());
  const top=v[n-1];for(let j=n-1;j>0;j--)v[j]=mod(v[j-1]-top*f[j]);
  v[0]=mod(-top*f[0]);
 }
 if(cols.length!==n)throw Error('matrix');
 let x=new Int32Array(n);x[1]=1;
 let degs=[];
 for(let k=1;k<=Math.floor(n/2);k++){
  let y=new Int32Array(n);
  for(let i=0;i<n;i++)if(x[i])for(let j=0;j<n;j++)y[j]+=x[i]*cols[i][j];
  for(let j=0;j<n;j++)y[j]%=p;x=y;
  let h=Array.from(x);h[1]=mod(h[1]-1);
  const g=gcdDegree(f,h);
  const expected=D.filter(d=>k%d===0).reduce((s,d)=>s+d,0);
  if(g!==expected)throw Error('Frobenius degree mismatch '+[n,p,k,g,expected]);
  let remaining=g-degs.filter(d=>k%d===0).reduce((s,d)=>s+d,0);
  if(remaining<0||remaining%k)throw Error('degree inversion');
  while(remaining){degs.push(k);remaining-=k;}
 }
 let left=n-degs.reduce((a,b)=>a+b,0);if(left>0)degs.push(left);
 if(degs.sort((a,b)=>a-b).join(',')!==D.slice().sort((a,b)=>a-b).join(','))throw Error('factor list');
}
let covered=0,certificates=0,degreeCases=0;
let expected=[];
for(let n=13;n<=127;n+=2){let r=Math.floor(Math.log2(n));if(n-2**r>=5)expected.push(n);}
if(R.map(r=>r.n).join(',')!==expected.join(','))throw Error('range coverage');
for(let r of R){
 let targets=[];for(let k=2**(r.r-1)+1;k<=Math.floor(r.n/2);k++)if(k%2)targets.push(k);
 if(targets.join(',')!==r.targets.join(','))throw Error('target coverage');
 degreeCases+=targets.length;
 for(let c of r.certs){verify(r.n,c.p,c.degrees);certificates++;
  let possible=new Set([0]);for(let d of c.degrees)for(let x of [...possible])possible.add(x+d);
  targets=targets.filter(d=>possible.has(d));
 }
 if(targets.length||r.remaining.length)throw Error('unresolved degree');
 covered++;
}
const result={covered,certificates,degreeCases,unresolved:0,nMax:127};
console.log('PASS independent exact modular certificates',JSON.stringify(result));
fs.writeFileSync(path.join(__dirname,'verified_upper_band.json'),JSON.stringify(result,null,2));
