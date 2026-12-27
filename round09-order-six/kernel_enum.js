// Enumerate all E-kernel extensions of a normalized E-image; test F supports.
const fs=require('fs'),path=require('path');
const cases=JSON.parse(fs.readFileSync(path.join(__dirname,'order6_results.json'))).records.filter(x=>x.status==='survives');
const W=new Uint8Array(8192);for(let i=1;i<W.length;i++)W[i]=W[i>>1]+(i&1);
const supp=new Uint8Array(16384),mul2=new Uint16Array(16384);
for(let x=0;x<16384;x++){let s=0,z=0;for(let j=0;j<7;j++){let a=x>>(2*j)&3;if(a)s|=1<<j;z|=([0,2,3,1][a])<<(2*j);}supp[x]=s;mul2[x]=z;}
function span(rows){let S=[0];for(let x of rows){let old=S.slice();for(let a of [x,mul2[x],x^mul2[x]])for(let y of old)S.push(y^a);}return S;}
function pts(k){return Array.from({length:4**k},(_,i)=>i).filter(x=>x===0||(x<mul2[x]&&x<(x^mul2[x])));}
function* multisets(A,k,start=0,r=[]){if(k===0){yield r;return;}for(let j=start;j<A.length;j++)yield* multisets(A,k-1,j,[...r,A[j]]);}
function* rref(n,k,p=[],start=0){
 if(k===0){
  let free=[];for(let i=0;i<p.length;i++)for(let j=p[i]+1;j<n;j++)if(!p.includes(j))free.push([i,j]);
  for(let m=0;m<4**free.length;m++){let R=p.map(j=>1<<(2*j));for(let h=0;h<free.length;h++){let [i,j]=free[h];R[i]|=(m>>(2*h)&3)<<(2*j);}yield R;}return;
 }
 for(let j=start;j<=n-k;j++)yield* rref(n,k-1,[...p,j],j+1);
}
function masks(n,k){return Array.from({length:1<<n},(_,i)=>i).filter(x=>W[x]===k);}
function test(S,n,k){
 if(k<=0)return true;if(k>n)return false;
 let count=0;for(let x of S)count+=x;
 if(count<2**k-1)return false;
 for(let J of masks(n,n-k+1)){let ok=false;for(let u=J;u;u=(u-1)&J)if(S[u]){ok=true;break;}if(!ok)return false;}
 if(k>=2)for(let J of masks(n,n-k+2)){let ok=false,v=[];for(let u=J;u;u=(u-1)&J)if(S[u])v.push(u);
  outer:for(let i=0;i<v.length;i++)for(let j=0;j<i;j++)if(S[v[i]^v[j]]){ok=true;break outer;}
  if(!ok)return false;
 }return true;
}
function run(r){
 let {a,b,c,d,k,l,u,v}=r,n=a+b+c+d,m=a+b,alpha=(1<<a)-1,im=Array.from({length:1<<(a+c)},(_,x)=>(x&alpha)|((x&~alpha)<<b));
 let wtF=x=>6*W[x&alpha]+3*W[(x>>a)&((1<<b)-1)]+2*W[(x>>(a+b))&((1<<c)-1)]+W[x>>(a+b+c)];
 let wtE=x=>W[x]+W[x&alpha];
 const F=Array.from({length:1<<n},(_,s)=>s).filter(s=>wtF(s)>=9);
 const bad=Array.from({length:1<<m},(_,t)=>F.filter(s=>wtF(s)+2*wtE(t)-4*wtE(t&s)<9));
 let counts={images:0,validImages:0,kernels:0,validKernels:0,distinctProfiles:0,pass:0},seen=new Set(),examples=[];
 for(let columns of multisets(pts(u),a-u)){
  counts.images++;let rows=Array.from({length:u},(_,i)=>1<<(2*i));
  for(let j=0;j<columns.length;j++)for(let i=0;i<u;i++)rows[i]|=(columns[j]>>(2*i)&3)<<(2*(u+j));
  let V=span(rows);if(V.slice(1).some(x=>W[supp[x]]<3))continue;counts.validImages++;
  for(let ext of rref(m-u,l-2*u)){
   counts.kernels++;
   let R=rows.concat(ext.map(x=>x<<(2*u))),Z=span(R),U=new Uint8Array(1<<m),ok=true;
   for(let x of Z.slice(1)){let t=supp[x];if(wtE(t)<5){ok=false;break;}U[t]=1;}
   if(!ok)continue;counts.validKernels++;
   let key=U.join('');if(seen.has(key))continue;seen.add(key);counts.distinctProfiles++;
   let S=new Uint8Array(1<<n);for(let s of F)S[s]=1;
   for(let t=1;t<U.length;t++)if(U[t])for(let s of bad[t])S[s]=0;
   if(!test(S,n,k-v)||!test(Uint8Array.from(im,s=>S[s]),a+c,v))continue;
   counts.pass++;
   if(examples.length<3)examples.push({rows:R,allowedF:[...S].reduce((s,x,i)=>(x&&s.push(i),s),[])});
  }
 }
 return {params:[a,b,c,d,k,l,u,v],counts,examples};
}
let out=[];for(let r of cases){let t=Date.now(),x=run(r);x.ms=Date.now()-t;out.push(x);console.log(JSON.stringify({params:x.params,counts:x.counts,ms:x.ms}));fs.writeFileSync(path.join(__dirname,'kernel_enum_results.json'),JSON.stringify(out,null,2));}
