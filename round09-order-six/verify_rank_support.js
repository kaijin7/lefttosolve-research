// Independent exact verifier of rank and support-shortening exclusions.
// Weighted ball volumes by explicit support enumeration, not generating functions.
// Quaternary dimension-two support tests by subset-partition dynamic programming.
const fs=require('fs'),path=require('path');
const W=Uint8Array.from({length:8192},(_,i)=>i.toString(2).replace(/0/g,'').length);
const P3={10:[9,5],11:[7,6],12:[7,6]},P2={15:[7],16:[7,8],17:[7,8,9],18:[8,9],19:[9]};
const lists=Array.from({length:14},(_,n)=>Array.from({length:n+1},(_,k)=>Array.from({length:2**n},(_,x)=>x).filter(x=>W[x]===k)));
function weights(ws){return Array.from({length:2**ws.length},(_,x)=>ws.reduce((s,w,i)=>s+(x>>i&1)*w,0));}
const cache=new Map();
function bound(q,ws,k,d){
 if(k<=0)return true;if(k>ws.length)return false;
 let key=[q,k,d,...ws].join(',');if(cache.has(key))return cache.get(key);
 let n=ws.length,ww=weights(ws),r=Math.floor((d-1)/2),ok=true;
 let vol=ww.reduce((s,x,i)=>s+(x<=r?(q-1)**W[i]:0),0);
 if(q**k*vol>q**n)ok=false;
 if(lists[n][n-k+1].some(x=>ww[x]<d))ok=false;
 let dd=Math.ceil(d/Math.max(...ws)),g=0;for(let i=0;i<k;i++)g+=Math.ceil(dd/q**i);
 if(g>n)ok=false;cache.set(key,ok);return ok;
}
function shorten(q,groups,k,d){
 function go(i,ws,h){
  if(h<=0)return true;if(i===groups.length)return bound(q,ws,h,d);
  let [w,n]=groups[i];for(let r=0;r<=n;r++)if(!go(i+1,ws.concat(Array(n-r).fill(w)),h-r))return false;
  return true;
 }return go(0,[],k);
}
function nonzeroSubs(s){let a=[];for(let u=s;u;u=(u-1)&s)a.push(u);return a;}
const sub=Array.from({length:8192},(_,s)=>nonzeroSubs(s));
function dim2(S,J,q){
 const v=sub[J].filter(x=>S[x]);
 if(q===2){for(let i=0;i<v.length;i++)for(let j=i+1;j<v.length;j++)if(S[v[i]^v[j]])return true;return false;}
 for(let A of sub[J]){
  let Z=sub[A].filter(z=>z!==A&&S[A^z]); // nonempty zero sets
  let D=Array.from({length:6},()=>new Set());D[0].add(0);
  for(let h=1;h<=5;h++){
   for(let m of D[h-1])for(let z of Z)if(!(m&z))D[h].add(m|z);
   if(D[h].has(A)&&(h===5||S[A]))return true;
  }
 }
 return false;
}
function dimtest(S,n,k,q){
 if(k<=0)return true;if(k>n)return false;
 if(q===2&&S.reduce((s,x)=>s+x,0)<2**k-1)return false;
 for(let J of lists[n][n-k+1])if(!sub[J].some(x=>S[x]))return false;
 if(k>=2)for(let J of lists[n][n-k+2])if(!dim2(S,J,q))return false;
 return true;
}
function testMixed(r){
 const {a,b,c,d,k,l,u,v}=r,n=a+b+c+d,m=a+b,low=(1<<a)-1;
 const FW=weights([...Array(a).fill(6),...Array(b).fill(3),...Array(c).fill(2),...Array(d).fill(1)]);
 const EW=weights([...Array(a).fill(2),...Array(b).fill(1)]);
 const I=Array.from({length:1<<(a+c)},(_,x)=>(x&low)|((x&~low)<<b));
 let F=Uint8Array.from(FW,x=>+(x>=9)),E=Uint8Array.from(EW,x=>+(x>=5));
 const ftest=S=>dimtest(S,n,k-v,2)&&dimtest(Uint8Array.from(I,x=>S[x]),a+c,v,2);
 const etest=S=>dimtest(S,m,l-u,4)&&dimtest(S.subarray(0,1<<a),a,u,4);
 const compatible=(s,t)=>FW[s]+2*EW[t]-4*EW[s&t]>=9;
 const counts=[];
 for(;;){
  let before=[F.reduce((s,x)=>s+x,0),E.reduce((s,x)=>s+x,0)];counts.push(before);
  if(!ftest(F)||!etest(E))return {status:'excluded',counts};
  for(let s=1;s<F.length;s++)if(F[s]){
   let T=E.map((z,t)=>z&&compatible(s,t)?1:0);if(!etest(T))F[s]=0;
  }
  if(!ftest(F))return {status:'excluded',counts};
  for(let t=1;t<E.length;t++)if(E[t]){
   let T=F.map((z,s)=>z&&compatible(s,t)?1:0);if(!ftest(T))E[t]=0;
  }
  if(F.reduce((s,x)=>s+x,0)===before[0]&&E.reduce((s,x)=>s+x,0)===before[1])return {status:'survives',counts};
 }
}
let out=[];
for(let a=1;a<=6;a++)for(let b=0;b<=12;b++)for(let c=0;c<=19;c++){
 let d=38-6*a-3*b-2*c,s=2*a+b,t=3*a+c;if(d<0||!P3[s]||!P2[t])continue;
 let [k,l]=P3[s];
 for(let u=0;u<=Math.floor(l/2);u++)for(let v=0;v<=Math.floor(k/2);v++){
  if(u>Math.max(0,a-2)||v>a+c||!P2[t].includes(2*u+v))continue;
  let r={a,b,c,d,k,l,u,v,r:2*u+v};
  let ok=shorten(4,[[1,a]],u,3)&&shorten(4,[[2,a],[1,b]],l-u,5)&&shorten(2,[[6,a],[2,c]],v,9)&&shorten(2,[[6,a],[3,b],[2,c],[1,d]],k-v,9)&&!(k===9&&v<a-1);
  let ans=ok?testMixed(r):{status:'excluded'};out.push({...r,stage:ok?'supports':'bounds',...ans});
 }
}
const previous=JSON.parse(fs.readFileSync(path.join(__dirname,'order6_results.json'))).records;
const key=x=>[x.a,x.b,x.c,x.d,x.u,x.v].join(',');
if(out.length!==26||previous.length!==26)throw Error('coverage mismatch');
for(let r of out){let p=previous.find(x=>key(x)===key(r));if(!p||p.status!==r.status||p.stage!==r.stage)throw Error('status mismatch '+JSON.stringify(r));}
let counts={};for(let x of out){let k=x.stage+':'+x.status;counts[k]=(counts[k]||0)+1;}
console.log('PASS independently enumerated rank/support cases',counts);
fs.writeFileSync(path.join(__dirname,'verified_rank_support.json'),JSON.stringify({counts,records:out},null,2));
