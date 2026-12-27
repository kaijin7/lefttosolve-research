// Independent check of the four additional order-6 exclusions.
// Projective-line enumeration of quotient extensions, direct binary maps.
const fs=require('fs'),path=require('path');
const W=Uint8Array.from({length:8192},(_,i)=>i.toString(2).replace(/0/g,'').length);
const S4=new Uint8Array(16384),X4=new Uint16Array(16384);
for(let x=0;x<16384;x++){let s=0,y=0;for(let i=0;i<7;i++){let a=x>>(2*i)&3;if(a)s|=1<<i;y|=((a<<1)^((a&2)?7:0))<<(2*i);}S4[x]=s;X4[x]=y;}
function projective(n){return Array.from({length:4**n-1},(_,i)=>i+1).filter(x=>x<X4[x]&&x<(x^X4[x]));}
function line(x){return [0,x,X4[x],x^X4[x]];}
function space(rows){let A=[0];for(let x of rows)A=A.flatMap(y=>line(x).map(z=>y^z));return A;}
function ext(n,h){
 const P=projective(n);if(h===1)return P.map(x=>[x]);
 let seen=new Set(),out=[];
 for(let i=0;i<P.length;i++)for(let j=0;j<i;j++){
  let x=P[i],y=P[j],L=space([x,y]).sort((a,b)=>a-b),key=L.join(',');
  if(seen.has(key))continue;seen.add(key);out.push([x,y]);
 }return out;
}
function* cols(P,n,A=[]){if(!n){yield A;return;}for(let x of P)yield* cols(P,n-1,A.concat(x));}
function subsets(n,k){return Array.from({length:2**n},(_,x)=>x).filter(x=>W[x]===k);}
function shortOK(S,n,k){
 if(k<=0)return true;
 for(let J of subsets(n,n-k+1)){let yes=false;for(let x=J;x;x=(x-1)&J)if(S[x]){yes=true;break;}if(!yes)return false;}
 if(k>=2)for(let J of subsets(n,n-k+2)){
  let V=[];for(let x=J;x;x=(x-1)&J)if(S[x])V.push(x);
  let yes=false;outer:for(let i=0;i<V.length;i++)for(let j=0;j<i;j++)if(S[V[i]^V[j]]){yes=true;break outer;}if(!yes)return false;
 }return true;
}
function rank(A){let B=[];for(let x of A){for(let y of B)x=Math.min(x,x^y);if(x){B.push(x);B.sort((a,b)=>b-a);}}return B.length;}
function exactMap(S,a,b,c,d,k,v){
 let m=a+b,h=c+d,D=k-v,low=(1<<a)-1,allow=Array.from({length:1<<m},(_,x)=>Array.from({length:1<<h},(_,y)=>y).filter(y=>S[x|(y<<m)]));
 let Gs=[];
 if(D===m)Gs.push(Array.from({length:1<<m},(_,x)=>x));
 else if(D===m-1)for(let p=1;p<1<<m;p++)Gs.push(Array.from({length:1<<m},(_,x)=>x).filter(x=>!(W[x&p]&1)));
 else throw Error('unexpected projected dimension');
 let trials=0;
 for(let G of Gs){
  if(G.slice(1).some(x=>!allow[x].length)||G.filter(x=>!(x&~low)).length<2**v)continue;
  let rows=[];for(let x of G.slice(1).sort((x,y)=>allow[x].length-allow[y].length||x-y))if(rank(rows.concat(x))>rows.length)rows.push(x);
  if(rows.length!==D)throw Error('basis');
  function dfs(i,L){
   if(i===D)return L.filter(z=>!((z&((1<<m)-1))&~low)&&!((z>>m)>>c)).length>=2**v;
   for(let y of allow[rows[i]]){
    trials++;let z=rows[i]|(y<<m),T=L.map(x=>x^z);
    if(T.every(x=>S[x])&&dfs(i+1,L.concat(T)))return true;
   }return false;
  }
  if(dfs(0,[0]))return {possible:true,trials};
 }return {possible:false,trials};
}
const result=[];
for(let [a,b,c,d,k,l,u,v] of [[4,2,3,2,9,5,2,3],[4,2,4,0,9,5,2,3],[4,2,4,0,9,5,2,4],[5,2,1,0,7,6,2,3]]){
 let m=a+b,n=m+c+d,low=(1<<a)-1,wtE=x=>W[x]+W[x&low],wtF=x=>6*W[x&low]+3*W[(x>>a)&((1<<b)-1)]+2*W[(x>>m)&((1<<c)-1)]+W[x>>(m+c)];
 let F=Array.from({length:1<<n},(_,x)=>x).filter(x=>wtF(x)>=9);
 let I=Array.from({length:1<<(a+c)},(_,x)=>(x&low)|((x&~low)<<b));
 let bad=Array.from({length:1<<m},(_,t)=>F.filter(s=>wtF(s)+2*wtE(t)-4*wtE(t&s)<9));
 let ex=ext(m-u,l-2*u);
 if(ex.length!==(a===4?85:5797))throw Error('quotient count '+ex.length);
 let count={image:0,kernel:0,profiles:0,shortPass:0,exactPass:0,trials:0},seen=new Set();
 for(let C of cols([0,...projective(u)],a-u)){
  let R=Array.from({length:u},(_,i)=>1<<(2*i));
  for(let j=0;j<C.length;j++)for(let i=0;i<u;i++)R[i]|=(C[j]>>(2*i)&3)<<(2*(u+j));
  if(space(R).slice(1).some(x=>W[S4[x]]<3))continue;count.image++;
  for(let Q of ex){
   count.kernel++;let A=space(R.concat(Q.map(x=>x<<(2*u)))).slice(1);
   if(A.some(x=>wtE(S4[x])<5))continue;
   let U=[...new Set(A.map(x=>S4[x]))].sort((a,b)=>a-b),key=U.join(',');
   if(seen.has(key))continue;seen.add(key);count.profiles++;
   let S=new Uint8Array(1<<n);for(let s of F)S[s]=1;
   for(let t of U)for(let s of bad[t])S[s]=0;
   if(!shortOK(S,n,k-v)||!shortOK(Uint8Array.from(I,x=>S[x]),a+c,v))continue;count.shortPass++;
   if(a===5)throw Error('unexpected short survivor');
   let z=exactMap(S,a,b,c,d,k,v);count.trials+=z.trials;if(z.possible)count.exactPass++;
  }
 }
 if(count.exactPass!==0)throw Error('compatible kernel found');
 result.push({params:[a,b,c,d,k,l,u,v],...count});
 console.log('PASS',result.at(-1));
}
fs.writeFileSync(path.join(__dirname,'verified_kernels.json'),JSON.stringify(result,null,2));
