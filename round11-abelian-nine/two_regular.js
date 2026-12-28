// C3^2 profile with 2 regular, 6 short, 2 singleton orbits.
const fs=require('fs'),path=require('path');
const M=[[0,0,0,0],[0,1,2,3],[0,2,3,1],[0,3,1,2]],ev=[0,3,6,5],forms=[[1,0],[0,1],[1,1],[1,2]];
const W=Uint8Array.from({length:1<<18},(_,x)=>x.toString(2).replace(/0/g,'').length);
const loc=forms.map(([a,b])=>ev.map(s=>{let x=0;for(let i=0;i<3;i++)for(let j=0;j<3;j++)if(s>>((a*i+b*j)%3)&1)x|=1<<(3*i+j);return x;}));
const C0={words:[0,1,2,3].map(a=>[loc[0][a]|loc[0][a]<<9,0])};
function opts(ch){
 let out=[];for(let r=1;r<4;r++)for(let s=1;s<4;s++){
  let words=[];for(let a=0;a<4;a++)for(let b=0;b<4;b++){
   let x=loc[ch][a]|loc[ch][b]<<9,y=ev[a^M[r][b]]|(ev[a^M[s][b]]<<3);
   words.push([x,y<<(6*(ch-1))]);
  }out.push({r,s,words});
 }return out;
}
let options=[[],opts(1),opts(2),opts(3)];
const pairs=(A,B)=>A.words.flatMap(([x,y])=>B.words.map(([u,v])=>[x^u,y^v]));
let counts={tested:0,pureE:0,fixedShortPass:0},hist={},surv=[],witnesses=[];
function short(A,n,k){
 for(let J=1;J<(1<<n);J++)if(W[J]===n-k+1){
  let ok=false;for(let x=J;x;x=(x-1)&J)if(A[x]){ok=true;break;}
  if(!ok)return {dim:1,J};
 }
 for(let J=1;J<(1<<n);J++)if(W[J]===n-k+2){
  let B=[];for(let x=J;x;x=(x-1)&J)if(A[x])B.push(x);
  let ok=false;outer:for(let i=0;i<B.length;i++)for(let j=0;j<i;j++)if(A[B[i]^B[j]]){ok=true;break outer;}
  if(!ok)return {dim:2,J};
 }
 return null;
}
function fixed(P,Q){
 let A=new Uint8Array(1024);
 for(let s=1;s<1024;s++){
  let x=0,y=0;for(let i=0;i<2;i++)if(s>>i&1)x|=511<<(9*i);
  for(let i=0;i<6;i++)if(s>>(2+i)&1)y|=7<<(3*i);
  let t=W[s>>8];if(W[x]+W[y]+t<9)continue;
  let ok=true;outer:for(let [a,b] of P)for(let [c,d] of Q)if(W[x^a^c]+W[y^b^d]+t<9){ok=false;break outer;}
  if(ok)A[s]=1;
 }
 let fail=short(A,10,5);return {allowed:A.reduce((s,x)=>s+x,0),fail, masks:fail?undefined:Array.from({length:1024},(_,i)=>i).filter(i=>A[i])};
}
for(let C1 of options[1]){
 let P=pairs(C0,C1);
 for(let C2 of options[2])for(let C3 of options[3]){
  counts.tested++;let Q=pairs(C2,C3),bad=null,min=38;
  outer:for(let i=0;i<P.length;i++)for(let j=0;j<Q.length;j++){
   if(!i&&!j)continue;let w=W[P[i][0]^Q[j][0]]+W[P[i][1]^Q[j][1]];
   min=Math.min(min,w);if(w<9){bad=[i,j,w];break outer;}
  }
  let params=[C1,C2,C3].map(({r,s})=>[r,s]);hist[min]=(hist[min]||0)+1;
  if(bad){witnesses.push({params,bad});continue;}
  counts.pureE++;let ans=fixed(P,Q);if(!ans.fail)counts.fixedShortPass++;
  surv.push({params,min,...ans});
 }
}
console.log(JSON.stringify({counts,hist,surv:surv.slice(0,3)}));
fs.writeFileSync(path.join(__dirname,'two_regular_results.json'),JSON.stringify({counts,hist,surv,witnesses},null,2));
