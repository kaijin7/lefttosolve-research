// Exhaust the C3^2 action with three regular orbits and three short orbits.
const fs=require('fs'),path=require('path');
const M=[[0,0,0,0],[0,1,2,3],[0,2,3,1],[0,3,1,2]];
const inv=[0,1,3,2],even=[0,3,6,5],forms=[[1,0],[0,1],[1,1],[1,2]];
function pop(x){x=x-((x>>>1)&0x55555555);x=(x&0x33333333)+((x>>>2)&0x33333333);return (((x+(x>>>4))&0x0F0F0F0F)*0x01010101)>>>24;}
const loc=forms.map(([a,b])=>even.map(s=>{let x=0;for(let i=0;i<3;i++)for(let j=0;j<3;j++)if(s>>((a*i+b*j)%3)&1)x|=1<<(3*i+j);return x;}));
for(let a=0;a<4;a++)for(let b=a+1;b<4;b++)for(let s=1;s<4;s++)for(let t=1;t<4;t++)if(pop(loc[a][s]^loc[b][t])!==4)throw Error('local pair');
function codes(ch,h1,h2){
 let options=[];
 let v=[];for(let a=0;a<4;a++)for(let b=0;b<4;b++)v.push([a,b,M[inv[h2]][a^M[h1][b]]]);
 let lines=ch===0?[[0,0]]:[[1,0],[0,1],[1,1],[1,2],[1,3]];
 for(let [c,d] of lines){
  if(ch&&v.some(([a,b,z])=>[a,b,z].filter(x=>x).length===2&&!(M[c][a]^M[d][b])))continue;
  let words=v.map(([a,b,z])=>[loc[ch][a]|loc[ch][b]<<9|loc[ch][z]<<18,ch?even[M[c][a]^M[d][b]]<<(3*(ch-1)):0]);
  options.push({h1,h2,c,d,words});
 }
 return options;
}
const opts=[codes(0,1,1),codes(1,1,1),[],[]];
for(let ch of [2,3])for(let h1=1;h1<4;h1++)for(let h2=1;h2<4;h2++)opts[ch].push(...codes(ch,h1,h2));
if(opts.map(a=>a.length).join()!= '1,2,18,18')throw Error('normalization '+opts.map(a=>a.length));
const pairs=(A,B)=>A.words.flatMap(([x,y])=>B.words.map(([u,v])=>[x^u,y^v]));
let counts={tested:0,pureE:0,fixedPossible:0},hist={},surv=[],witnesses=[];
function fixed(P,Q){
 let A=[];
 // F-fixed words have 3 regular orbit bits, 3 short orbit bits, 2 singles.
 for(let s=1;s<256;s++){
  let x=0,y=0;for(let i=0;i<3;i++){if(s>>i&1)x|=511<<(9*i);if(s>>(3+i)&1)y|=7<<(3*i);}
  let t=pop(s>>6);if(pop(x)+pop(y)+t<9)continue;
  let ok=true;
  outer:for(let [a,b] of P)for(let [c,d] of Q)if(pop(x^a^c)+pop(y^b^d)+t<9){ok=false;break outer;}
  if(ok)A.push(s);
 }
 let S=new Set(A);
 for(let x of A)for(let y of A)if(y>x&&S.has(x^y))for(let z of A)if(z>y&&z!==(x^y)&&S.has(x^z)&&S.has(y^z)&&S.has(x^y^z))return {allowed:A.length,basis:[x,y,z]};
 return {allowed:A.length,basis:null};
}
for(let C0 of opts[0])for(let C1 of opts[1]){
 let P=pairs(C0,C1);
 for(let C2 of opts[2])for(let C3 of opts[3]){
  counts.tested++;let Q=pairs(C2,C3),min=38,bad=null;
  outer:for(let i=0;i<256;i++)for(let j=0;j<256;j++){
   if(!i&&!j)continue;
   let w=pop(P[i][0]^Q[j][0])+pop(P[i][1]^Q[j][1]);
   if(w<min)min=w;if(w<9){bad=[i,j,w];break outer;}
  }
  let params=[C1,C2,C3].map(({h1,h2,c,d})=>[h1,h2,c,d]);
  hist[min]=(hist[min]||0)+1;
  if(bad){witnesses.push({params,bad});continue;}
  counts.pureE++;let ans=fixed(P,Q);if(ans.basis)counts.fixedPossible++;
  surv.push({params,min,...ans});
 }
}
console.log(JSON.stringify({counts,hist,surv}));
fs.writeFileSync(path.join(__dirname,'three_regular_results.json'),JSON.stringify({counts,hist,surv,witnesses},null,2));
