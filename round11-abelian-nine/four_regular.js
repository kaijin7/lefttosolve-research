// Four regular orbits: normalize two independent characters by translations.
const fs=require('fs'),path=require('path');
const M=[[0,0,0,0],[0,1,2,3],[0,2,3,1],[0,3,1,2]],ev=[0,3,6,5],forms=[[1,0],[0,1],[1,1],[1,2]];
const W=new Uint8Array(1<<18);for(let i=1;i<W.length;i++)W[i]=W[i>>1]+(i&1);
const loc=forms.map(([a,b])=>ev.map(s=>{let x=0;for(let i=0;i<3;i++)for(let j=0;j<3;j++)if(s>>((a*i+b*j)%3)&1)x|=1<<(3*i+j);return x;}));
function scale(x,t){let y=0;for(let i=0;i<4;i++)y|=M[t][x>>(2*i)&3]<<(2*i);return y;}
function words(x,y){let A=[];for(let a=0;a<4;a++)for(let b=0;b<4;b++)A.push(scale(x,a)^scale(y,b));return A;}
let all=[],seen=new Set();
for(let x=1;x<256;x++)for(let y=x+1;y<256;y++){
 let A=words(x,y);if(new Set(A).size!==16||A.slice(1).some(z=>[0,1,2,3].filter(i=>z>>(2*i)&3).length<2))continue;
 A.sort((a,b)=>a-b);let key=A.join(',');if(seen.has(key))continue;seen.add(key);all.push(A);
}
if(all.length!==279)throw Error('code count');
const norm=[],covered=new Set();
for(let A of all){
 if(covered.has(A.join(',')))continue;norm.push(A);
 for(let a=1;a<4;a++)for(let b=1;b<4;b++)for(let c=1;c<4;c++)for(let d=1;d<4;d++){
  let B=A.map(x=>[a,b,c,d].reduce((s,t,i)=>s|(M[t][x>>(2*i)&3]<<(2*i)),0)).sort((x,y)=>x-y);covered.add(B.join(','));
 }
}
if(covered.size!==all.length)throw Error('orbit cover');
console.log('codes',all.length,'normalized',norm.length);
function encode(A,ch){return A.map(x=>[loc[ch][x&3]|loc[ch][x>>2&3]<<9,loc[ch][x>>4&3]|loc[ch][x>>6&3]<<9]);}
let opts=[norm.map(A=>encode(A,0)),norm.map(A=>encode(A,1)),all.map(A=>encode(A,2)),all.map(A=>encode(A,3))];
function sums(A,B){return A.flatMap(([x,y])=>B.map(([u,v])=>[x^u,y^v]));}
function good(A,B,skipZero=true){for(let i=0;i<A.length;i++)for(let j=0;j<B.length;j++){if(skipZero&&!i&&!j)continue;if(W[A[i][0]^B[j][0]]+W[A[i][1]^B[j][1]]<10)return false;}return true;}
let links={};
for(let i=0;i<4;i++)for(let j=i+1;j<4;j++)links[i+','+j]=opts[i].map(A=>Uint8Array.from(opts[j],B=>+good(A,B)));
let cnt={pairs:0,triples:0,passTriples:0,quadruples:0,pureE:0,fixedPass:0},surv=[],deadline=Date.now()+45000,unknown=false;
function fixed(P,Q){
 let need=[0];
 for(let s=1;s<16;s++){
  let x=(s&1?511:0)|(s&2?511<<9:0),y=(s&4?511:0)|(s&8?511<<9:0),min=38;
  outer:for(let [a,b] of P)for(let [c,d] of Q){min=Math.min(min,W[x^a^c]+W[y^b^d]);if(min<7)break outer;}
  need.push(Math.max(0,9-min));
 }
 for(let h=1;h<16;h++){
  let G=Array.from({length:16},(_,i)=>i).filter(s=>!(W[s&h]&1));
  if(G.some(s=>need[s]>2))continue;
  let span=[0],basis=[];for(let x of G)if(!span.includes(x)){basis.push(x);span.push(...span.map(y=>y^x));}
  for(let m=0;m<64;m++){let L=[0];for(let j=0;j<3;j++){let v=m>>(2*j)&3;L.push(...L.map(y=>y^v));}if(span.every((s,i)=>W[L[i]]>=need[s]))return {h,m,basis,need};}
 }
 return null;
}
outer:for(let i=0;i<opts[0].length;i++)for(let j=0;j<opts[1].length;j++){
 if(!links['0,1'][i][j])continue;cnt.pairs++;let P=sums(opts[0][i],opts[1][j]);
 for(let k=0;k<all.length;k++){
  if(!links['0,2'][i][k]||!links['1,2'][j][k])continue;cnt.triples++;
  if(!good(P,opts[2][k]))continue;cnt.passTriples++;
  for(let l=0;l<all.length;l++){
   if(Date.now()>deadline){unknown=true;break outer;}
   if(!links['0,3'][i][l]||!links['1,3'][j][l]||!links['2,3'][k][l])continue;cnt.quadruples++;
   let Q=sums(opts[2][k],opts[3][l]);if(!good(P,Q))continue;cnt.pureE++;
   let F=fixed(P,Q);if(F)cnt.fixedPass++;surv.push({i,j,k,l,F});if(F)break outer;
  }
 }
}
console.log(JSON.stringify({norm:norm.length,counts:cnt,unknown,surv:surv.slice(0,10)}));
fs.writeFileSync(path.join(__dirname,'four_regular_results.json'),JSON.stringify({norm:norm.length,counts:cnt,unknown,surv},null,2));
