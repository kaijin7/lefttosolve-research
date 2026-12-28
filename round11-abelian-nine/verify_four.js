// Independent exact check: RREF subspaces and pointwise character weights.
const fs=require('fs'),path=require('path');
const M=[[0,0,0,0],[0,1,2,3],[0,2,3,1],[0,3,1,2]],forms=[[1,0],[0,1],[1,1],[1,2]],ev=[0,3,6,5];
function scale(x,t){let v=0;for(let i=0;i<4;i++)v|=M[t][(x>>(2*i))&3]<<(2*i);return v;}
let codes=[];
for(let p=0;p<4;p++)for(let q=p+1;q<4;q++){
 let free=[];for(let i=0;i<2;i++)for(let j=(i?q:p)+1;j<4;j++)if(j!==p&&j!==q)free.push([i,j]);
 for(let n=0;n<4**free.length;n++){
  let R=[1<<(2*p),1<<(2*q)];
  for(let i=0;i<free.length;i++){let [r,c]=free[i];R[r]|=((n>>(2*i))&3)<<(2*c);}
  let A=[];for(let a=0;a<4;a++)for(let b=0;b<4;b++)A.push(scale(R[0],a)^scale(R[1],b));
  if(A.slice(1).some(x=>[0,1,2,3].filter(i=>x>>(2*i)&3).length<2))continue;
  codes.push(A.sort((a,b)=>a-b));
 }
}
if(codes.length!==279||new Set(codes.map(A=>A.join(','))).size!==279)throw Error('RREF coverage');
const normalized=[],covered=new Set();
for(let A of codes){
 if(covered.has(A.join(',')))continue;
 normalized.push(A);
 // Global common scaling preserves every linear subspace.
 for(let b=1;b<=3;b++)for(let c=1;c<=3;c++)for(let d=1;d<=3;d++){
  let B=A.map(x=>[1,b,c,d].reduce((s,a,i)=>s|(M[a][(x>>(2*i))&3]<<(2*i)),0)).sort((x,y)=>x-y);
  covered.add(B.join(','));
 }
}
if(covered.size!==279||normalized.length!==15)throw Error('scaling coverage');
const weights=new Uint8Array(256);
for(let x=0;x<256;x++)for(let i=0;i<3;i++)for(let j=0;j<3;j++){
 let parity=0;
 for(let ch=0;ch<4;ch++){
  let [a,b]=forms[ch],s=ev[(x>>(2*ch))&3];
  parity^=(s>>((a*i+b*j)%3))&1;
 }
 weights[x]+=parity;
}
const W=new Uint8Array(65536);for(let x=0;x<65536;x++)W[x]=weights[x&255]+weights[x>>8];
function encode(A,ch){return A.map(x=>[0,1,2,3].reduce((s,i)=>s|(((x>>(2*i))&3)<<(8*i+2*ch)),0));}
let opts=[normalized.map(A=>encode(A,0)),normalized.map(A=>encode(A,1)),codes.map(A=>encode(A,2)),codes.map(A=>encode(A,3))];
function sum(A,B){return A.flatMap(a=>B.map(b=>a|b));}
function good(A,B){for(let i=0;i<A.length;i++)for(let j=0;j<B.length;j++){
 if(i===0&&j===0)continue;
 let w=A[i]|B[j];if(W[w&65535]+W[w>>>16]<10)return false;
}return true;}
let links={};
for(let i=0;i<4;i++)for(let j=i+1;j<4;j++)links[i+','+j]=opts[i].map(A=>Uint8Array.from(opts[j],B=>+good(A,B)));
let counts={pairs:0,triples:0,passTriples:0,quadruples:0,pureE:0},unknown=false,deadline=Date.now()+60000;
outer:for(let i=0;i<15;i++)for(let j=0;j<15;j++){
 if(!links['0,1'][i][j])continue;counts.pairs++;
 let P=sum(opts[0][i],opts[1][j]);
 for(let k=0;k<279;k++){
  if(!links['0,2'][i][k]||!links['1,2'][j][k])continue;counts.triples++;
  if(!good(P,opts[2][k]))continue;counts.passTriples++;
  for(let l=0;l<279;l++){
   if(Date.now()>deadline){unknown=true;break outer;}
   if(!links['0,3'][i][l]||!links['1,3'][j][l]||!links['2,3'][k][l])continue;counts.quadruples++;
   if(good(P,sum(opts[2][k],opts[3][l])))counts.pureE++;
  }
 }
}
console.log(JSON.stringify({counts,unknown,codes:codes.length,normalized:normalized.length}));
fs.writeFileSync(path.join(__dirname,'verified_four.json'),JSON.stringify({counts,unknown,codes:codes.length,normalized:normalized.length},null,2));
if(unknown||counts.pureE!==0||counts.quadruples!==980748)throw Error('verification incomplete or mismatch');
