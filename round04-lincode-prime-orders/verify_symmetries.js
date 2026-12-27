// Independent verifier for the finite-field exclusions.
// Use multiplicative logarithm tables, and systematic generator for B
// instead of the parity-check formulation used by p7_mds.js.
const fs=require('fs'),path=require('path');
const pow=[1,2,4,3,6,7,5],log=new Int8Array(8);
for(let i=0;i<7;i++)log[pow[i]]=i;
const mul=(a,b)=>a&&b?pow[(log[a]+log[b])%7]:0;
const M=Array.from({length:8},(_,a)=>Array.from({length:8},(_,b)=>mul(a,b)));
const wt=x=>x.toString(2).replace(/0/g,'').length;
const R=(x,i)=>{for(i=(i+7)%7;i>0;i--)x=((x<<1)&127)|(x>>6);return x;};
// Use explicit independent cyclic basis masks satisfying two reciprocal cubics.
let A0,B0;
for(let x=1;x<128;x++)if(wt(x)===4){
 if(A0===undefined&&!(R(x,3)^R(x,1)^x))A0=x;
 if(B0===undefined&&!(R(x,3)^R(x,2)^x))B0=x;
}
const A=[0,...Array.from({length:7},(_,i)=>R(A0,log[i+1]))];
const B=[0,...Array.from({length:7},(_,i)=>R(B0,-log[i+1]))];
for(let a=0;a<8;a++)for(let b=0;b<8;b++)if((A[a]^A[b])!==A[a^b]||(B[a]^B[b])!==B[a^b])throw Error('linearity');
if(new Set([...A.slice(1),...B.slice(1)]).size!==14)throw Error('components');
let low=A.map(a=>B.map((b,j)=>wt(a^b)===2?j:-1).filter(j=>j>=0));
const candidates=[];
for(let a=1;a<8;a++)for(let b=1;b<8;b++)for(let c=1;c<8;c++)
for(let r=1;r<8;r++)for(let s=1;s<8;s++)if(r!==s)for(let t=1;t<8;t++)if(t!==r&&t!==s)
 candidates.push([a,b,c,mul(a,r),mul(b,s),mul(c,t)]);
let checked=0,survived=0;
for(let x=2;x<8;x++)for(let y=2;y<8;y++)if(x!==y){
 // A five projective words, one zero in each coordinate.
 const lines=[[0,1,1,x,y],[1,0,1,1,1],[1,1,0,1^x,1^y],[x,1,x^1,0,x^y],[y,1,y^1,y^x,0]];
 const tests=lines.map(a=>{
   let P=[[]];for(let z of a)P=P.flatMap(q=>(z?low[z]:[0]).map(t=>q.concat(t)));
   if(P.length!==81)throw Error('patterns');
   return P;
 });
 for(let c of candidates){
  checked++;let ok=true;
  for(let T of tests){
    if(T.some(v=>v[3]===(M[v[0]][c[0]]^M[v[1]][c[1]]^M[v[2]][c[2]])&&v[4]===(M[v[0]][c[3]]^M[v[1]][c[4]]^M[v[2]][c[5]]))){ok=false;break;}
  }
  if(ok)survived++;
 }
}
if(checked!==2160900||survived!==0)throw Error('p7 mismatch');
console.log('PASS independent generator enumeration',checked,survived);
// p5: independent direct enumeration of scalar lines for length-five, dim-two MDS.
const mul16=(a,b)=>{let z=0;for(;b;b>>=1){if(b&1)z^=a;a=(a<<1)^((a&8)?19:0);}return z;};
const powers=[1];for(let i=1;i<15;i++)powers.push(mul16(powers[i-1],2));
const order5=powers[3],R5=x=>((x<<1)&31)|(x>>4);
if(new Set(powers).size!==15)throw Error('field16');
let L=null;
for(let m=1;m<32;m++)if(wt(m)===4){
 let arr=new Array(16).fill(0);
 let bs=[m];for(let j=1;j<4;j++)bs.push(R5(bs[j-1]));
 for(let x=0;x<16;x++){let z=0;for(let j=0;j<4;j++)if(x>>j&1)z^=bs[j];arr[x]=z;}
 // Map field basis {1,h,h^2,h^3}, h=primitive 5th root, to rotated masks.
 const ff=[1];for(let j=1;j<4;j++)ff.push(mul16(ff[j-1],order5));
 let val=new Array(16);
 for(let x=0;x<16;x++){let z=0;for(let j=0;j<4;j++)if(x>>j&1)z^=ff[j];val[z]=arr[x];}
 if(new Set(val).size===16&&val.every(z=>wt(z)%2===0)){L=val;break;}
}
if(!L)throw Error('embedding');
for(let a=0;a<16;a++)if(L[mul16(a,order5)]!==R5(L[a]))throw Error('rotation');
let p5checks=0,p5pass=0;
for(let x=2;x<16;x++)for(let y=2;y<16;y++)if(x!==y)
for(let a=0;a<3;a++)for(let b=0;b<3;b++)for(let c=0;c<3;c++)for(let d=0;d<3;d++){
 p5checks++;
 const s=[1,powers[a],powers[b],powers[c],powers[d]];
 const lines=[[0,1,1,x,y],[1,0,1,1,1],[1,1,0,1^x,1^y],[x,1,x^1,0,x^y],[y,1,y^1,y^x,0]];
 let ok=true;
 for(let v of lines){
  for(let k=1;k<16;k++){
   let w=0;for(let i=0;i<5;i++)w+=wt(L[mul16(k,mul16(s[i],v[i]))]);
   if(w<10){ok=false;break;}
  }
  if(!ok)break;
 }
 if(ok)p5pass++;
}
if(p5checks!==14742||p5pass)throw Error('p5 mismatch');
console.log('PASS direct binary-weight enumeration',p5checks,p5pass);
fs.writeFileSync(path.join(__dirname,'independent_verification.json'),JSON.stringify({p7:{checked,survived},p5:{checked:p5checks,survived:p5pass}},null,2));
