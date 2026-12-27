// Exact search of the only prime-7 survivor: five 7-cycles, E dims 2+3 over GF(8).
// Field GF(8) = F2[g]/(g^3+g+1). Cyclic shift acts by g and g^-1 in the two constituents.
const fs=require('fs'),path=require('path');
function mul(a,b){let z=0;while(b){if(b&1)z^=a;b>>=1;a<<=1;if(a&8)a^=11;}return z;}
const M=Array.from({length:8},(_,a)=>Array.from({length:8},(_,b)=>mul(a,b)));
const inv=[0,...Array.from({length:7},(_,i)=>M[i+1].indexOf(1))];
const pow=[1];for(let i=1;i<7;i++)pow.push(M[pow[i-1]][2]);if(new Set(pow).size!==7)throw Error('field');
function rot(x,i){i=(i+7)%7;return ((x<<i)|(x>>(7-i)))&127;}
function wt(x){let c=0;while(x){x&=x-1;c++;}return c;}
let A0=0,B0=0;
for(let w=1;w<128;w++)if(wt(w)===4){
  if((rot(w,3)^rot(w,1)^w)===0)A0=w;
  if((rot(w,3)^rot(w,2)^w)===0)B0=w;
}
if(!A0||!B0)throw Error('simplex basis');
let A=new Uint8Array(8),B=new Uint8Array(8);
for(let i=0;i<7;i++){A[pow[i]]=rot(A0,i);B[pow[i]]=rot(B0,-i);}
for(let a=0;a<8;a++)for(let b=0;b<8;b++)if((A[a]^A[b])!==A[a^b]||(B[a]^B[b])!==B[a^b])throw Error('linearity');
const low=Array.from({length:8},(_,a)=>Array.from({length:8},(_,b)=>b).filter(b=>wt(A[a]^B[b])===2));
for(let a=1;a<8;a++)if(low[a].length!==3)throw Error('low set');
// H parity check of B [5,3,3]: columns (1,0),(0,1),(a,d),(b,e),(c,f).
// All parity entries nonzero, with distinct slopes.
let H=[];
for(let a=1;a<8;a++)for(let b=1;b<8;b++)for(let c=1;c<8;c++)
for(let r=1;r<8;r++)for(let s=1;s<8;s++)if(s!==r)for(let t=1;t<8;t++)if(t!==r&&t!==s){
 H.push([a,b,c,M[a][r],M[b][s],M[c][t]]);
}
if(H.length!==72030)throw Error('H enumeration '+H.length);
const summaries=[];let total=0,survive=0;
for(let x=2;x<8;x++)for(let y=2;y<8;y++)if(x!==y){
 const AR=[1,0,1,1,1],AS=[0,1,1,x,y];
 // Five normalized projective messages with exactly one zero.
 let F=[];
 for(let v of [ [0,1],[1,0],[1,1],[x,1],[y,1] ]){
   let code=AR.map((a,i)=>M[v[0]][a]^M[v[1]][AS[i]]);
   if(code.filter(a=>!a).length!==1)throw Error('not MDS');
   let arr=[[]];
   for(let i=0;i<5;i++){let choices=code[i]?low[code[i]]:[0];arr=arr.flatMap(a=>choices.map(b=>[...a,b]));}
   if(arr.length!==81)throw Error('bad patterns');
   F.push(arr);
 }
 let counts=[0,0,0,0,0,0],examples=[];
 // For every H, detect whether a forbidden B word lies in ker H.
 for(let h of H){
   counts[0]++;let ok=true;
   for(let i=0;i<5;i++){
     let hit=false;
     for(let q of F[i]){
       let [a,b,c]=[M[h[0]][q[2]],M[h[1]][q[3]],M[h[2]][q[4]]];
       if((q[0]^a^b^c)!==0)continue;
       if((q[1]^M[h[3]][q[2]]^M[h[4]][q[3]]^M[h[5]][q[4]])===0){hit=true;break;}
     }
     if(hit){ok=false;break;}
     counts[i+1]++;
   }
   if(ok){survive++;if(examples.length<20)examples.push(h);}
 }
 total+=H.length;
 summaries.push({x,y,counts,examples});
 console.log('A',x,y,'survivors',counts[5],'filter',counts.join(','));
}
console.log('TOTAL',total,'SURVIVORS',survive);
fs.writeFileSync(path.join(__dirname,'p7_mds_results.json'),JSON.stringify({A0,B0,low,total,survive,summaries},null,2));
