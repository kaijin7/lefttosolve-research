// Independent exact check using physical rotations and direct message sums.
const fs=require('fs'),path=require('path');
const W=new Uint8Array(65536);for(let i=1;i<65536;i++)W[i]=W[i>>1]+(i&1);
const T=[1,3,5,15];
function rotate(x){return ((x<<1)&0xeeee)|((x>>3)&0x1111);}
function phys(x){let v=0;for(let j=0;j<4;j++)for(let i=0;i<4;i++)if(x>>(4*j+i)&1)v^=T[i]<<(4*j);return v;}
function choices(a,j){
 let R=[1<<(4*j+a[j])];
 for(let k=j+1;k<4;k++){
  let U=[];for(let x=0;x<(1<<(a[k]??4));x+=1<<a[j])for(let r of R)U.push(r|(x<<(4*k)));R=U;
 }
 return R.map(phys);
}
function span(R,L){let A=[0];for(let j=0;j<R.length;j++){let v=R[j];for(let k=0;k<L[j];k++){A.push(...A.map(x=>x^v));v^=rotate(v);}}return A;}
const expected=JSON.parse(fs.readFileSync(path.join(__dirname,'image8_results.json')));
let result=[];
for(let H of expected){
 const L=H.lengths,a=L.map(x=>4-x),opts=L.map((x,j)=>choices(a,j));
 let total=0,good=0,distinct=new Set();
 function go(R){
  if(R.length<L.length){for(let v of opts[R.length])go(R.concat(v));return;}
  total++;let A=span(R,L);
  if(new Set(A).size!==2**L.reduce((a,b)=>a+b,0))throw Error('rank');
  if(A.slice(1).every(x=>W[x]>=5)){good++;distinct.add(A.slice().sort((a,b)=>a-b).join(','));}
 }
 go([]);
 if(total!==H.raw||good!==H.survivors.length)throw Error('mismatch');
 // Check that each reported row system satisfies the same weight test.
 for(let r of H.survivors)if(span(r.map(phys),L).slice(1).some(x=>W[x]<5))throw Error('bad witness');
 result.push({lengths:L,total,good,distinct:distinct.size});
 console.log(JSON.stringify(result.at(-1)));
}
fs.writeFileSync(path.join(__dirname,'verified_image8.json'),JSON.stringify(result,null,2));
