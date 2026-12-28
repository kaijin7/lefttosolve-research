// Exact coset leader distributions for surviving image codes.
const fs=require('fs'),path=require('path');
const R=JSON.parse(fs.readFileSync(path.join(__dirname,'image8_results.json')));
const W=new Uint8Array(65536);for(let x=1;x<65536;x++)W[x]=W[x>>1]+(x&1);
const T=[1,3,5,15];
function phys(v){let x=0;for(let i=0;i<4;i++){let z=0;for(let j=0;j<4;j++)if(v>>(4*i+j)&1)z^=T[j];x|=z<<(4*i);}return x;}
function rows(R,L){let A=[];for(let j=0;j<R.length;j++){let v=R[j];for(let i=0;i<L[j];i++){A.push(phys(v));v=(v<<1)&0xeeee;}}return A;}
function quotient(A){
 let B=[];for(let v of A){for(let w of B)v=Math.min(v,v^w);if(!v)throw Error('rank');B.push(v);B.sort((a,b)=>b-a);}
 const P=new Set(B.map(x=>31-Math.clz32(x))),free=Array.from({length:16},(_,i)=>i).filter(i=>!P.has(i));
 let col=[];for(let i=0;i<16;i++){let v=1<<i;for(let b of B)v=Math.min(v,v^b);let y=0;for(let j=0;j<free.length;j++)if(v>>free[j]&1)y|=1<<j;col.push(y);}
 let D=new Uint8Array(1<<free.length);D.fill(16);D[0]=0;
 // BFS on syndrome Cayley graph; exactly the coset minimum weight.
 let queue=[0];for(let k=0;k<queue.length;k++){let x=queue[k];for(let c of col)if(D[x^c]===16){D[x^c]=D[x]+1;queue.push(x^c);}}
 if(queue.length!==D.length)throw Error('unreachable');
 let act=new Uint16Array(D.length);for(let x=1;x<D.length;x++){let b=x&-x,j=31-Math.clz32(b),i=free[j],n=4*(i>>2)+((i+1)&3);act[x]=act[x^b]^col[n];}return {D,col,act};
}
let out=[];
for(let H of R.slice(0,2)){
 let groups=new Map(),hist={};
 for(let r of H.survivors){
  let {D,col,act}=quotient(rows(r,H.lengths));let key=D.join('')+':'+act.join(',');
  let h=Array(17).fill(0);for(let x of D)h[x]++;
  let hk=h.slice(0,Math.max(...D)+1).join(',')+' / fixed '+Array.from(D).filter((x,i)=>i&&act[i]===i).sort().join(',');hist[hk]=(hist[hk]||0)+1;
  if(!groups.has(key))groups.set(key,{r,count:0,D:[...D],col,act:[...act]});groups.get(key).count++;
 }
 out.push({lengths:H.lengths,profiles:[...groups.values()],hist});console.log(JSON.stringify({lengths:H.lengths,unique:groups.size,hist}));
}
fs.writeFileSync(path.join(__dirname,'quotient8_results.json'),JSON.stringify(out));
