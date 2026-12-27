// Bounded structured search: residual code = binary image of the pentacode.
// Pentacode seeds from Sloane 1994 / Error Correction Zoo, pentacode entry.
const fs=require('fs'),path=require('path');
const gray=[0,1,3,2], S=new Set();
for(const seed of ['01112','03110','21310','21132']){
  const v=[...seed].map(Number);
  for(let sign of [1,3])for(let r=0;r<5;r++){
    let z=0;for(let i=0;i<5;i++)z|=gray[(v[(i+r)%5]*sign)%4]<<(2*i);S.add(z);
  }
}
let O=[...S]; const pc=new Uint8Array(4096);for(let i=1;i<4096;i++)pc[i]=pc[i>>1]+(i&1);
if(O.length!==40)throw Error('pentacode size '+O.length);
let D=O.map(a=>O.map(b=>pc[a^b]));
if(Math.min(...D.flatMap((r,i)=>r.filter((x,j)=>j!==i)))!==4)throw Error('invalid residual');
let hist={};for(let i=0;i<40;i++)for(let j=0;j<i;j++)hist[D[i][j]]=(hist[D[i][j]]||0)+1;
console.log('Best residual verified:',O.length,hist);
let rng=0x92c7af04;function rnd(){rng^=rng<<13;rng^=rng>>>17;rng^=rng<<5;return (rng>>>0)/4294967296;}
function ri(n){return Math.floor(rnd()*n);}
const m=33, x=new Uint16Array(m), chosen=new Int16Array(m), used=new Uint8Array(40);
function energy(i,a,j,b){let h=pc[a^b], deficit=10-D[chosen[i]][chosen[j]]-Math.min(h,12-h);return Math.max(0,deficit);}
function cost(i,a){let e=0;for(let j=0;j<m;j++)if(j!==i)e+=energy(i,a,j,x[j]);return e;}
let best=Infinity,bestState=null,steps=0,restarts=0;
const start=Date.now(),limit=45000;
function save(){
  const words=[];
  for(let i=0;i<m;i++){let a=x[i],b=O[chosen[i]];words.push(a|(b<<12));words.push((a^4095)|(b<<12));}
  function pop(n){let c=0;while(n){n&=n-1;c++;}return c;}
  let min=22,viol=0;for(let i=0;i<words.length;i++)for(let j=0;j<i;j++){let d=pop(words[i]^words[j]);min=Math.min(min,d);viol+=+(d<10);}
  bestState={energy:best,words:words.map(n=>n.toString(2).padStart(22,'0')),residualIndices:[...chosen],minimumDistance:min,violatingPairs:viol,steps,restarts};
  fs.writeFileSync(path.join(__dirname,'best_candidate.json'),JSON.stringify(bestState,null,2));
  console.log('best',best,'min d',min,'violating pairs',viol,'steps',steps);
  if(best===0){if(min!==10&&min!==11&&min!==12)throw Error('verification');fs.writeFileSync(path.join(__dirname,'answer.txt'),bestState.words.join('\n')+'\n');process.exit(0);}
}
while(Date.now()-start<limit){
  restarts++;used.fill(0);for(let i=0;i<m;i++){let j;do{j=ri(40)}while(used[j]);used[j]=1;chosen[i]=j;x[i]=ri(2048);}
  let E=0;for(let i=0;i<m;i++)E+=cost(i,x[i]);E/=2;
  let localBest=E;
  for(let t=0;t<250000&&Date.now()-start<limit;t++){
    steps++;
    let i=ri(m),before=cost(i,x[i]),old=x[i],oldJ=chosen[i],replace=rnd()<0.025;
    let trial=old;
    if(replace){let k;do{k=ri(40)}while(used[k]);chosen[i]=k;}
    else if(rnd()<0.05)trial=ri(2048);
    else trial=old^(1<<ri(11));
    let after=cost(i,trial),delta=after-before;
    const T=0.18+0.95*(1-(t%25000)/25000);
    if(delta<=0||rnd()<Math.exp(-delta/T)){
      x[i]=trial;E+=delta;if(replace){used[oldJ]=0;used[chosen[i]]=1;}
      localBest=Math.min(E,localBest);
      if(E<best){best=E;save();}
    }else if(replace)chosen[i]=oldJ;
  }
  console.log('restart',restarts,'local best',localBest,'total moves',steps);
}
fs.writeFileSync(path.join(__dirname,'search_summary.json'),JSON.stringify({best,steps,restarts,elapsedMs:Date.now()-start,residualSize:O.length,distances:hist}));
console.log('DONE',best,steps,restarts);
