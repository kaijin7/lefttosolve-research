// Independent physical-binary-word verification, no input certificate needed.
const fs=require('fs'),path=require('path');
const M=[[0,0,0,0],[0,1,2,3],[0,2,3,1],[0,3,1,2]],powers=[1,2,3];
const W=Uint8Array.from({length:512},(_,x)=>x.toString(2).replace(/0/g,'').length);
const add=(x,y)=>x.map((a,i)=>a^y[i]),scale=(x,t)=>x.map(a=>M[t][a]);
const cyc=x=>[x[2],x[0],x[1]],diag=(x,sign)=>x.map((a,i)=>M[a][powers[(sign*i+3)%3]]);
const FT=x=>[0,1,2].map(j=>x.reduce((a,b,i)=>a^M[b][powers[(9-i*j)%3]],0));
const equal=(x,y)=>x.every((a,i)=>a===y[i]);
const vectors=Array.from({length:64},(_,x)=>[x&3,x>>2&3,x>>4&3]);
if(new Set(vectors.map(v=>FT(v).join(','))).size!==64)throw Error('Fourier singular');
for(let v of vectors){
 if(!equal(FT(diag(v,1)),cyc(FT(v)))||!equal(FT(cyc(v)),diag(FT(v),-1)))throw Error('intertwiner');
}
const enc=v=>v.reduce((a,b,i)=>a|([0,3,6,5][b]<<(3*i)),0);
const rot=(a,j)=>((a<<j)|(a>>(3-j)))&7;
const rep=s=>(s&1?7:0)|(s&2?56:0)|(s&4?448:0);
let results=[];
for(let t of [2,3]){
 let E=[];
 for(let a of vectors)for(let b of vectors){
  if(a.every(x=>x===0)&&b.every(x=>x===0))continue;
  let blocks=[a,b,FT(add(a,b)),FT(add(a,scale(b,t)))].map(enc);
  let weight=blocks.reduce((s,x)=>s+W[x],0);
  if(weight<10)throw Error('pure E distance');
  E.push({a,b,blocks,weight});
 }
 let witnesses=[],pure=0;
 for(let rA=0;rA<3;rA++)for(let rB=0;rB<3;rB++){
  let witness=null;
  outer:for(let sA of [0,3,5,6])for(let sB of [0,3,5,6]){
   if(!sA&&!sB)continue;
   let f=[sA,rot(sA,rA),sB,rot(sB,rB)].map(rep);
   for(let e of E){
    let word=e.blocks.map((x,i)=>x^f[i]),weight=word.reduce((s,x)=>s+W[x],0);
    if(weight<9){witness={rA,rB,sA,sB,a:e.a,b:e.b,F:f,E:e.blocks,sum:word,weight};break outer;}
   }
  }
  if(witness)witnesses.push(witness);else pure++;
 }
 if(pure!==0)throw Error('compatible phases');
 let r={t,words:E.length,minE:Math.min(...E.map(e=>e.weight)),phasePairs:9,excluded:witnesses.length,witnesses};
 results.push(r);console.log(JSON.stringify({t,words:r.words,minE:r.minE,excluded:r.excluded,weights:witnesses.map(w=>w.weight)}));
}
fs.writeFileSync(path.join(__dirname,'verified_heisenberg.json'),JSON.stringify(results,null,2));
