// Exact GF(4) systematic generator search in the four round-5 classes.
// Forcing an information set removes the need to enumerate all bases.
// Row and coordinate scalings, followed by complete projective-word tests.
const fs=require('fs'),path=require('path');
const D=JSON.parse(fs.readFileSync(path.join(__dirname,'support_structure.json')));
const W=new Uint8Array(2048);for(let i=1;i<2048;i++)W[i]=W[i>>1]+(i&1);
const supp=new Uint8Array(4096),tw=new Uint16Array(4096),first=new Uint8Array(4096);
for(let v=0;v<4096;v++){
 let s=0,y=0,f=0;
 for(let j=0;j<6;j++){let a=(v>>(2*j))&3;if(a){s|=1<<j;if(!f)f=a;}y|=([0,2,3,1][a])<<(2*j);}
 supp[v]=s;tw[v]=y;first[v]=f;
}
function bits(x){return Array.from({length:11},(_,i)=>i).filter(i=>x>>i&1);}
function search(rec,budget){
 const P=rec.forced[0].P,I=2047^P,ic=bits(I),pc=bits(P);
 const allowed=new Uint8Array(2048);for(let u of rec.allowed)allowed[u]=1;
 for(let v=P;v;v=(v-1)&P)if(allowed[v])throw Error('basis not forced');
 const pm=new Uint16Array(64),im=new Uint16Array(32);
 for(let s=1;s<64;s++)pm[s]=pm[s&(s-1)]|(1<<pc[31-Math.clz32(s&-s)]);
 for(let s=1;s<32;s++)im[s]=im[s&(s-1)]|(1<<ic[31-Math.clz32(s&-s)]);
 const ok=Array.from({length:32},(_,i)=>Uint8Array.from(pm,p=>allowed[p|im[i]]));
 const rows=Array.from({length:5},(_,k)=>Array.from({length:4096},(_,x)=>x).filter(x=>first[x]===1&&ok[1<<k][supp[x]]));
 if(rows.some(r=>!r.length))return {status:'excluded',I,P,ic,pc,reason:'zero rows'};
 const len=rows.map(r=>Math.ceil(r.length/32));
 // Cache exact candidate masks for a previous span vector with parity z
 // and information support m. All nonzero new projective messages
 // have coefficient one on the newly appended systematic row.
 const caches=Array.from({length:5},(_,k)=>new Array((1<<k)*4096));
 let nodes=Array(6).fill(0),tries=Array(5).fill(0),hits=0,misses=0,aborted=false,selected=[];
 let normal=Array.from({length:5},(_,k)=>Array.from({length:64},(_,used)=>{
   let r=new Uint32Array(len[k]);
   for(let j=0;j<rows[k].length;j++){
     let x=rows[k][j],ok=true,overlap=supp[x]&used;
     if(overlap){let h=31-Math.clz32(overlap&-overlap);if(((x>>(2*h))&3)!==1)ok=false;}
     for(let h=0;h<6&&ok;h++)if(!(used>>h&1)&&((x>>(2*h))&3)>1)ok=false;
     if(ok)r[j>>>5]|=1<<(j&31);
   }
   return r;
 }));
 function get(k,m,z){
   let idx=m*4096+z,t=caches[k][idx];if(t){hits++;return t;}misses++;
   t=new Uint32Array(len[k]);let a=rows[k],valid=ok[(1<<k)|m];
   for(let j=0;j<a.length;j++)if(valid[supp[a[j]^z]])t[j>>>5]|=1<<(j&31);
   caches[k][idx]=t;return t;
 }
 function dfs(k,span,used){
   nodes[k]++;if(k===5)return true;
   if((nodes[k]&1023)===1&&Date.now()>budget){aborted=true;return false;}
   let cand=normal[k][used].slice(),any=false;
   // Intersect all exact tests from previous span, newest rows first.
   for(let i=span.length-1;i>0;i--){
     let z=span[i],t=get(k,z[1],z[0]);any=false;
     for(let j=0;j<cand.length;j++){cand[j]&=t[j];if(cand[j])any=true;}
     if(!any)return false;
   }
   for(let j=0;j<cand.length;j++){
     let b=cand[j]>>>0;
     while(b){
       let low=b&-b,h=31-Math.clz32(low),x=rows[k][32*j+h];b=(b^low)>>>0;tries[k]++;
       selected.push(x);let next=span.slice();
       for(let z of span)for(let y of [x,tw[x],x^tw[x]])next.push([z[0]^y,z[1]|(1<<k)]);
       if(dfs(k+1,next,used|supp[x]))return true;
       selected.pop();if(aborted)return false;
     }
   }
   return false;
 }
 const t=Date.now(),found=dfs(0,[[0,0]],0);
 let result={C:rec.C,status:found?'possible':aborted?'unknown':'excluded',I,P,ic,pc,rows:rows.map(r=>r.length),nodes,tries,hits,misses,elapsed:Date.now()-t};
 if(found){result.witness=selected.slice(); // independently check every actual message
   let counts=0;
   for(let m=1;m<1024;m++){
     let x=0,s=0;
     for(let k=0;k<5;k++){let a=(m>>(2*k))&3;if(a){s|=1<<k;x^=a===1?selected[k]:a===2?tw[selected[k]]:selected[k]^tw[selected[k]];}}
     if(!ok[s][supp[x]])throw Error('invalid witness');
     counts++;
   }
   result.wordsChecked=counts;
 }
 return result;
}
let results=[];
for(let rec of D){
 let r=search(rec,Date.now()+30000);results.push(r);console.log(JSON.stringify(r));
 fs.writeFileSync(path.join(__dirname,'forced_basis_results.json'),JSON.stringify(results,null,2));
}
