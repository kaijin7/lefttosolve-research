// Exhaustively classify the (c,f,kF,kE)=(11,5,9,5) fixed part
// and test necessary shortening conditions on its possible GF(4) complement.
const fs=require('fs'),path=require('path');
const wt=new Uint8Array(2048);for(let i=1;i<2048;i++)wt[i]=wt[i>>1]+(i&1);
function combos(n,k,from=0,a=[],out=[]){if(!k){out.push(a);return out;}for(let i=from;i<=n-k;i++)combos(n,k-1,i+1,[...a,i],out);return out;}
const legal=a=>a.every((x,i)=>a.slice(i+1).every(y=>wt[x^y]>=3));
const Q=combos(31,3).map(a=>[0,...a.map(x=>x+1)]).filter(legal);
if(Q.length!==15||Q.some(a=>a.reduce((x,y)=>x^y,0)))throw Error('four sets');
const triples=combos(32,3).filter(legal);
function perms(a){return a.length?a.flatMap((v,i)=>perms(a.filter((_,j)=>j!==i)).map(p=>[v,...p])):[[]];}
const P=perms([0,1,2,3,4]);
function perm(x,p){let y=0;for(let i=0;i<5;i++)if(x>>i&1)y|=1<<p[i];return y;}
const key=a=>a.slice().sort((x,y)=>x-y).join(',');
const A=Q[0],aKey=key(A);
if(new Set(P.map(p=>key(A.map(x=>perm(x,p))))).size!==Q.length)throw Error('A orbit');
const PA=P.filter(p=>key(A.map(x=>perm(x,p)))===aKey);
let cases=[];
for(let B of Q){
 if(PA.some(p=>key(B.map(x=>perm(x,p)))<key(B)))continue;
 const PAB=PA.filter(p=>key(B.map(x=>perm(x,p)))===key(B));
 const translations=[...new Set(A.flatMap(a=>B.map(b=>a^b)))];
 for(let C of triples){
  let ck=key(C);
  if(PAB.some(p=>translations.some(t=>key(C.map(x=>perm(x,p)^t))<ck)))continue;
  cases.push({A,B,C});
 }
}
console.log('Four sets',Q.length,'triples',triples.length,'normalized fixed cases',cases.length);
const Fm=[];for(let m=1;m<2048;m++)if((wt[m&15]&1)===(wt[(m>>4)&15]&1)&&(wt[m&15]&1)===(wt[m>>8]&1))Fm.push(m);
if(Fm.length!==511)throw Error('fixed dim');
const Es=Array.from({length:2048},(_,i)=>i).filter(m=>wt[m]>=5);
const J7=Es.filter(j=>wt[j]===7),J8=Es.filter(j=>wt[j]===8);
// Every support of weight <=7 has at most one projective line (2 independent
// words on same support have a cancelling scalar in >=ceil(w/3) positions).
const records=[];let excluded=0,invalid=0,shortening=0,dim2=0;
for(let {A,B,C} of cases){
 let labels=[...A,...B,...C];
 let fwords=Fm.map(s=>{let t=0;for(let i=0;i<11;i++)if(s>>i&1)t^=labels[i];return [s,wt[t],3*wt[s]+wt[t]];});
 if(fwords.some(f=>f[2]<9)){invalid++;continue;}
 let allowed=new Uint8Array(2048);let hist=Array(12).fill(0);
 for(let u of Es){
   let w=wt[u];if(fwords.every(([s,t,base])=>base+2*w-4*wt[s&u]>=9)){allowed[u]=1;hist[w]++;}
 }
 let bad7=J7.find(j=>{for(let u=j;u;u=(u-1)&j)if(allowed[u])return false;return true;});
 if(bad7!==undefined){shortening++;excluded++;records.push({A,B,C,hist,bad7});continue;}
 // On any size-8 shortening, a 2D GF4 subcode has 5 projective
 // lines, and each active coordinate vanishes on exactly one line.
 // The multiset of their zero sets partitions the active support;
 // common zero coordinates are permitted. Test ALL partitions of
 // an active subset (size >= 5) into 5 possibly empty zero groups.
 let fail8=null;
 for(let j of J8){
   let ok=false;
   for(let s=j;s&&!ok;s=(s-1)&j){
     if(wt[s]<5)continue;
     let z=[];
     for(let u=s;u;u=(u-1)&s)if(allowed[u])z.push(s^u);
     if(z.length===0)continue;
     // Up to five zero groups; empty can repeat only when full support is allowed.
     const empty=z.includes(0);
     const non=z.filter(x=>x);
     function part(rem,k){
       if(!rem)return empty||k===0;
       if(k===0)return false;
       let bit=rem&-rem;
       for(let h of non)if((h&bit)&&(h&rem)===h&&part(rem^h,k-1))return true;
       return false;
     }
     if(part(s,5))ok=true;
   }
   if(!ok){fail8=j;break;}
 }
 if(fail8!==null){dim2++;excluded++;records.push({A,B,C,hist,fail8});continue;}
 records.push({A,B,C,hist,survives:true});
}
let surviving=records.filter(x=>x.survives).length;
console.log({cases:cases.length,invalid,shortening,dim2,excluded,surviving});
fs.writeFileSync(path.join(__dirname,'fixed_case_results.json'),JSON.stringify({cases:cases.length,invalid,shortening,dim2,excluded,surviving,records},null,2));
