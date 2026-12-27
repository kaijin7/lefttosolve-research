// Exact dimension-three shortening test in each surviving fixed-part class.
// A timeout is UNKNOWN, never a negative result.
const fs=require('fs'),path=require('path');
const data=JSON.parse(fs.readFileSync(path.join(__dirname,'fixed_case_results.json')));
const wt=new Uint8Array(2048);for(let i=1;i<2048;i++)wt[i]=wt[i>>1]+(i&1);
const pop6=new Uint8Array(4096),supp=new Uint8Array(4096),tw=new Uint16Array(4096);
for(let v=0;v<4096;v++){
 let s=0,y=0;for(let j=0;j<6;j++){let a=(v>>(2*j))&3;if(a)s|=1<<j;y|=([0,2,3,1][a])<<(2*j);}
 supp[v]=s;pop6[v]=wt[s];tw[v]=y;
}
const Fm=[];for(let m=1;m<2048;m++)if((wt[m&15]&1)===(wt[(m>>4)&15]&1)&&(wt[m&15]&1)===(wt[m>>8]&1))Fm.push(m);
const J9=Array.from({length:2048},(_,i)=>i).filter(x=>wt[x]===9);
const start=Date.now(),limit=55000;
let total=0;
function solve(allowed,J){
 const coords=Array.from({length:11},(_,i)=>i).filter(i=>J>>i&1);
 let infos=0,pairs=0,triples=0;
 for(let a=0;a<7;a++)for(let b=a+1;b<8;b++)for(let c=b+1;c<9;c++){
   if(Date.now()-start>limit)return {status:'unknown',infos,pairs,triples};
   infos++;
   const I=[1<<coords[a],1<<coords[b],1<<coords[c]];
   const P=coords.filter((_,i)=>i!==a&&i!==b&&i!==c);
   const bits=new Uint16Array(64);
   for(let s=1;s<64;s++)bits[s]=bits[s&(s-1)]|(1<<P[31-Math.clz32(s&-s)]);
   const ok=Array.from({length:8},(_,m)=>{
     let u=0;for(let i=0;i<3;i++)if(m>>i&1)u|=I[i];
     return Uint8Array.from(bits,v=>allowed[v|u]);
   });
   const rows=Array.from({length:3},(_,i)=>Array.from({length:4096},(_,x)=>x).filter(x=>ok[1<<i][supp[x]]));
   if(rows.some(r=>r.length===0))continue;
   // Necessary normalization: at each parity coordinate first nonzero entry is 1.
   const canon=(x,mask)=>{for(let i=0;i<6;i++)if(!(mask>>i&1)){let z=(x>>(2*i))&3;if(z>1)return false;}return true;};
   for(let x of rows[0]){
     if(!canon(x,0))continue;
     for(let y of rows[1]){
       if(!canon(y,supp[x]))continue;
       if(!ok[3][supp[x^y]]||!ok[3][supp[x^tw[y]]]||!ok[3][supp[x^y^tw[y]]])continue;
       pairs++;
       if((pairs&1023)===0&&Date.now()-start>limit)return {status:'unknown',infos,pairs,triples};
       const Y=[y,tw[y],y^tw[y]],X=[x,tw[x],x^tw[x]];
       for(let z of rows[2]){
         if(!canon(z,supp[x]|supp[y]))continue;
         triples++;
         if(!ok[5][supp[z^X[0]]]||!ok[5][supp[z^X[1]]]||!ok[5][supp[z^X[2]]])continue;
         if(!ok[6][supp[z^Y[0]]]||!ok[6][supp[z^Y[1]]]||!ok[6][supp[z^Y[2]]])continue;
         let pass=true;
         for(let u of X){for(let v of Y)if(!ok[7][supp[z^u^v]]){pass=false;break;}if(!pass)break;}
         if(pass)return {status:'possible',infos,pairs,triples,info:I,parity:P,rows:[x,y,z]};
       }
     }
   }
 }
 return {status:'excluded',infos,pairs,triples};
}
let recs=[];
for(let [index,F] of data.records.filter(x=>x.survives).entries()){
 const labels=[...F.A,...F.B,...F.C];
 let fwords=Fm.map(s=>{let t=0;for(let i=0;i<11;i++)if(s>>i&1)t^=labels[i];return [s,3*wt[s]+wt[t]];});
 let allowed=new Uint8Array(2048);
 for(let u=1;u<2048;u++)if(wt[u]>=5&&fwords.every(([s,b])=>b+2*wt[u]-4*wt[s&u]>=9))allowed[u]=1;
 function score(j){let n=0;for(let u=j;u;u=(u-1)&j)if(allowed[u])n++;return n;}
 const Js=J9.slice().sort((a,b)=>score(a)-score(b)||a-b);
 let rec={index,F,results:[]};
 for(let J of Js){
   const ans=solve(allowed,J);rec.results.push({J,score:score(J),...ans});total++;
   if(ans.status!=='possible'){console.log('CASE',index,'J',J,ans);break;}
   if(Date.now()-start>limit)break;
 }
 recs.push(rec);
 fs.writeFileSync(path.join(__dirname,'shorten3_results.json'),JSON.stringify({total,elapsed:Date.now()-start,records:recs},null,2));
 console.log('CASE',index,'tests',rec.results.length,'last',rec.results.at(-1));
 if(Date.now()-start>limit)break;
}
console.log('DONE',total,Date.now()-start);
