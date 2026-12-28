// Complete [2,2,1] quotient test using its forced fixed socle.
const fs=require('fs'),path=require('path');
const H=JSON.parse(fs.readFileSync(path.join(__dirname,'quotient8_results.json')))[1];
const W=Uint8Array.from({length:64},(_,x)=>x.toString(2).replace(/0/g,'').length);
const parts=[[4,2],[4,1,1],[2,2,2],[2,2,1,1],[2,1,1,1,1],[1,1,1,1,1,1]];
function rot(x,p){let z=0,i=0;for(let l of p){let m=(1<<l)-1,y=(x>>i)&m;z|=(((y<<1)&m)|(y>>(l-1)))<<i;i+=l;}return z;}
function run(P,part){
 const D=P.D,N=P.act.map((v,i)=>v^i),n=D.length;
 const F=Array.from({length:n},(_,i)=>i).filter(i=>!N[i]);
 const I=[...new Set(N.filter(x=>!N[x]))]; // N(ker N^2)
 if(F.length!==8||I.length!==4)throw Error('module type');
 const [a,b]=I.filter(x=>x).slice(0,2),c=F.find(x=>!I.includes(x));
 const q1=N.indexOf(a),q2=N.indexOf(b);
 const Q=[0,a,b,a^b,c,a^c,b^c,a^b^c];
 const T=Array.from({length:64},(_,i)=>i^rot(i,part));
 const K=Array.from({length:64},(_,i)=>i).filter(i=>!T[i]);
 const pre=Array.from({length:64},(_,x)=>Array.from({length:64},(_,i)=>i).filter(i=>T[i]===x));
 const allowed=(q,y)=>2*D[q]+W[y]>=9;
 let maps=0,lifts=0;
 for(let u of K)if(pre[u].length)for(let v of K)if(pre[v].length)for(let w of K){
  const Y=[0,u,v,u^v,w,u^w,v^w,u^v^w];
  if(!Q.slice(1).every((x,j)=>allowed(x,Y[j+1])))continue;
  maps++;
  const f=(q,y)=>Q.every((x,j)=>allowed(q^x,y^Y[j]));
  const A=pre[u].filter(y=>f(q1,y)),B=pre[v].filter(y=>f(q2,y));
  for(let x of A)for(let y of B){lifts++;if(f(q1^q2,x^y))return {pass:true,maps,lifts};}
 }
 return {pass:false,maps,lifts};
}
let out=[];
for(let part of parts){
 let row={part,groups:0,covered:0,passGroups:0,passCodes:0,maps:0,lifts:0};
 for(let P of H.profiles){let r=run(P,part);row.groups++;row.covered+=P.count;row.maps+=r.maps;row.lifts+=r.lifts;if(r.pass){row.passGroups++;row.passCodes+=P.count;}}
 out.push(row);console.log(JSON.stringify(row));
}
fs.writeFileSync(path.join(__dirname,'verified_221.json'),JSON.stringify(out,null,2));
