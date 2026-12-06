'use strict';
// Independent verifier. Search the three Boolean projections of the 4 inside labels,
// not subsets of the 4 labels as in labels.js. No time or node cutoff.
const assert=require('node:assert/strict');
const {geom,lines,P}=require('./geometry');
const pc=n=>n===0?0:pc(n>>1)+(n&1);
const bit=n=>pc(n)&1;
const g=geom();const profiles=[];
for(let t=0;t<4;t++)
 for(let w1=0;w1<=23;w1++) for(let w2=0;w2<=23;w2++) for(let w3=0;w3<=23;w3++){
 const num=[(46-w1-w2-w3)/2,(w1-w2+w3)/2,(-w1+w2+w3)/2,(w1+w2-w3)/2];
 if(num.some(x=>!Number.isInteger(x)||x<0))continue;
 const W=[0,w1,w2,w3];
 if(W.slice(1).some((u,i)=>{const b=i+1,k=bit(t&b);
    return [[3*(u+k)+pc(b)],[3*(23-u+k)+pc(b+4)]].flat().some(v=>v<34||v%2);}))continue;
 profiles.push({t,W});
}
const incident=Array.from({length:21},(_,p)=>lines.flatMap((l,j)=>l.includes(p)?[j]:[]));
const compat=Array.from({length:3},(_,n)=>Array.from({length:3},(_,x)=>Array.from({length:3},(_,y)=>Array.from({length:3},(_,z)=>{
 for(let mask=0;mask<16;mask++)if(pc(mask)===n&&[x,y,z].every((k,b)=>Array.from({length:4},(_,i)=>((mask>>i)&1)*bit((b+1)&i)).reduce((a,c)=>a+c,0)===k))return true;
 return false;
}))));
let checked=0,solutions=0;const summary=[];let pairs=0;
for(const mass of g.reps){
 const size=mass.map((m,i)=>m-(i===P)), z=lines.map(l=>l.reduce((s,i)=>s+mass[i],0)), active=size.flatMap((m,i)=>m?[i]:[]).sort((a,b)=>size[b]-size[a]);
 let testedHere=0,maxCounts=[0,0,0];
 const cache=new Map;
 function onebit(b,t,goal){
  const tag=bit(b&t);const s=pc(b);
  const key=[s,tag,goal].join();if(cache.has(key))return cache.get(key);
  const result=[];
  const lo=[],hi=[],capacity=[];
  for(let j=0;j<21;j++){
   const on=Number(lines[j].includes(P)),n=z[j]-on;
   capacity.push(n);
   const valid=[];
   for(let x=0;x<=n;x++){
    const A=x+on*tag,B=n-x+on*tag, w=goal+tag, W=23-goal+tag;
    if(48-2*z[j]+s-w+4*A>=34&&48-2*z[j]+s+1-W+4*B>=34)valid.push(x);
   }
   if(!valid.length){cache.set(key,result);return result;}
   lo.push(valid[0]);hi.push(valid.at(-1));
  }
  const v=Array(21).fill(0),counts=Array(21).fill(0);
  function visit(a,left,total){
   if(!left&&!total||a===active.length){
    if(left===0&&counts.every((x,j)=>lo[j]<=x&&x<=hi[j]))result.push(Uint8Array.from(v));return;
   }
   const p=active[a], n=size[p],inc=incident[p];for(const j of inc)capacity[j]-=n;
   for(let x=Math.max(0,left+n-total);x<=Math.min(n,left);x++){
    if(inc.some(j=>counts[j]+x>hi[j]||counts[j]+x+capacity[j]<lo[j]))continue;
    for(const j of inc)counts[j]+=x;v[p]=x;visit(a+1,left-x,total-n);for(const j of inc)counts[j]-=x;
   }
   v[p]=0;for(const j of inc)capacity[j]+=n;
  }
  visit(0,goal,23);cache.set(key,result);return result;
 }
 for(const {t,W} of profiles){
  checked++;
  const arr=[1,2,3].map(b=>onebit(b,t,W[b]));
  arr.forEach((vals,i)=>maxCounts[i]=Math.max(maxCounts[i],vals.length));
  arr.sort((a,b)=>a.length-b.length); // compatibility is invariant under permuting three nonzero binary characters
  if(!arr[0].length)continue;
  // Filters on third projections are indexed by point and necessary local counts.
  const N=arr[2].length;
  const idx=active.map(p=>Array.from({length:3},(_,v)=>arr[2].flatMap((s,i)=>s[p]===v?[i]:[])));
  for(const A of arr[0])for(const B of arr[1]){
   pairs++;testedHere++;
   let pp=-1,cl=null,min=N+1;
   for(let i=0;i<active.length;i++){
    const p=active[i],c=compat[size[p]][A[p]][B[p]],len=idx[i].reduce((s,ls,v)=>s+(c[v]?ls.length:0),0);
    if(len<min){min=len;pp=i;cl=c;if(!min)break;}
   }
   if(min===0)continue;
   assert(pp>=0);
   for(let v=0;v<3;v++)if(cl[v])for(const j of idx[pp][v]){
    const C=arr[2][j];
    if(active.every(p=>compat[size[p]][A[p]][B[p]][C[p]]))solutions++;
   }
  }
 }
 summary.push({maxCounts,testedHere});
}
console.log(JSON.stringify({geometry:g.reps.length,profiles:profiles.length,checked,pairs,solutions,summary},null,2));
