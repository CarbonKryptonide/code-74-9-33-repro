'use strict';
// Fully independent small certificate: enumerate every multiplicity map with marked P and
// distinguished pair of heavy lines, without orbit computation. For each, test only one
// weight-one stationary word and its sum with b0. No full label profiles or cutoff.
const assert=require('node:assert/strict');
const gf=(a,b)=>((a&1?b:0)^(a&2?(b<<1)^(b&2?7:0):0));
const V=[];
for(let a=0;a<4;a++)for(let b=0;b<4;b++)for(let c=0;c<4;c++)if((a||b||c)===1)V.push([a,b,c]);
const lines=V.map(v=>V.flatMap((x,i)=>(gf(v[0],x[0])^gf(v[1],x[1])^gf(v[2],x[2]))===0?[i]:[]));
const P=V.findIndex(v=>v[0]===1&&v[1]===0&&v[2]===0);
const pen=lines.filter(l=>l.includes(P)), off=lines.filter(l=>!l.includes(P));
const lists=pen.map((_,i)=>{
 const list=[];for(let n=0;n<81;n++){const m=[1,3,9,27].map(d=>Math.floor(n/d)%3);if(m.reduce((a,b)=>a+b,0)===(i<2?5:4))list.push(m);}return list;
});
const m=Array(21).fill(0);m[P]=2;let admiss=0,raw=0,cases=0,nodes=0,solutions=0;
const through=V.map((_,i)=>lines.flatMap((l,j)=>l.includes(i)?[j]:[]));
function test(){
 const z=lines.map(l=>l.reduce((s,i)=>s+m[i],0)), sizes=m.map((x,i)=>x-Number(i===P));
 const vars=sizes.flatMap((v,i)=>v?[i]:[]).sort((a,b)=>sizes[b]-sizes[a]);
 for(const [tag,goal] of [[0,11],[1,10],[1,12]]){
  const w=tag+goal, W=23-goal+tag;
  const cap=lines.map(l=>l.reduce((s,i)=>s+sizes[i],0)),low=[],upp=[];
  for(let j=0;j<21;j++){
   const ext=lines[j].includes(P)?tag:0;
   const allowed=Array.from({length:cap[j]+1},(_,x)=>x).filter(x=>
     48-2*z[j]+1-w+4*(x+ext)>=34 && 48-2*z[j]+2-W+4*(cap[j]-x+ext)>=34);
   low[j]=allowed.length?allowed[0]:100;upp[j]=allowed.length?allowed.at(-1):-100;
  }
  const have=Array(21).fill(0);cases++;
  function dfs(depth,remaining,total){
   nodes++;if(depth===vars.length){if(remaining===0&&have.every((x,j)=>low[j]<=x&&x<=upp[j]))solutions++;return;}
   const p=vars[depth],s=sizes[p],ls=through[p];
   for(const j of ls)cap[j]-=s;
   for(let x=Math.max(0,remaining-(total-s));x<=Math.min(remaining,s);x++)if(ls.every(j=>have[j]+x<=upp[j]&&have[j]+x+cap[j]>=low[j])){
    for(const j of ls)have[j]+=x;dfs(depth+1,remaining-x,total-s);for(const j of ls)have[j]-=x;
   }
   for(const j of ls)cap[j]+=s;
  }
  dfs(0,goal,23);
 }
}
const split=pen.map(l=>l.filter(i=>i!==P));
function gen(d){
 if(d===5){raw++;if(off.some(l=>{const count=l.reduce((s,i)=>s+m[i],0);return count<4||count>7;}))return;
  admiss++;test();return;}
 for(const row of lists[d]){for(let i=0;i<4;i++)m[split[d][i]]=row[i];gen(d+1);}
}
gen(0);
console.log(JSON.stringify({raw,admiss,cases,nodes,solutions}));assert.equal(solutions,0);
