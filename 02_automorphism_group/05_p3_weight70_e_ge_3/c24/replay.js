'use strict';
const assert=require('node:assert/strict');
const {geom,pts,lines,P}=require('./geometry');
const {solveLabels}=require('./labels');
const g=geom();const cases=new Map(),profiles=[];
const pc=x=>x===0?0:(x&1)+pc(x>>1);
const parity=x=>pc(x)%2;
for(let t=0;t<4;t++)for(let a=0;a<=23;a++)for(let b=0;b<=23-a;b++)for(let c=0;c<=23-a-b;c++){
 const n=[0,0,0,0,a,b,c,23-a-b-c];n[t]=1;
 if(Array.from({length:7},(_,j)=>j+1).some(j=>{const v=3*n.reduce((s,k,i)=>s+k*parity(i&j),0)+pc(j);return v<34||v%2;}))continue;
 cases.set(n.join(','),g.reps.map(m=>({q:m.reduceRight((a,v)=>4*a+v,0),t:[t]})));profiles.push({ns:n});
}
const r=solveLabels({pts,lines,T:[P],profiles,cases,limit:100000});
const summaries=r.map(({ns,numSystems,searched,nodesTotal,maxNodes,timeouts,solutions})=>({ns,numSystems,searched,nodesTotal,maxNodes,timeouts,solutions}));
const aggregate=Object.fromEntries(['numSystems','searched','nodesTotal','timeouts','solutions'].map(k=>[k,r.reduce((s,o)=>s+(Array.isArray(o[k])?o[k].length:o[k]),0)]));
const report={raw:g.raw,valid:g.valid,reps:g.reps.length,profiles:profiles.length,aggregate,cases:summaries};
console.log(JSON.stringify(report,null,2));
