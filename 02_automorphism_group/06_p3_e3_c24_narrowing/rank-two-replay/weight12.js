// Replay for 24 cycles, rank two, moving kernel weight 12.
const {solveLabels: solve}=require("./label-search.js");
const {prepareArcs,geometry}=require("./arc-geometry.js");
const report=(record)=>console.log(JSON.stringify(record));
const quiet={log:()=>{}};
const solveLabels=(payload)=>solve({...payload,logger:quiet});
function findTagSequences(T,lines){
 const parity=x=>(x^(x>>1)^(x>>2))&1;
 const fours=lines.map(l=>l.flatMap(p=>T.includes(p)?[T.indexOf(p)]:[])).filter(l=>l.length===4);
 const constraints=[...fours.map(l=>[l,2]),[T.map((_,i)=>i),6]];
 const order=T.map((_,i)=>i).sort((a,b)=>fours.filter(l=>l.includes(b)).length-fours.filter(l=>l.includes(a)).length);
 const pressure=order.map(i=>constraints.flatMap(([l,lower],j)=>l.includes(i)?[j]:[]));
 const ones=constraints.map(()=>[0,0,0]);
 const pending=constraints.map(([l])=>l.length);
 const states=[];
 const tags=Array(T.length).fill(-1);
 function recurse(i,seen){
  if(i===order.length){states.push(tags.slice());return;}
  for(let v=0;v<=Math.min(seen+1,3);v++){
   for(const j of pressure[i]){
    pending[j]--;
    for(let b=1;b<=3;b++)ones[j][b-1]+=parity(b&v);
   }
   if(pressure[i].every(j=>ones[j].every(x=>x+pending[j]>=constraints[j][1]))){
    tags[order[i]]=v;
    recurse(i+1,Math.max(seen,v));
   }
   for(const j of pressure[i]){
    pending[j]++;
    for(let b=1;b<=3;b++)ones[j][b-1]-=parity(b&v);
   }
  }
 }
 recurse(0,0);
 for(const tags of states)if(!fours.every(l=>[1,2,3].every(b=>l.reduce((s,i)=>s+parity(b&tags[i]),0)>=2)))throw Error("Tag bug");
 return {states, order};
}

function profilesFor12(T,fix,states,order){
 const parity=x=>(x^(x>>1)^(x>>2))&1;
 const reindex=fix.map(p=>T.map(i=>T.indexOf(p[i])));
 const powers=T.map((_,i)=>4**i);
 const toKey=tags=>order.reduce((s,j)=>s*4+tags[j],0);
 function normalizedKey(tags,p){
  const rename=[0,-1,-1,-1];
  let free=1,key=0;
  for(const i of order){
   const v=tags[p[i]];
   if(rename[v]<0)rename[v]=free++;
   key=key*4+rename[v];
  }
  return key;
 }
 const tagsByCount=new Map();
 for(const tags of states){
  const key=toKey(tags);
  if(reindex.some(p=>normalizedKey(tags,p)<key))continue;
  const n=Array.from({length:4},(_,i)=>tags.filter(x=>x===i).length);
  const tag=n.join(",");
  if(!tagsByCount.has(tag))tagsByCount.set(tag,[]);
  tagsByCount.get(tag).push(tags);
 }
 const profiles=[];
 for(const [key,tagsets] of tagsByCount){
  const n=key.split(",").map(Number);
  for(let a=0;a<=12;a++)for(let b=0;b<=12-a;b++)for(let c=0;c<=12-a-b;c++){
   const inside=[a,b,c,12-a-b-c];
   const insideKey=inside.join(",");
   if([1,2,3].some(t=>inside.map((_,j)=>inside[j^t]).join(",")<insideKey))continue;
   const ns=[...n,...inside];
   const weights=[1,2,3,5,6,7].map(b=>ns.reduce((s,k,j)=>s+k*parity(b&j),0));
   if(weights.some(w=>w<12||w>22||w%2))continue;
   profiles.push({ns,tagsets});
  }
 }
 return profiles;
}

const {pts,lines,reps,normalized}=prepareArcs(12,4);
report({normalized,shapes:reps.length});
const stats=[];
for(const {T,stabilizer} of reps){
 const g=geometry(pts,lines,T,stabilizer,-1);
 const {states,order}=findTagSequences(T,lines);
 report({shape:T,maps:g.numMaps,mapClasses:g.orbitReps.length,outsidePatterns:states.length});
 const summary={T,profiles:0,systems:0,nodes:0,maxNodes:0,timeouts:[],solutions:[]};
 for(const {key,fix} of g.orbitReps){
  const profiles=profilesFor12(T,fix,states,order);
  const r=solveLabels({pts,lines,T,reps:[[key]],z:7,profiles,limit:200000});
  summary.profiles+=profiles.length;
  for(const s of r){
   summary.systems+=s.numSystems;summary.nodes+=s.nodesTotal;summary.maxNodes=Math.max(summary.maxNodes,s.maxNodes);
   summary.timeouts.push(...s.timeouts.map(x=>({...x,ns:s.ns})));summary.solutions.push(...s.solutions.map(x=>({...x,ns:s.ns})));
  }
 }
 report(summary);stats.push(summary);
}
if(stats.some(r=>r.timeouts.length||r.solutions.length))throw Error("Incomplete or feasible case");
