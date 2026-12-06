// Replay for 24 cycles, rank two, moving kernel weight 16.
const {solveLabels: solve}=require("./label-search.js");
const {prepareArcs,geometry}=require("./arc-geometry.js");
const report=(record)=>console.log(JSON.stringify(record));
const quiet={log:()=>{}};
const solveLabels=(payload)=>solve({...payload,logger:quiet});
function profilesFor(T,fix) {
 const parity=x=>(x^(x>>1)^(x>>2))&1;
 const renames=[];
 for(const a of [1,2,3])for(const b of [1,2,3])if(a!==b)renames.push([0,a,b,a^b]);
 const reindex=fix.map(p=>T.map(i=>T.indexOf(p[i])));
 const tagsByCount=new Map();
 const width=T.length;
 for(let key=0;key<4**width;key++){
  const tags=T.map((_,i)=>Math.floor(key/4**i)%4);
  if(renames.some(r=>tags.reduce((s,v,i)=>s+r[v]*4**i,0)<key))continue;
  let canonical=true;
  for(const p of reindex){
   if(renames.some(r=>p.reduce((s,j,i)=>s+r[tags[j]]*4**i,0)<key)){canonical=false;break;}
  }
  if(!canonical)continue;
  const n=Array.from({length:4},(_,i)=>tags.filter(x=>x===i).length);
  const outside=Array.from({length:3},(_,i)=>n.reduce((s,k,j)=>s+k*parity((i+1)&j),0));
  if(outside.some(w=>w<4))continue;
  const tag=n.join(",");
  if(!tagsByCount.has(tag))tagsByCount.set(tag,[]);
  tagsByCount.get(tag).push(tags);
 }
 const profiles=[];
 for(const [key,tagsets] of tagsByCount){
  const n=key.split(",").map(Number);
  for(let a=0;a<=16;a++)for(let b=0;b<=16-a;b++)for(let c=0;c<=16-a-b;c++){
   const inside=[a,b,c,16-a-b-c];
   const insideKey=inside.join(",");
   if([1,2,3].some(t=>inside.map((_,j)=>inside[j^t]).join(",")<insideKey))continue;
   const ns=[...n,...inside];
   const weights=[1,2,3,5,6,7].map(b=>ns.reduce((s,k,j)=>s+k*parity(b&j),0));
   if(weights.some(w=>w<12||w%2))continue;
   profiles.push({ns,tagsets});
  }
 }
 return profiles;
}const {pts,lines,reps}=prepareArcs(8);
const stats=[];
for(const {T,stabilizer} of reps){
 const g=geometry(pts,lines,T,stabilizer);
 for(const {key,fix} of g.orbitReps){
  const profiles=profilesFor(T,fix);
  const r=solveLabels({pts,lines,T,reps:[[key]],z:7,profiles,limit:200000});
  const count={T,key,profiles:profiles.length,numSystems:0,nodes:0,maxNodes:0,timeouts:[],solutions:[]};
  for(const s of r){
   count.numSystems+=s.numSystems;count.nodes+=s.nodesTotal;count.maxNodes=Math.max(count.maxNodes,s.maxNodes);
   count.timeouts.push(...s.timeouts.map(x=>({...x,ns:s.ns})));count.solutions.push(...s.solutions.map(x=>({...x,ns:s.ns})));
  }
  report(count);stats.push(count);
 }
}
if(stats.some(r=>r.timeouts.length||r.solutions.length))throw Error("Incomplete or feasible case");
