const {generate}=require("./geometry.js");
const {solveLabels}=require("./labels.js");
const geometry=generate();
console.log({nodes:geometry.nodes,maps:geometry.nLeaves,classes:geometry.reps.length});
function profileInventory() {
 const parity=x=>(x^(x>>1)^(x>>2))&1;
 const fs=Array.from({length:8},(_,b)=>[4,5,6].reduce((s,v)=>s+parity(b&v),0));
 const maps=[];
 for(const a of [4,5,6])for(const b of [4,5,6])if(a!==b){
  const c=4^5^6^a^b;
  maps.push(Array.from({length:8},(_,v)=>(v&1?a^b:0)^(v&2?a^c:0)^(v&4?a:0)));
 }
 const configs=new Map();
 for(let q=0;q<64;q++){
  const tags=Array.from({length:3},(_,i)=>q>>(2*i)&3);
  if([1,2,3].some(b=>tags.reduce((s,v)=>s+parity(b&v),0)===0))continue;
  for(let a=0;a<=21;a++)for(let b=0;b<=21-a;b++)for(let c=0;c<=21-a-b;c++){
   const ns=Array.from({length:8},(_,i)=>i<4?tags.filter(v=>v===i).length:[a,b,c,21-a-b-c][i-4]);
   const weights=Array.from({length:7},(_,i)=>ns.reduce((s,n,j)=>s+n*parity((i+1)&j),0));
   if(weights.some((w,i)=>((w+fs[i+1])%2)||3*w+fs[i+1]<34||3*w+fs[i+1]>70))continue;
   const key=maps.map(p=>p.map(j=>ns[j]).join(",")+"|"+tags.map(j=>p.indexOf(j)).join(",")).sort()[0];
   const [n,t]=key.split("|");
   if(!configs.has(n))configs.set(n,new Set());
   configs.get(n).add(t);
  }
 }
 return [...configs].map(([n,tags])=>({ns:n.split(",").map(Number),tagsets:[...tags].map(x=>x.split(",").map(Number))}));
}
const profiles=profileInventory();
console.log({profiles:profiles.length,tagsets:profiles.reduce((n,p)=>n+p.tagsets.length,0)});
const generated=geometry;
const result=solveLabels({...generated,z:7,profiles,limit:10000,filter:({lineSizes,lines,w,tags})=>{
 const parity=x=>(x^(x>>1)^(x>>2))&1;
 for(let j=0;j<lines.length;j++){
  const l=lines[j],z=lineSizes[j],t=l.filter(i=>tags[i]>=0).length;
  for(let b=1;b<4;b++){
   const u=l.reduce((s,i)=>s+(tags[i]>=0?parity(b&tags[i]):0),0);
   if(Math.max(0,Math.ceil((2*z+w[b]-16)/4)-u)+Math.max(0,Math.ceil((2*z+w[b+4]-16)/4)-u)>z-t)return false;
  }
 }
 return true;
}});
if(result.some(r=>r.timeouts.length||r.solutions.length))throw Error("Incomplete or feasible case");
