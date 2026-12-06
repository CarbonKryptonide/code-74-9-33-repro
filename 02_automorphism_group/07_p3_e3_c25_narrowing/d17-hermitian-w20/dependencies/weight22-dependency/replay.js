const {generate}=require("./geometry.js");
const {solveLabels}=require("./labels.js");
const profiles=[
 {ns:[0,1,1,1,4,6,6,6],tagsets:[[1,2,3]]},
 {ns:[0,1,1,1,5,5,5,7],tagsets:[[1,2,3]]},
 {ns:[0,0,1,2,4,5,6,7],tagsets:[[3,3,2],[3,2,3],[2,3,3]]},
 {ns:[0,0,1,2,5,6,5,6],tagsets:[[3,3,2],[3,2,3],[2,3,3]]},
];
const filter=({lineSizes,lines,w,tags})=>{
 const parity=x=>(x^(x>>1)^(x>>2))&1;
 for(let j=0;j<lines.length;j++){
  const l=lines[j], z=lineSizes[j], t=l.filter(i=>tags[i]>=0).length;
  for(let b=1;b<4;b++){
   const u=l.reduce((s,i)=>s+(tags[i]>=0?parity(b&tags[i]):0),0);
   if(Math.max(0,Math.ceil((2*z+w[b]-16)/4)-u)+Math.max(0,Math.ceil((2*z+w[b+4]-16)/4)-u)>z-t)return false;
  }
 }
 return true;
};
const generated=generate();
console.log({nodes:generated.nodes,maps:generated.nLeaves,classes:generated.reps.length});
const result=solveLabels({...generated,z:8,profiles,filter,limit:20000});
if(result.some(r=>r.timeouts.length||r.solutions.length))throw Error("Incomplete or feasible case");
