// Replay for 24 cycles, rank two, moving kernel weight 18.
const {solveLabels}=require("./label-search.js");
function generate() {
 const mul=[[0,0,0,0],[0,1,2,3],[0,2,3,1],[0,3,1,2]], inv=[0,1,3,2], sq=[0,1,3,2];
 const norm=v=>v.map(x=>mul[x][inv[v.find(Boolean)]]);
 const pts=Array.from({length:63},(_,i)=>Array.from({length:3},(_,j)=>(i+1)>>(2*j)&3)).filter(p=>p.find(Boolean)===1);
 const ids=new Map(pts.map((p,i)=>[p.join(""),i]));
 const lines=pts.map(u=>pts.flatMap((p,i)=>u.reduce((s,a,j)=>s^mul[a][p[j]],0)===0?[i]:[]));
 const frame=[[1,0,0],[0,1,0],[0,0,1],[1,1,1]].map(v=>ids.get(v.join("")));
 const possible=pts.flatMap((_,i)=>frame.includes(i)?[]:[i]);
 const hyperovals=[];
 for(const a of possible)for(const b of possible)if(a<b){
  const set=[...frame,a,b];
  if(lines.every(l=>l.filter(i=>set.includes(i)).length<=2))hyperovals.push(set);
 }
 if(hyperovals.length!==1)throw Error("Frame extension count");
 const [T]=hyperovals;
 const permutations=new Set();
 for(const a of T)for(const b of T)for(const c of T)for(const d of T){
  const targets=[a,b,c,d];
  if(new Set(targets).size!==4)continue;
  const cols=[pts[a],pts[b],pts[c]];
  for(const u of [1,2,3])for(const v of [1,2,3]){
   const vmap=p=>[0,1,2].map(j=>mul[p[0]][cols[0][j]]^mul[mul[u][p[1]]][cols[1][j]]^mul[mul[v][p[2]]][cols[2][j]]);
   if(ids.get(norm(vmap([1,1,1])).join(""))!==d)continue;
   for(const conjugate of [false,true]){
    const p=T.map(i=>ids.get(norm(vmap(pts[i].map(x=>conjugate?sq[x]:x))).join("")));
    if(!p.every(i=>T.includes(i)))throw Error("Hyperoval stabilizer");
    permutations.add(p.join(","));
   }
  }
 }
 if(permutations.size!==720)throw Error("Not all hyperoval permutations realized");
 const constraints=lines.map(l=>{
  const secant=l.filter(i=>T.includes(i)).length===2;
  return [l,secant?6:2,7];
 });
 constraints.push([pts.map((_,i)=>i),24,24]);
 const min=[0,0,1,0,2,0,1,0];
 const max=[0,0,1,1,2,2,2,2];
 const intervals=[[1,3,7],[0,2,6],[0,0,4]];
 const reps=[];
 let nodes=0,nLeaves=0;
 function dfs(d){
  nodes++;
  let changed=true;
  while(changed){
   changed=false;
   for(const [l,lower,upper] of constraints){
    let lo=0,hi=0;
    for(const j of l){lo+=min[d[j]];hi+=max[d[j]];}
    if(lower>hi||upper<lo)return;
    for(const j of l){
     const old=d[j],a=Math.max(0,lower-hi+max[old]),b=Math.min(2,upper-lo+min[old]);
     if(a>b)return;
     const next=old&intervals[a][b];
     if(!next)return;
     if(next!==old){d[j]=next;changed=true;}
    }
   }
  }
  let i=-1,best=Infinity;
  for(let j=0;j<21;j++){
   if(d[j]&(d[j]-1)){const gap=max[d[j]]-min[d[j]];if(gap<best){best=gap;i=j;}}
  }
  if(i<0){nLeaves++;reps.push([d.reduce((a,x,k)=>a+max[x]*4**k,0)]);return;}
  for(let m=d[i];m;m&=m-1){const next=d.slice();next[i]=m&-m;dfs(next);}
 }
 dfs(pts.map((_,i)=>T.includes(i)?4:7));
 return {pts,T,lines,nodes,nLeaves,reps};
}
function generateProfiles() {
 const parity=x=>(x^(x>>1)^(x>>2))&1;
 const profiles=new Map(), labelMaps=[];
 for(const a of [1,2,3])for(const b of [1,2,3])if(a!==b)for(const c of [4,5,6,7]){
  labelMaps.push(Array.from({length:8},(_,v)=>(v&1?a:0)^(v&2?b:0)^(v&4?c:0)));
 }
 for(let a=0;a<=6;a++)for(let b=0;b<=6-a;b++)for(let c=0;c<=6-a-b;c++){
  const outside=[a,b,c,6-a-b-c];
  const weight=Array.from({length:3},(_,i)=>outside.reduce((s,n,j)=>s+n*parity((i+1)&j),0));
  if(weight.some(w=>w<3))continue;
  for(let x=0;x<=18;x++)for(let y=0;y<=18-x;y++)for(let z=0;z<=18-x-y;z++){
   const ns=[...outside,x,y,z,18-x-y-z];
   const ws=Array.from({length:6},(_,i)=>i<3?i+1:i+2).map(b=>ns.reduce((s,n,j)=>s+n*parity(b&j),0));
   if(ws.some(w=>w<12||w%2))continue;
   const canonical=labelMaps.map(p=>p.map(j=>ns[j]).join(",")).sort()[0];
   const n=canonical.split(",").map(Number);
   if(!profiles.has(canonical)){
    const tag=Array.from({length:4},(_,i)=>Array(n[i]).fill(i)).flat();
    profiles.set(canonical,{ns:n,tagsets:[tag]});
   }
  }
 }
 return [...profiles.values()];
}
const generated=generate();
const profiles=generateProfiles();
console.log({nodes:generated.nodes,maps:generated.nLeaves,profiles});
const result=solveLabels({...generated,z:7,profiles,limit:100000});
if(result.some(r=>r.timeouts.length||r.solutions.length))throw Error("Incomplete or feasible case");
