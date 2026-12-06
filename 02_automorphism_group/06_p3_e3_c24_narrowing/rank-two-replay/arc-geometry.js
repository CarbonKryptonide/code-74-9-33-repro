// Projective points, cap orbits and multiplicity maps in PG(2,4).
function prepareArcs(target,cap=3) {
 const mul=[[0,0,0,0],[0,1,2,3],[0,2,3,1],[0,3,1,2]], inv=[0,1,3,2], sq=[0,1,3,2];
 const norm=v=>v.map(x=>mul[x][inv[v.find(Boolean)]]);
 const pts=Array.from({length:63},(_,i)=>Array.from({length:3},(_,j)=>(i+1)>>(2*j)&3)).filter(p=>p.find(Boolean)===1);
 const ids=new Map(pts.map((p,i)=>[p.join(""),i]));
 const lines=pts.map(u=>pts.flatMap((p,i)=>u.reduce((s,a,j)=>s^mul[a][p[j]],0)===0?[i]:[]));
 const frame=[[1,0,0],[0,1,0],[0,0,1],[1,1,1]].map(v=>ids.get(v.join("")));
 const possible=pts.flatMap((_,i)=>frame.includes(i)?[]:[i]);
 const candidates=[];
 function rec(chosen,start){
  if(chosen.length===target){candidates.push(chosen);return;}
  for(let i=start;i<=possible.length-(target-chosen.length);i++){
   const s=[...chosen,possible[i]];
   if(lines.every(l=>l.filter(j=>s.includes(j)).length<=cap))rec(s,i+1);
  }
 }
 rec(frame,0);
 const cache=new Map();
 function matrices(a,b,c,d){
  const key=a*21**3+b*21**2+c*21+d;
  if(cache.has(key))return cache.get(key);
  const maps=[];
  if(new Set([a,b,c,d]).size===4&&lines.every(l=>[a,b,c,d].filter(j=>l.includes(j)).length<=2)){
   for(const u of [1,2,3])for(const v of [1,2,3]){
    const cols=[pts[a],pts[b],pts[c]];
    const action=p=>[0,1,2].map(j=>mul[p[0]][cols[0][j]]^mul[mul[u][p[1]]][cols[1][j]]^mul[mul[v][p[2]]][cols[2][j]]);
    if(ids.get(norm(action([1,1,1])).join(""))!==d)continue;
    for(const conjugate of [false,true]){
     const forward=pts.map(p=>ids.get(norm(action(p.map(x=>conjugate?sq[x]:x))).join("")));
     const back=[];
     for(let i=0;i<21;i++)back[forward[i]]=i;
     maps.push({forward,back});
    }
   }
  }
  cache.set(key,maps);return maps;
 }
 const todo=new Set(candidates.map(S=>S.reduce((a,j)=>a|1<<j,0)));
 const reps=[];
 for(const mask of todo){
  const T=pts.flatMap((_,j)=>mask&(1<<j)?[j]:[]);
  const stabilizer=[];
  for(const a of T)for(const b of T)for(const c of T)for(const d of T){
   for(const {forward,back} of matrices(a,b,c,d)){
    const image=T.reduce((s,j)=>s|1<<back[j],0);
    todo.delete(image);
    if(image===mask)stabilizer.push(forward);
   }
  }
  reps.push({T,stabilizer});
 }
 return {pts,lines,reps,normalized:candidates.length};
}
function geometry(pts,lines,T,stabilizer,constant=1){ const constraints=lines.map(l=>[l,Math.max(0,constant+2*l.filter(i=>T.includes(i)).length),7]);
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
 dfs(pts.map((_,i)=>T.includes(i)?6:7));
 const partitions=new Set(reps.map(([x])=>x));
 const orbitReps=[];
 for(const key of partitions){
  const counts=pts.map((_,i)=>Math.floor(key/4**i)%4);
  const fix=[];
  for(const p of stabilizer){
   const dest=p.reduce((s,i,j)=>s+counts[i]*4**j,0);
   partitions.delete(dest);
   if(dest===key)fix.push(p);
  }
  orbitReps.push({key,fix});
 }
 return {nodeCount:nodes,numMaps:nLeaves,orbitReps};
}
module.exports = {prepareArcs,geometry};
