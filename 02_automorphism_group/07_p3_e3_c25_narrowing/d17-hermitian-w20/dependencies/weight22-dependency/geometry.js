// Research replay for a weight-22 fixed word, including the quaternary distance-17 branch.
// The previous proof note treats the outside (1,1,2) restriction separately.
// Use maximum line multiplicity exactly eight. Recover per-label line bounds by binary Walsh inversion.
function generate() {
 const mul=[[0,0,0,0],[0,1,2,3],[0,2,3,1],[0,3,1,2]], inv=[0,1,3,2], sq=[0,1,3,2];
 const pts=Array.from({length:63},(_,i)=>Array.from({length:3},(_,j)=>(i+1)>>(2*j)&3)).filter(p=>p.find(Boolean)===1);
 const T=pts.flatMap((p,i)=>p.filter(Boolean).length===1?[i]:[]);
 const lines=pts.map(u=>pts.flatMap((p,i)=>u.reduce((s,a,j)=>s^mul[a][p[j]],0)===0?[i]:[]));
 const constraints=lines.map(l=>[l,3+2*l.filter(i=>T.includes(i)).length,8]);
 constraints.push([pts.map((_,i)=>i),25,25]);
 const min=[0,0,1,0,2,0,1,0,3,0,1,0,2,0,1,0];
 const max=[0,0,1,1,2,2,2,2,3,3,3,3,3,3,3,3];
 const intervals=[[1,3,7,15],[0,2,6,14],[0,0,4,12],[0,0,0,8]];
 const maps=new Set(), powers=pts.map((_,i)=>4**i);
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
     const old=d[j],a=Math.max(0,lower-hi+max[old]),b=Math.min(3,upper-lo+min[old]);
     if(a>b)return;
     const next=old&intervals[a][b];
     if(!next)return;
     if(next!==old){d[j]=next;changed=true;}
    }
   }
  }
  let i=-1, best=Infinity;
  for(let j=0;j<21;j++){
   if(d[j]&(d[j]-1)){const gap=max[d[j]]-min[d[j]];if(gap<best){best=gap;i=j;}}
  }
  if(i<0){if(!lines.some(l=>l.reduce((s,j)=>s+max[d[j]],0)===8))return;
   nLeaves++;maps.add(d.reduce((a,x,k)=>a+max[x]*powers[k],0));return;}
  for(let m=d[i];m;m&=m-1){const next=d.slice();next[i]=m&-m;dfs(next);}
 }
 dfs(pts.map((_,i)=>T.includes(i)?14:15));
 const ids=new Map(pts.map((p,j)=>[p.join(""),j]));
 const perms=[];
 for(const p of [[0,1,2],[0,2,1],[1,0,2],[1,2,0],[2,0,1],[2,1,0]])
 for(const a of [1,2,3])for(const b of [1,2,3])for(const conjugate of [false,true]){
  perms.push(pts.map(v=>{const x=p.map((j,k)=>mul[[1,a,b][k]][conjugate?sq[v[j]]:v[j]]);
    return ids.get(x.map(y=>mul[y][inv[x.find(Boolean)]]).join(""));}));
 }
 const reps=[];
 for(const q of maps){
  const n=pts.map((_,i)=>Math.floor(q/powers[i])%4);
  reps.push([q]);
  for(const action of perms){let other=0;for(let j=0;j<21;j++)other+=n[action[j]]*powers[j];maps.delete(other);}
 }
 return {pts,T,lines,nodes,nLeaves,reps};
}

module.exports={generate};
