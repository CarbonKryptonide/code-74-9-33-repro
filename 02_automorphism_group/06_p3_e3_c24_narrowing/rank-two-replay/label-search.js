// Shared exact point-label search.
function solveLabels(payload) {
 const {pts,T,lines,reps,z,profiles,limit=30000,logger=console}=payload;
 const parity=x=>(x^(x>>1)^(x>>2))&1;
 const pc=new Uint8Array(65536);for(let i=1;i<65536;i++)pc[i]=pc[i>>1]+(i&1);
 const masks=Array.from({length:7},(_,k)=>Array.from({length:5},(_,j)=>Array.from({length:16},(_,s)=>s).reduce((d,s)=>{
  const n=k<3?Array.from({length:4},(_,i)=>((s>>i)&1)*parity((k+1)&(4+i))).reduce((a,b)=>a+b,0):((s>>(k-3))&1);
  return n===j?d|(1<<s):d;
 },0)));
 const interval=masks.map(m=>Array.from({length:4},(_,lo)=>Array.from({length:4},(_,hi)=>m.reduce((a,x,j)=>j>=lo&&j<=hi?a|x:a,0))));
 const minima=masks.map(m=>Uint8Array.from({length:65536},(_,s)=>m.findIndex(d=>d&s)));
 const maxima=masks.map(m=>Uint8Array.from({length:65536},(_,s)=>{for(let i=4;i>=0;i--)if(m[i]&s)return i;return 0;}));
 const domain=Array.from({length:4},(_,n)=>Array.from({length:16},(_,s)=>s).reduce((a,s)=>pc[s]===n?a|(1<<s):a,0));
 const result=[];
 for(const profile of profiles){
  const {ns,tagsets}=profile;
  const w=Array.from({length:8},(_,b)=>ns.reduce((s,n,i)=>s+n*parity(b&i),0));
  let nodesTotal=0, numSystems=0, maxNodes=0;const timeouts=[],solutions=[];
  for(const [q] of reps){
   const n=pts.map((_,i)=>Math.floor(q/4**i)%4);
   const lineSizes=lines.map(l=>l.reduce((s,i)=>s+n[i],0));
   for(const t of tagsets){
    const tags=pts.map((_,i)=>T.includes(i)?t[T.indexOf(i)]:-1);
    if(payload.filter&&!payload.filter({n,lineSizes,lines,t,T,w,tags}))continue;
    numSystems++;
    if(numSystems%1000===0)logger.log({ns,numSystems,nodesTotal,maxNodes,timeouts:timeouts.length});
    const inside=n.map((x,i)=>x-Number(tags[i]>=0)), vars=pts.flatMap((_,i)=>inside[i]>0?[i]:[]);
    const C=[];
    let infeasible=false;
    for(let j=0;j<lines.length;j++){
     const l=lines[j], totalA=l.reduce((s,i)=>s+inside[i],0), p=l.filter(i=>inside[i]>0), z=lineSizes[j];
     const limits=[];
     for(let b=1;b<4;b++){
      const t=l.reduce((s,i)=>s+(tags[i]>=0?parity(b&tags[i]):0),0);
      const c={p,k:b-1,lo:Math.max(0,Math.ceil((2*z+w[b]-16)/4)-t),hi:totalA-Math.max(0,Math.ceil((2*z+w[b+4]-16)/4)-t)};
      C.push(c);
      limits.push(c);
     }
     const min=[Infinity,Infinity,Infinity,Infinity], max=[-1,-1,-1,-1];
     let possible=false;
     for(let a=limits[0].lo;a<=limits[0].hi;a++)
     for(let b=limits[1].lo;b<=limits[1].hi;b++)
     for(let c=limits[2].lo;c<=limits[2].hi;c++){
      const ab=(a+b-c)/2;
      const counts=[totalA-a-b+ab,a-ab,b-ab,ab];
      if(counts.some((n,i)=>!Number.isInteger(n)||n<0||n>Math.min(p.length,ns[4+i])))continue;
      possible=true;
      for(let i=0;i<4;i++){min[i]=Math.min(min[i],counts[i]);max[i]=Math.max(max[i],counts[i]);}
     }
     if(!possible){infeasible=true;break;}
     for(let i=0;i<4;i++){
      if(min[i]>0||max[i]<p.length)C.push({p,k:3+i,lo:min[i],hi:max[i]});
     }
    }
    if(infeasible)continue;
    for(let i=0;i<4;i++)C.push({p:vars,k:3+i,lo:ns[4+i],hi:ns[4+i]});
    let nodes=0, timed=false;
    function dfs(d){
     if(++nodes>limit){timed=true;return null;}
     let changed;
     do{changed=false;
      for(const {p,k,lo,hi} of C){
       let mn=0,mx=0;for(const j of p){mn+=minima[k][d[j]];mx+=maxima[k][d[j]];}
       if(mn>hi||mx<lo)return null;
       for(const j of p){
        const old=d[j],lower=Math.max(0,lo-(mx-maxima[k][old])),upper=Math.min(3,hi-(mn-minima[k][old]));
        if(lower>upper)return null;const v=old&interval[k][lower][upper];if(!v)return null;
        if(v!==old){d[j]=v;changed=true;}
       }
      }
     }while(changed);
     const scores=new Uint16Array(21);
     for(const {p,k,lo,hi} of C){
      let mn=0,mx=0;
      for(const j of p){mn+=minima[k][d[j]];mx+=maxima[k][d[j]];}
      const score=10-Math.min(6,Math.min(hi-mn,mx-lo));
      for(const j of p)if(maxima[k][d[j]]>minima[k][d[j]])scores[j]+=score;
     }
     let at=-1,best=-1;
     for(const j of vars)if(pc[d[j]]>1){const value=scores[j]/pc[d[j]];if(value>best){at=j;best=value;}}
     if(at<0)return d.map(v=>31-Math.clz32(v));
     for(let m=d[at];m&&!timed;m&=m-1){const next=d.slice();next[at]=m&-m;const ans=dfs(next);if(ans)return ans;}
     return null;
    }
    const answer=dfs(inside.map(v=>domain[v]));nodesTotal+=nodes;maxNodes=Math.max(maxNodes,nodes);
    if(timed)timeouts.push({q,t,nodes,z});if(answer){const r={q,t,nodes,answer};solutions.push(r);logger.log(r);}
   }
  }
  const r={ns,numSystems,nodesTotal,maxNodes,timeouts,solutions};result.push(r);logger.log(r);
 }
 return result;
}

module.exports = {solveLabels};
