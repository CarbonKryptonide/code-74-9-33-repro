
const dot=(a,b)=>{let z=a&b;z^=z>>2;z^=z>>1;z^=z>>4;return z&1;};
const words=Array.from({length:32},(_,i)=>i);
function combos(arr,n,visit,start=0,stack=[]){
 if(!n){visit(stack);return;}
 for(let i=start;i<=arr.length-n;i++){stack.push(arr[i]);combos(arr,n-1,visit,i+1,stack);stack.pop();}
}
function weights(labels){return words.map(b=>labels.reduce((s,v)=>s+dot(b,v),0)).slice(1);}

function perms(arr,visit,stack=[]){
 if(!arr.length){visit(stack);return;}
 for(let i=0;i<arr.length;i++){
  stack.push(arr[i]);perms(arr.filter((_,j)=>j!==i),visit,stack);stack.pop();
 }
}

function bucketMasks(A,R,index,weight0){
 return R.map((rs,b)=>{
  let mask=0;
  for(const {w,lower} of rs){
   const numericalMaximum=Math.min(A[index],w-weight0[b]-lower.reduce((s,x,j)=>s+(j>0&&j!==index?x:0),0));
   const numericalMinimum=Math.max(lower[index],w-weight0[b]-A.reduce((s,x,j)=>s+(j>0&&j!==index?x:0),0));
   for(let u=numericalMinimum;u<=numericalMaximum;u++)mask|=1<<u;
  }
  return mask;
 });
}
function candidates(A,R,index,weight0,forced=[]){
 const constraints=bucketMasks(A,R,index,weight0)
 const a=A[index], res=[], nodes={total:0};
 const inc=words.map(v=>words.slice(1).map(b=>dot(b,v)));
 const range=Array.from({length:8},(_,k)=>Array.from({length:8},(_,j)=>j>=k?((2**(j-k+1)-1)<<k):0));
 const counts=new Uint8Array(31), choose=[];
 function go(start,left){
  nodes.total++;
  if(!left){res.push({choose:choose.slice(),counts:counts.slice()});return;}
  for(let v=start;v<=32-left;v++){
   const d=inc[v];
   let good=true;
   for(let b=0;b<31;b++)if((constraints[b]&range[counts[b]+d[b]][counts[b]+d[b]+left-1])===0){good=false;break;}
   if(!good)continue;
   choose.push(v);for(let b=0;b<31;b++)counts[b]+=d[b];
   go(v+1,left-1);
   choose.pop();for(let b=0;b<31;b++)counts[b]-=d[b];
  }
 }
 go(0,a);return {res,nodes:nodes.total};
}

function solveClassLists({A,anchor,R,cand},options={}){
 const w0=weights(anchor);
 const minMask=Array.from({length:9},(_,i)=>~((1<<i)-1));
 const convolve=(a,b)=>{
  let s=0;
  while(a){const bit=a&-a;a^=bit;s|=b<<(31-Math.clz32(bit));}
  return s;
 };
 const nodes={visits:0,choices:0};const witness=[];
 function dfs(lists) {
  nodes.visits++;
  let changed=true;
  while(changed){
   changed=false;
   const targets=Array.from({length:4},()=>Array(31).fill(0));
   for(let b=0;b<31;b++){
    const present=lists.map(l=>l.reduce((m,x)=>m|1<<x.counts[b],0));
    let relevant=false;
    for(const {w,lower} of R[b]){
     const required=w-w0[b], valueMasks=present.map((m,i)=>m&minMask[lower[i+1]]);
     if(valueMasks.some(m=>!m))continue;
     const [a,b2,c,d]=valueMasks;
     const ab=convolve(a,b2), cd=convolve(c,d);
     if(!((convolve(ab,cd)>>>required)&1))continue;
     relevant=true;
     const other=[convolve(b2,cd),convolve(a,cd),convolve(d,ab),convolve(c,ab)];
     for(let i=0;i<4;i++){
      for(let m=valueMasks[i];m;){
       const first=m&-m;m^=first;
       const u=31-Math.clz32(first);
       if(u<=required&&((other[i]>>>(required-u))&1))targets[i][b]|=first;
      }
     }
    }
    if(!relevant)return;
   }
   lists=lists.map((list,i)=>{
    const next=list.filter(c=>targets[i].every((m,b)=>((m>>c.counts[b])&1)));
    if(next.length!==list.length)changed=true;
    return next;
   });
   if(lists.some(l=>!l.length))return;
  }
  let index=-1,size=Infinity;
  for(let i=0;i<4;i++)if(lists[i].length>1&&lists[i].length<size){index=i;size=lists[i].length;}
  if(index<0){witness.push(lists.map(l=>l[0].choose));return;}
  for(const choice of lists[index]){
   nodes.choices++;
   const next=lists.slice();next[index]=[choice];dfs(next);
   if(witness.length&&options.stopAtFirst)return;
  }
 }
 const lists=cand.map(c=>c.res);
 if(lists.every(l=>l.length))dfs(lists);
 return {nodes,witness};
}

function runForms(forms, forced=()=>[]) {
 const report=[];
 for(const {A,anchor,fixed,score} of forms){
  const weight0=weights(anchor);
  const counts={forms:fixed.length, systemsWithAllClasses:0, classSubsets:0,classSubsetNodes:0,visits:0,choices:0,witnesses:[]};
  const order=[1,2,3,4].sort((i,j)=>A[i]-A[j]);
  for(const {f,R} of fixed){
   const cand=[];
   for(const index of order){
    const value=candidates(A,R,index,weight0,forced(index));
    counts.classSubsets+=value.res.length;
    counts.classSubsetNodes+=value.nodes;
    if(!value.res.length)break;
    cand[index-1]=value;
   }
   if(cand.filter(Boolean).length!==4)continue;
   counts.systemsWithAllClasses++;
   const result=solveClassLists({A,anchor,R,cand},{stopAtFirst:true});
   counts.visits+=result.nodes.visits;counts.choices+=result.nodes.choices;
   if(result.witness.length)counts.witnesses.push({f,configs:result.witness});
  }
  const entry={A,anchor,score,...counts};report.push(entry);console.log(JSON.stringify(entry));
 }
 if(report.some(r=>r.witnesses.length))throw Error("A feasible assignment survives.");
 return report;
}
module.exports={dot,words,combos,weights,perms,candidates,solveClassLists,runForms};

