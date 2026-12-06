const {dot,words,combos,weights,perms,candidates,runForms}=require("./common.js");
function normalizedFixedForms(A,anchor) {
 const weight0=weights(anchor);
 const active=words.slice(1).map((_,i)=>i).sort((i,j)=>weight0[i]-weight0[j]);
 const colActions=[];
 const permutable=anchor.includes(15)?anchor.slice(0,5):anchor;
 perms(permutable,perm=>{
  const image=anchor.includes(15)?[...perm.slice(0,4),16]:perm.slice(0,5);
  const action=words.map(v=>image.reduce((l,x,i)=>l^(v&(1<<i)?x:0),0));
  colActions.push(action);
 });
 const R=weight0.map((u,i)=>Array.from({length:7},(_,s)=>{
  const out=[];
  for(let w=0;w<=23;w++){
    if((w+s)%2||3*w+s<34||3*w+s>70)continue;
    const lower=A.map(a=>Math.max(0,Math.ceil((2*a+w-s-12)/4)));
    if(u<lower[0]||u+lower.slice(1).reduce((s,a)=>s+a,0)>w||w-u>23-A[0])continue;
    out.push({w,lower});
  }
  return out;
 }));
 const score={raw:0,all:0};
 const fixed=[];
 combos(words.slice(1),6,f=>{
  score.raw++;
  const S=Array(31);
  for(const i of active){
   const s=f.reduce((s,v)=>s+dot(i+1,v),0);
   if(!s||!R[i][s].length)return;
   S[i]=s;
  }
  score.all++;
  const key=f.reduce((s,v)=>s|1<<v,0)>>>0;
  if(colActions.some(map=>(f.reduce((s,v)=>s|1<<map[v],0)>>>0)<key))return;
  fixed.push({f:[...f],S,R:S.map((s,i)=>R[i][s])});
 });
 return {A,anchor,fixed,score};
}
const shapes=[];
for(let a=0;a<=6;a++)for(let b=a;b<=6;b++)for(let c=b;c<=6;c++)for(let d=c;d<=6;d++)for(let e=d;e<=6;e++){
 const list=[e,d,c,b,a];
 if(list.reduce((x,y)=>x+y,0)!==23)continue;
 if(list.includes(5)){
   const i=list.indexOf(5);list.splice(i,1);list.unshift(5);
   shapes.push({A:list,anchor:[1,2,4,8,16]});
 }else{
   shapes.push({A:list,anchor:[1,2,4,8,16,31]});
   shapes.push({A:list,anchor:[1,2,4,8,15,16]});
 }
}
const forms=[];
for(const {A,anchor} of shapes){
 if(A.join(",")!=="5,5,5,5,3")continue;
 const result=normalizedFixedForms(A,anchor);
 console.log({A,anchor,...result.score,forms:result.fixed.length});
 forms.push(result);
}


function reduceUniqueLast(anchor,f,cand) {
 const maps=[], set=new Set(f);
 perms(anchor,perm=>{
  const map=words.map(v=>perm.reduce((s,x,i)=>s^(v&(1<<i)?x:0),0));
  if(f.every(v=>set.has(map[v])))maps.push(map);
 });
 const key=a=>a.reduce((s,v)=>s|1<<v,0)>>>0;
 const last=cand[3].res;
 return [...cand.slice(0,3),{...cand[3],res:last.filter(c=>maps.every(map=>key(c.choose.map(v=>map[v]))>=key(c.choose)))}];
}

function solveEqualThree({anchor,R,cand}){
 if(cand.slice(1,3).some(c=>c.res.length!==cand[0].res.length||c.res.some((x,i)=>x.choose.join(',')!==cand[0].res[i].choose.join(','))))throw Error('Equal classes must have identical candidate lists.');
 const w0=weights(anchor), options=cand[0].res, last=cand[3].res;
 const columns=Array.from({length:31},(_,i)=>i);
 const blockCount=Math.ceil(options.length/32);
 const bits=columns.map(b=>Array.from({length:64},()=>new Uint32Array(blockCount)));
 for(let i=0;i<options.length;i++)for(let b=0;b<31;b++){
  const bit=1<<options[i].counts[b];
  for(let mask=bit;mask<64;mask++)if(mask&bit)bits[b][mask][i>>>5]|=1<<(i&31);
 }
 const support=columns.map(b=>bits[b].reduce((s,bitset,i)=>i>0&&(i&(i-1))===0&&bitset.some(Boolean)?s|i:s,0));
 const intersection=new Uint32Array(blockCount);
 const wordMask=columns.map(()=>0);
 function findBitset(first){
  const start=first>>>5;
  const begin=~((1<<(first&31))-1);
  let initialized=false;
  for(const b of keyOrder){
   const a=bits[b][wordMask[b]];
   let nonempty=0;
   if(!initialized){
    intersection[start]=a[start]&begin;nonempty|=intersection[start];
    for(let i=start+1;i<blockCount;i++){intersection[i]=a[i];nonempty|=a[i];}
    initialized=true;
   }else{
    for(let i=start;i<blockCount;i++){intersection[i]&=a[i];nonempty|=intersection[i];}
   }
   if(!nonempty)return false;
  }
  return true;
 }
 let keyOrder=columns;
 let pairs=0,outerTests=0;
 const pairsBits=new Uint32Array(blockCount);
 for(const end of last){
  const table=columns.map(b=>{
   const m=new Uint8Array(36);
   for(const {w,lower} of R[b]){
    if(end.counts[b]<lower[4])continue;
    const sum=w-w0[b]-end.counts[b], lo=lower[1];
    for(let a=lo;a<6;a++)for(let j=lo;j<6;j++){
     const k=sum-a-j;
     if(k>=lo&&k<6&&(support[b]&(1<<a))&&(support[b]&(1<<j))&&(support[b]&(1<<k)))m[a*6+j]|=1<<k;
    }
   }
   return m;
  });
  if(table.some(m=>!m.some(Boolean)))continue;
  const sec=table.map(row=>Array.from({length:6},(_,a)=>Array.from(row.slice(a*6,a*6+6)).reduce((s,k,j)=>s|(k?1<<j:0),0)));
  const measure=table.map(row=>row.filter(Boolean).length);
  keyOrder=columns.slice().sort((a,b)=>measure[a]-measure[b]);
  for(let i=0;i<options.length;i++){
   const first=options[i];outerTests++;
   for(let b=0;b<31;b++)wordMask[b]=sec[b][first.counts[b]];
   if(wordMask.some(m=>!m)||!findBitset(i))continue;
   pairsBits.set(intersection);
   for(let n=i>>>5;n<blockCount;n++)for(let m=pairsBits[n];m;){
    const bit=m&-m;m^=bit;
    const j=32*n+31-Math.clz32(bit),second=options[j];pairs++;
    for(let b=0;b<31;b++)wordMask[b]=table[b][6*first.counts[b]+second.counts[b]];
    if(!findBitset(j))continue;
    const kWord=intersection.findIndex((x,h)=>h>=(j>>>5)&&x);
    const k=32*kWord+31-Math.clz32(intersection[kWord]&-intersection[kWord]);
    return {outerTests,pairs,witness:[first.choose,second.choose,options[k].choose,end.choose]};
   }
  }
 }
 return {outerTests,pairs,witness:[]};
}

const report=[];
for(const {A,anchor,fixed,score} of forms){
 const weight0=weights(anchor);
 const counts={envelopes:fixed.length, withFourBuckets:0, subsets:0, subsetNodes:0, visits:0, choices:0, witnesses:[]};
 for(const {f,R} of fixed){
  const cand=[];
  for(const index of Array.from({length:4},(_,i)=>i+1).sort((i,j)=>A[i]-A[j])){
   const value=candidates(A,R,index,weight0);
   counts.subsets+=value.res.length;counts.subsetNodes+=value.nodes;cand[index-1]=value;
   if(!value.res.length)break;
  }
  if(cand.length!==4||cand.filter(c=>c?.res.length).length!==4)continue;
  counts.withFourBuckets++;
  const filtered=reduceUniqueLast(anchor,f,cand);
  const result=solveEqualThree({A,anchor,R,cand:filtered});
  console.log({f,last:filtered[3].res.length,...result});
  counts.visits+=result.outerTests;counts.choices+=result.pairs;
  if(result.witness.length)counts.witnesses.push({f,configs:result.witness});
 }
 const {visits:outerTests,choices:compatiblePairs,...rest}=counts;
 const entry={A,anchor,score,...rest,outerTests,compatiblePairs};report.push(entry);console.log(JSON.stringify(entry));
}
if(report.some(r=>r.witnesses.length))throw Error('A feasible assignment survives.');

