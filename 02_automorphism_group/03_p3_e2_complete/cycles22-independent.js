const {dot,words,combos,weights,perms,runForms}=require("./common.js");

const types=[[5,5,5,5,2],[5,5,5,4,3],[5,5,4,4,4]];
const anchor=[1,2,4,8,16], w0=weights(anchor);
const colActions=[];
perms(anchor,p=>colActions.push(words.map(v=>p.reduce((s,x,i)=>s^(v&(1<<i)?x:0),0))));
const allR=types.map(A=>w0.map((u,i)=>Array.from({length:10},(_,s)=>{
 const out=[];
 for(let w=0;w<=22;w++){
  if((w+s)%2||3*w+s<34||3*w+s>70)continue;
  const lower=A.map(a=>Math.max(0,Math.ceil((2*a+w-s-10)/4)));
  if(u<lower[0]||u+lower.slice(1).reduce((x,y)=>x+y,0)>w||w-u>17)continue;
  out.push({w,lower});
 }
 return out;
})));
const masks=allR.map(R=>R.map(rs=>rs.reduce((mask,w,s)=>mask|(w.length&&s?1<<s:0),0)));
const same=masks.every(m=>m.every((x,i)=>x===masks[0][i]));
if(!same)throw Error("Different fixed envelopes");
const order=words.slice(1).map(b=>b-1).sort((i,j)=>w0[i]-w0[j]);
const counts=new Uint8Array(31), labels=[];
const inc=words.map(v=>words.slice(1).map(b=>dot(b,v)));
const range=Array.from({length:10},(_,k)=>Array.from({length:10},(_,j)=>j>=k?((2**(j-k+1)-1)<<k):0));
const fixed=[];
let nodes=0,leaves=0;
function go(start,left){
 nodes++;
 if(!left){
  leaves++;
  const key=labels.reduce((s,v)=>s|1<<v,0)>>>0;
  if(colActions.some(p=>(labels.reduce((s,v)=>s|1<<p[v],0)>>>0)<key))return;
  fixed.push({f:labels.slice(),S:counts.slice()});return;
 }
 for(let v=start;v<=32-left;v++){
  const d=inc[v];let good=true;
  for(const b of order)if((masks[0][b]&range[counts[b]+d[b]][counts[b]+d[b]+left-1])===0){good=false;break;}
  if(!good)continue;
  labels.push(v);for(let b=0;b<31;b++)counts[b]+=d[b];
  go(v+1,left-1);
  labels.pop();for(let b=0;b<31;b++)counts[b]-=d[b];
 }
}
go(1,9);
console.log({nodes,leaves,forms:fixed.length});
const forms=types.map((A,i)=>({A,anchor,fixed:fixed.map(({f,S})=>({f,R:Array.from(S,(s,b)=>allR[i][b][s])})),score:{nodes,leaves}}));

runForms(forms);

