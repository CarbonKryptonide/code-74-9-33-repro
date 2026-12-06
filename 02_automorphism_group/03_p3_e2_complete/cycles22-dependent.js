const {dot,words,combos,weights,perms,runForms}=require("./common.js");

const anchor=[1,2,4,8,15], A=[5,5,4,4,4], w0=weights(anchor);
const actions=[];
perms(anchor,p=>actions.push(words.map(v=>p.slice(0,4).reduce((s,x,i)=>s^(v&(1<<i)?x:0),v&16))));
const all=Array.from({length:31},(_,i)=>Array.from({length:10},(_,s)=>{
 const list=[];
 for(let w=0;w<=22;w++){
  if((w+s)%2||3*w+s<34||3*w+s>70||(i===15&&w!==9))continue;
  const lb=A.map(a=>Math.max(0,Math.ceil((2*a+w-s-10)/4)));
  if(w0[i]<lb[0]||w0[i]+lb.slice(1).reduce((a,b)=>a+b,0)>w)continue;
  if(w-w0[i]>(i===15?12:17))continue;
  list.push({w,lower:lb});
 }
 return list;
}));
const fixed=[];
let raw=0,accepted=0;
combos(words.slice(16),9,f=>{
 raw++;
 const S=weights(f);
 if(S.some((s,i)=>!s||!all[i][s].length))return;
 accepted++;
 const key=f.reduce((s,v)=>s|1<<v,0)>>>0;
 if(actions.some(p=>(f.reduce((s,v)=>s|1<<p[v],0)>>>0)<key))return;
 fixed.push({f:[...f],R:S.map((s,i)=>all[i][s])});
});
console.log({raw,accepted,forms:fixed.length});
const forms=[{A,anchor,fixed,score:{raw,accepted}}];

runForms(forms,index=>index===1?[[16,0]]:[]);

