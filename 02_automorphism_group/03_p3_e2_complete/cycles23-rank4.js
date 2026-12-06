
const {dot,words,combos,weights,candidates,solveClassLists}=require("./common.js");
function collect(Atypes,fixedForms,possibleForms,weight0,anchor){
 const aggregate=[];

for(const A of Atypes)for(const f of fixedForms){
 const S=weights(f), R=possibleForms(A,S);
 if(R.some(x=>!x.length))continue;
 const cand=A.slice(1).map((a,i)=>candidates(A,R,i+1,weight0)); 

 aggregate.push({A,f,S,R,cand,anchor});
}
return aggregate;

}

function formsWithSix() {
 const fixedUniverse=words.filter(v=>dot(19,v)===0&&dot(16,v)===1);
 const weight0=weights([1,2,4,8,15,16]);
const fixedForms=[];
const colActions=[];
function addPerm(p){
 const ims=p.slice(0,4).map(j=>[1,2,4,8,15][j]);
 colActions.push(words.map(a=>ims.reduce((v,l,i)=>v^(a&(1<<i)?l:0),a&16)));
}
for(const a of [0,1])for(const b of [2,3,4])for(const c of [2,3,4])if(b!==c)addPerm([a,1-a,b,c,9-b-c]);
combos(fixedUniverse,6,f=>{
 const key=f.reduce((s,v)=>s|(1<<v),0)>>>0;
 if(colActions.some(map=>(f.reduce((s,v)=>s|(1<<map[v]),0)>>>0)<key))return;
 fixedForms.push([...f]);
});
const Atypes=[[6,6,5,4,2],[6,6,4,4,3],[6,5,4,4,4]];
function possibleForms(A,S){
 const ranges=Array.from({length:31},(_,i)=>{
  const b=i+1,s=S[i],u=weight0[i],out=[];
  for(let w=0;w<=23;w++){
   if((w+s)%2||3*w+s<34||3*w+s>70||(b===19&&w!==12)||(b===16&&w!==10))continue;
   const lower=A.map(a=>Math.max(0,Math.ceil((2*a+w-s-12)/4)));
   if(u<lower[0]||u+lower.slice(1).reduce((s,a)=>s+a,0)>w||w-u>17)continue;
   out.push({w,lower});
  }
  return out;
 });
 return ranges;
}

 const anchor=[1,2,4,8,15,16];
 return collect(Atypes,fixedForms,possibleForms,weight0,anchor);
}

function formsWithoutSix() {
 const fixedUniverse=words.filter(v=>v!==0&&dot(7,v)===0);
 const weight0=weights([1,2,4,8,16]);
const fixedForms=[];
const colActions=[];
for(const a of [0,1,2])for(const b of [0,1,2])if(a!==b)for(const c of [3,4]){
 const p=[a,b,3-a-b,c,7-c];
 colActions.push(words.map(v=>p.reduce((s,j,k)=>s|((v>>k)&1)<<j,0)));
}
combos(fixedUniverse,6,f=>{
 const key=f.reduce((s,v)=>s|(1<<v),0)>>>0;
 if(colActions.some(map=>(f.reduce((s,v)=>s|(1<<map[v]),0)>>>0)<key))return;
 if(weights(f).filter(s=>!s).length!==1)return;
 fixedForms.push([...f]);
});
const Atypes=[[5,5,5,5,3]];
function possibleForms(A,S){
 const ranges=Array.from({length:31},(_,i)=>{
  const b=i+1,s=S[i],u=weight0[i],out=[];
  for(let w=0;w<=23;w++){
   if((w+s)%2||3*w+s<34||3*w+s>70||(b===7&&w!==14))continue;
   const lower=A.map(a=>Math.max(0,Math.ceil((2*a+w-s-12)/4)));
   if(u<lower[0]||u+lower.slice(1).reduce((s,a)=>s+a,0)>w||w-u>18)continue;
   out.push({w,lower});
  }
  return out;
 });
 return ranges;
}

 const anchor=[1,2,4,8,16];
 return collect(Atypes,fixedForms,possibleForms,weight0,anchor);
}

const results=[];
for(const form of [...formsWithSix(),...formsWithoutSix()]){
 const result=solveClassLists(form);
 const row={A:form.A,f:form.f,classSubsets:form.cand.map(c=>c.res.length),...result};
 results.push(row);
 console.log(JSON.stringify(row));
}
if(results.some(r=>r.witness.length))throw Error("A feasible assignment survives.");

