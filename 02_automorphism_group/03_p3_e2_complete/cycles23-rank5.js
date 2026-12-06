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
 if(A.join(",")==="5,5,5,5,3")continue;
 const result=normalizedFixedForms(A,anchor);
 console.log({A,anchor,...result.score,forms:result.fixed.length});
 forms.push(result);
}


runForms(forms);

