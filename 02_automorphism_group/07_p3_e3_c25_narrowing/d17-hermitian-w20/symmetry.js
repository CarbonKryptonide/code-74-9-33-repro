"use strict";
const {pointAndLineData,outsideRepresentatives}=require('./geometry');
const {pts,lines}=pointAndLineData();const {reps}=outsideRepresentatives({pts,lines});
const mul=[[0,0,0,0],[0,1,2,3],[0,2,3,1],[0,3,1,2]],con=[0,1,3,2];
const ix=new Map(pts.map((p,i)=>[p.join(''),i]));
let out=reps.map(()=>[]);let count=0;
for(let x=0;x<21;x++)for(let y=0;y<21;y++)for(let z=0;z<21;z++){
 if(x==y||x==z||y==z||lines.some(l=>l.includes(x)&&l.includes(y)&&l.includes(z)))continue;
 for(let b=1;b<4;b++)for(let c=1;c<4;c++)for(let cf=0;cf<2;cf++){
  let m=pts.map(p=>{
   if(cf)p=p.map(v=>con[v]);let q=[0,1,2].map(i=>mul[p[0]][pts[x][i]]^mul[mul[p[1]][b]][pts[y][i]]^mul[mul[p[2]][c]][pts[z][i]]);let a=con[q.find(v=>v)];return ix.get(q.map(v=>mul[a][v]).join(''));
  });count++;
  reps.forEach(({outside},i)=>{if(m.every((f,p)=>outside[f]===outside[p]))out[i].push(m);});
 }
}
if(count!==120960)throw Error('bad order');
for(let j=0;j<5;j++){
 if(reps[j].size*out[j].length!==count)throw Error('bad stabilizer');
 console.log(out[j].length);
 for(const a of out[j])console.log(a.join(' '));
}
