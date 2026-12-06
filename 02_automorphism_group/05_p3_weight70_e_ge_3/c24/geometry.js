'use strict';
const assert=require('node:assert/strict');const M=[[0,0,0,0],[0,1,2,3],[0,2,3,1],[0,3,1,2]], inv=[0,1,3,2],add=(p,q)=>p.map((x,i)=>x^q[i]),scale=(u,p)=>p.map(x=>M[u][x]), norm=p=>scale(inv[p.find(Boolean)],p).join('');
const all=Array.from({length:63},(_,i)=>[(i+1)&3,(i+1)>>2&3,(i+1)>>4&3]);const pts=all.filter(v=>v.find(Boolean)===1);
const lines=pts.map(u=>pts.flatMap((p,i)=>p.reduce((a,x,j)=>a^M[x][u[j]],0)===0?[i]:[]));
const P=0;assert.deepEqual(pts[P],[1,0,0]);const pencil=lines.filter(l=>l.includes(P));const groups=pencil.map(l=>l.filter(i=>i!==P));const other=lines.filter(l=>!l.includes(P));const orbits=[];
function geom(){
 const wanted=[5,5,4,4,4];
 const id=new Map(pts.map((p,i)=>[p.join(''),i]));
 const actions=[];for(const b of all)if(b[1]||b[2])for(const c of all){
  if(M[b[1]][c[2]]===M[b[2]][c[1]])continue;
  for(const sq of [false,true]){
   const perm=pts.map(p=>{const [x,y,z]=sq?p.map(a=>inv[a]):p;return id.get(norm(add(add([x,0,0],scale(y,b)),scale(z,c))));});
   if([0,1].every(j=>groups[0].includes(perm[groups[j][0]])||groups[1].includes(perm[groups[j][0]])))actions.push(perm);
  }
 }
 assert.equal(actions.length,576);
 const vecs=wanted.map(w=>Array.from({length:81},(_,k)=>[0,1,2,3].map(j=>Math.floor(k/3**j)%3)).filter(a=>a.reduce((s,v)=>s+v,0)===w));
 const keys=new Set, m=Array(21).fill(0);m[P]=2;
 let valid=0, raw=0;
 function visit(i){
  if(i<5){for(const v of vecs[i]){for(let j=0;j<4;j++)m[groups[i][j]]=v[j];visit(i+1);}return;}
  raw++;for(const l of other){let z=0;for(const j of l)z+=m[j];if(z<4||z>7)return;}
  const q=m.reduceRight((s,x)=>3*s+x,0);valid++;if(keys.has(q))return;
  for(const p of actions){let k=0;for(let i=20;i>=0;i--)k=3*k+m[p[i]];keys.add(k);}
  orbits.push(m.slice());
 }
 visit(0); assert.equal(keys.size,valid);
 return {raw,valid,reps:orbits};
}
module.exports={geom,pts,lines,P};
if(require.main===module){const r=geom();console.log(r.raw,r.valid,r.reps.length);}
