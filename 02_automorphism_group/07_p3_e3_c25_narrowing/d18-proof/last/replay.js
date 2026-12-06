"use strict";

const assert = require("node:assert/strict");

const fieldProduct = [
  [0, 0, 0, 0], [0, 1, 2, 3], [0, 2, 3, 1], [0, 3, 1, 2],
];
const parity = x => (x ^ (x >> 1) ^ (x >> 2)) & 1;

function pointAndLineData() {
  const pts = [];
  for (let bits = 1; bits < 64; bits++) {
    const point = [0, 2, 4].map(shift => (bits >> shift) & 3);
    if (point.find(Boolean) === 1) pts.push(point);
  }
    const lines = pts.map(u => pts.flatMap((p, i) => {
    const product = u.reduce((total, value, j) => total ^ fieldProduct[value][p[j]], 0);
    return product === 0 ? [i] : [];
  }));
  assert.equal(pts.length, 21);
  assert(lines.every(line => line.length === 5));
  return { pts, lines };
}

function geometry() {
 const {pts,lines}=pointAndLineData();
 const full=(1<<21)-1;
 const p=Uint8Array.from({length:full+1},()=>0);
 for(let s=1;s<=full;s++)p[s]=p[s>>1]+(s&1);
 const lineMasks=lines.map(line=>line.reduce((s,x)=>s|(1<<x),0));
 const index=new Map(pts.map((p,i)=>[p.join(""),i]));
 const inv=[0,1,3,2];
 const ops=[
  ([a,b,c])=>[b,a,c],([a,b,c])=>[a,c,b],
  ([a,b,c])=>[fieldProduct[2][a],b,c],([a,b,c])=>[a^b,b,c],
  p=>p.map(x=>inv[x]),
 ].map(f=>pts.map(p=>{const v=f(p);return index.get(v.map(x=>fieldProduct[x][inv[v.find(Boolean)]]).join(""));}));
 const dSets=new Set();
 for(let mask=0;mask<=full;mask++){
   if(p[mask]<5||p[mask]>10)continue;
   let seen=0,ok=true;
   for(const l of lineMasks){
     const inter=l&mask,count=p[inter];
     if(count>3||(count===1&&(seen&inter))){ok=false;break;}
     if(count===1)seen|=inter;
   }
   if(ok)dSets.add(mask);
 }
 const orbitData=[];
 for(const d of dSets){
   dSets.delete(d);
   const orbit=[d];
   for(let at=0;at<orbit.length;at++){
     const ints=pts.flatMap((_,j)=>((orbit[at]>>j)&1)?[j]:[]);
     for(const a of ops){
       const next=ints.reduce((s,i)=>s|(1<<a[i]),0);
       if(dSets.delete(next))orbit.push(next);
     }
   }
   orbitData.push({d,size:orbit.length});
 }
 const result=[];
 for(const {d,size} of orbitData){
   const zeros=full^d,k=p[d]-4,zones=[];
   for(let s=zeros;;s=(s-1)&zeros){
     if(p[s]===k){
       let fifth=0,ok=true;
       for(const line of lineMasks){
         const double=line&d;
         if(!double){continue;}
         const n=p[double]-p[line&s];
         if(n!==0&&n!==2){ok=false;break;}
         if(n===0){if(fifth&double){ok=false;break;}fifth|=double;}
       }
       if(ok&&fifth===d)zones.push(s);
     }
     if(s===0)break;
   }
   result.push({d,size,zones});
 }
 return {result,pts,lines};
}

function fixedProfiles() {
  const weights = Array(8).fill(0);
  const candidates = [];
  const key = counts => counts.map(x => String(x).padStart(2, "0")).join("");
  const changes = [];
  for (const a of [1, 2, 3]) {
    for (const b of [1, 2, 3]) {
      if (a === b) continue;
      for (let h = 0; h < 4; h++) {
        const lower = [0, a, b, a ^ b];
        changes.push(lower.concat(lower.map(x => 4 | (x ^ h))));
      }
    }
  }
  function visit(message) {
    if (message < 8) {
      for (const w of [12, 14]) {
        if (message === 4 && w !== 14) continue;
        weights[message] = w;
        visit(message + 1);
      }
      return;
    }
    const counts = [0];
    for (let v = 1; v < 8; v++) {
      const sum = weights.reduce((total, w, b) => total + (2 * parity(b & v) - 1) * w, 0);
      if (sum < 0 || sum % 4) return;
      counts.push(sum / 4);
    }
    counts[0] = 25 - counts.reduce((sum, n) => sum + n, 0);
    if (counts[0] < 0) return;
    if (changes.some(map => key(map.map(i => counts[i])) < key(counts))) return;
    const q = weights.map(w => (w / 2) % 2);
    const radical = q.flatMap((value, b) =>
      q.every((x, a) => x === (q[a ^ b] ^ value)) ? [b] : []);
    const singularPlane = q.some((value, a) => a && !value &&
      q.some((x, b) => b && a !== b && !x && !q[a ^ b]));
    const gauss = q.reduce((sum, v) => sum + 1 - 2 * v, 0);
    candidates.push({ counts, radical, singularPlane, gauss });
  }
  visit(1);
  return candidates;
}


const charts=[];
for(const {d,zones} of geometry().result)for(const e of zones){
 const {pts,lines}=pointAndLineData();const m=pts.map((_,i)=>1+((d>>i)&1)-((e>>i)&1));
 const pencils=pts.map((_,i)=>lines.flatMap((l,j)=>l.includes(i)?[j]:[]));
 const order=pts.flatMap((_,i)=>m[i]?[i]:[]).sort((i,j)=>m[j]-m[i]);
 const chartsForW={};
 for(const w of [12,14]){
 const lineMax=lines.map(l=>Math.floor((l.reduce((s,i)=>s+m[i],0)-(w-16)/2)/2));
 const remainingMax=Array(order.length+1).fill(0);for(let k=order.length-1;k>=0;k--)remainingMax[k]=remainingMax[k+1]+Math.min(w===12?1:2,m[order[k]]);
 const vals=Array(21).fill(0),out=[];
 function dfs(k,remain){
 if(remain<0||remain>remainingMax[k])return;
 if(k===order.length){out.push(vals.slice());return;}
 const i=order[k],max=Math.min(w===12?1:2,m[i],...pencils[i].map(j=>lineMax[j]));
 for(let a=0;a<=max;a++){
 vals[i]=a;dfs(k+1,remain-a);for(const j of pencils[i])lineMax[j]--;
 }
 for(const j of pencils[i])lineMax[j]+=max+1;
 }
 dfs(0,25-w);chartsForW[w]=out;
 }
 charts.push({d,e,m,pts,lines,chartsForW});
}
const profiles=[[2,2,3,4,3,4,3,4],[2,3,3,3,2,4,4,4],[1,3,3,4,3,4,4,3]];
const par=x=>(x^(x>>1)^(x>>2))&1;
const pop=x=>{let a=0;for(;x;x&=x-1)a++;return a;};
const masks=Array.from({length:3},(_,m)=>Array.from({length:256},(_,s)=>s).filter(s=>pop(s)===m));
const out=Array.from({length:8},(_,b)=>Array.from({length:256},(_,s)=>{let n=0;for(let v=0;v<8;v++)n+=((s>>v)&1)*(1-par(v&b));return n;}));
function solve({m, chartsForW:charts},p){
 const w=Array.from({length:7},(_,i)=>p.reduce((s,n,v)=>s+n*par((i+1)&v),0));
 const initial=m.map((n,i)=>masks[n].filter(s=>n!==2||w.every((k,j)=>k!==12||out[j+1][s]!==2)));
 const pivot=w.findIndex(x=>x===12);
 let visits=0,timed=false;
 function dfs(D,C){
  if(++visits>20000){timed=true;return null;}
  let ch;
  // Enforce pairwise compatibility of the two projections differing by the pivot character.
  if(C[pivot].length===1){
    const z=C[pivot][0];
    for(let a=1;a<=7;a++){
      const b=a^(pivot+1); if(b<=a)continue;
      const key=(c,rev)=>{let s=0;for(let i=0;i<21;i++)if(m[i]<2||z[i]===0){
        const x=rev?(z[i]===0?m[i]-c[i]:c[i]):c[i];
        s=3*s+x;
      }return s;};
      const table=new Map();
      for(const f of C[b-1]){const h=key(f,true);if(!table.has(h))table.set(h,[]);table.get(h).push(f);}
      const aa=[],bb=new Set();
      for(const f of C[a-1]){
        let ok=false;
        for(const g of table.get(key(f,false))??[]){
          if(f.every((x,i)=>m[i]!==2||z[i]!==1||((x+g[i])&1))){ok=true;bb.add(g);}
        }
        if(ok)aa.push(f);
      }
      if(!aa.length)return null;
      C[a-1]=aa;C[b-1]=[...bb];
    }
  }
  do {
   ch=false;
   for(let v=0;v<8;v++){
    const bit=1<<v;
    let lo=0,hi=0;
    const forced=D.map(d=>d.every(s=>s&bit)), allowed=D.map(d=>d.some(s=>s&bit));
    for(let i=0;i<21;i++){lo+=forced[i];hi+=allowed[i];}
    if(lo>p[v]||hi<p[v]) return null;
    if(lo===p[v]||hi===p[v]) for(let i=0;i<21;i++)if(allowed[i]&&!forced[i]){
     D[i]=D[i].filter(s=>Boolean(s&bit)===(hi===p[v]));ch=true;
    }
   }
   for(let k=0;k<7;k++){
    const a=out[k+1], possible=D.map(d=>d.reduce((mask,s)=>mask|(1<<a[s]),0));
    const next=C[k].filter(c=>c.every((n,i)=>possible[i]&(1<<n)));
    if(!next.length)return null;
    if(next.length!==C[k].length){ch=true;C[k]=next;}
    const unions=Array(21).fill(0);
    for(const c of next)for(let i=0;i<21;i++)unions[i]|=1<<c[i];
    for(let i=0;i<21;i++){
     const reduced=D[i].filter(s=>unions[i]&(1<<a[s]));
     if(!reduced.length)return null;
     if(reduced.length!==D[i].length){ch=true;D[i]=reduced;}
    }
   }
  }while(ch);
  let id=-1,best=Infinity,proj=-1;
  for(let i=0;i<21;i++) if(D[i].length>1&&D[i].length<best){id=i;best=D[i].length;}
  for(let k=0;k<7;k++)if(C[k].length>1&&C[k].length<=best){proj=k;best=C[k].length;}
  if(C[pivot].length>1)proj=pivot;
  if(proj>=0){
   for(const c of C[proj]){const c2=C.slice();c2[proj]=[c];const r=dfs(D.slice(),c2);if(r||timed)return r;}
   return null;
  }
  if(id<0)return D.map(d=>d[0]);
  for(const s of D[id]){const d2=D.slice();d2[id]=[s];const r=dfs(d2,C.slice());if(r||timed)return r;}
  return null;
 }
 const result=dfs(initial,w.map(x=>charts[x]));
 return {visits,timed,result};
}
const results=charts.map(c=>profiles.map(p=>solve(c,p)));
assert.equal(results.length,7);
assert.deepEqual(results.map(row=>row.map(x=>x.visits)), [[1,1,1],[22,22,22],[1,1,1],[9,9,9],[9,9,9],[1,1,28],[1,1,52]]);
assert(results.every(row=>row.every(({timed,result})=>!timed&&result===null)));
console.log(JSON.stringify(results.map(row=>row.map(x=>x.visits))));
