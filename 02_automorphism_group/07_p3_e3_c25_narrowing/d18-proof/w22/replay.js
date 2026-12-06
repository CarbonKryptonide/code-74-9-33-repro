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

function multiplicityMaps({ pts, outside, lines }) {
  const constraints = lines.map(line => ({
    points: line, lower: 3 + 2 * line.reduce((s, i) => s + outside[i], 0), upper: 7,
  }));
  constraints.push({ points: pts.map((_, i) => i), lower: 25, upper: 25 });
  const reps = [];
  function visit(lower, upper) {
    let changed;
    do {
      changed = false;
      for (const rule of constraints) {
        const lowerSum = rule.points.reduce((sum, i) => sum + lower[i], 0);
        const upperSum = rule.points.reduce((sum, i) => sum + upper[i], 0);
        if (lowerSum > rule.upper || upperSum < rule.lower) return;
        for (const i of rule.points) {
          const nextLower = Math.max(lower[i], rule.lower - upperSum + upper[i]);
          const nextUpper = Math.min(upper[i], rule.upper - lowerSum + lower[i]);
          if (nextLower > nextUpper) return;
          if (nextLower !== lower[i] || nextUpper !== upper[i]) changed = true;
          lower[i] = nextLower;
          upper[i] = nextUpper;
        }
      }
    } while (changed);
    const i = lower.findIndex((n, j) => n !== upper[j]);
    if (i === -1) {
      reps.push([lower.reduce((sum, n, j) => sum + n * 4 ** j, 0)]);
      return;
    }
    for (let n = lower[i]; n <= upper[i]; n++) {
      const nextLower = lower.slice();
      const nextUpper = upper.slice();
      nextLower[i] = n;
      nextUpper[i] = n;
      visit(nextLower, nextUpper);
    }
  }
  visit(outside.slice(), pts.map(() => 2));
  return reps;
}

function binaryProfiles() {
  const profiles = [];
  const weights = Array(8).fill(0);
  const actions = [];
  for (const a of [1, 2, 3]) {
    for (const b of [1, 2, 3]) {
      if (a === b) continue;
      for (let h = 0; h < 4; h++) {
        const lower = [0, a, b, a ^ b];
        actions.push(lower.concat(lower.map(x => 4 | (x ^ h))));
      }
    }
  }
  const key = values => values.map(x => String(x).padStart(2, "0")).join("");
  function visit(message) {
    if (message < 8) {
      for (let w = 12; w <= 22; w += 2) {
        if (message === 4 && w !== 22) continue;
        weights[message] = w;
        visit(message + 1);
      }
      return;
    }
    const ns = [0];
    for (let v = 1; v < 8; v++) {
      const sum = weights.reduce((total, w, b) => total + (2 * parity(b & v) - 1) * w, 0);
      if (sum < 0 || sum % 4) return;
      ns.push(sum / 4);
    }
    ns[0] = 25 - ns.reduce((sum, n) => sum + n, 0);
    if (ns[0] < 0) return;
    const ownKey = key(ns);
    const imageKeys = actions.map(action => key(action.map(i => ns[i])));
    if (imageKeys.some(imageKey => imageKey < ownKey)) return;
    const stabilizer = actions.filter((_, i) => imageKeys[i] === ownKey);
    const tagsets = [];
    function assign(tags, remaining) {
      if (tags.length === 3) {
        if (stabilizer.every(action => key(tags.map(i => action[i])) >= key(tags))) {
          tagsets.push(tags);
        }
        return;
      }
      for (let i = 0; i < remaining.length; i++) {
        if (remaining[i] === 0) continue;
        const next = remaining.slice();
        next[i]--;
        assign(tags.concat(i), next);
      }
    }
    assign([], ns.slice(0, 4));
    profiles.push({ ns, tagsets });
  }
  visit(1);
  return profiles;
}



function screen(g,profiles){
  const {pts,lines,reps}=g;
  const result=[];
  for(const branch of reps){
    const T=branch.outside.flatMap((n,i)=>n?[i]:[]);
    if(!branch.maps.length){result.push({local:0,pencils:0,survivors:[]});continue;}
    if(T.length!==3)throw Error("Repeated outside point survived");
    const masks=lines.map(l=>T.reduce((mask,i,j)=>mask+(l.includes(i)?1<<j:0),0));
    const arcCounts=lines.map(l=>l.filter(i=>branch.outside[i]).length);
    const pencils=pts.map((_,i)=>lines.flatMap((l,j)=>l.includes(i)?[j]:[]));
    const data=branch.maps.map(([q])=>{
      const n=pts.map((_,i)=>Math.floor(q/4**i)%4);
      const z=lines.map(l=>l.reduce((s,i)=>s+n[i],0));
      const capacity=lines.map(l=>l.filter(i=>n[i]>branch.outside[i]).length);
      const order=z.map((_,j)=>j).sort((a,b)=>(7*arcCounts[b]+z[b])-(7*arcCounts[a]+z[a]));
      return {q,n,z,capacity,order};
    });
    let local=0,pencilsGood=0;
    const survivors=[];
    for(const {ns,tagsets} of profiles){
      const w=Array.from({length:8},(_,b)=>ns.reduce((s,n,i)=>s+parity(b&i)*n,0));
      const localCache=new Map();
      function bounds(z, t, sites, o1,o2,o3){
        const key=((((((z*4+t)*6+sites)*4+o1)*4+o2)*4)+o3);
        if(localCache.has(key))return localCache.get(key);
        const caps=[o1,o2,o3],A=z-t;
        const min=caps.map((o,i)=>Math.max(0,Math.ceil((2*z+w[i+1]-16)/4)-o));
        const max=caps.map((o,i)=>A-Math.max(0,Math.ceil((2*z+w[i+5]-16)/4)-o));
        const low=Array(7).fill(100),high=Array(7).fill(-1);
        for(let a=min[0];a<=max[0];a++)for(let b=min[1];b<=max[1];b++)for(let c=min[2];c<=max[2];c++){
          const d=(a+b-c)/2;
          if(!Number.isInteger(d))continue;
          const inside=[A-a-b+d,a-d,b-d,d];
          if(inside.some((v,i)=>v<0||v>Math.min(sites,ns[4+i])))continue;
          const features=[a,b,c,...inside];
          features.forEach((v,k)=>{low[k]=Math.min(low[k],v);high[k]=Math.max(high[k],v);});
        }
        const value=high[0]<0?null:[low,high];
        localCache.set(key,value);
        return value;
      }
      const totals=[1,2,3].map(b=>ns.slice(4).reduce((s,n,i)=>s+parity(i&b)*n,0)).concat(ns.slice(4));
      const domains=Array.from({length:3},()=>[]);
      for(let mask=0;mask<16;mask++){
        const bits=[0,1,2,3].map(i=>(mask>>i)&1),k=bits.reduce((s,v)=>s+v,0);
        if(k<=2)domains[k].push([1,2,3].map(b=>bits.reduce((s,v,i)=>s+v*parity(i&b),0)).concat(bits));
      }
      for(const tags of tagsets){
        const choices=lines.map((l,j)=>{
          const o=[1,2,3].map(b=>tags.reduce((sum,tag,i)=>sum+((masks[j]>>i)&1)*parity(tag&b),0));
          return Array.from({length:8},(_,z)=>Array.from({length:6},(_,sites)=>bounds(z,arcCounts[j],sites,...o)));
        });
        for(const {q,n,z,capacity,order} of data){
          const ok=order.every(j=>choices[j][z[j]][capacity[j]]!==null);
          if(!ok)continue;
          local++;
          const features=z.map((v,j)=>choices[j][v][capacity[j]]);
          if(!pencils.every((lineIds,i)=>domains[n[i]-branch.outside[i]].some(x=>
            x.every((v,k)=>{const vNeed=totals[k]+4*v;let lo=0,hi=0;
              for(const j of lineIds){lo+=features[j][0][k];hi+=features[j][1][k];}
              return lo<=vNeed&&vNeed<=hi;
            }))))continue;
          pencilsGood++;
          survivors.push({q,ns,tags,T});
        }
      }
    }
    result.push({local,pencils:pencilsGood,survivors});
  }
  return result;
}


const geometry=pointAndLineData();
const outside=geometry.pts.map(p=>Number(p.filter(Boolean).length===1));
const reps=[{outside,maps:multiplicityMaps({...geometry,outside})}];
const profiles=binaryProfiles();
const [outcome]=screen({...geometry,reps},profiles);
const {solveLabels}=require("./labels.js");
const cases=new Map();
for(const {q,ns,tags} of outcome.survivors){
 const k=ns.join(",");if(!cases.has(k))cases.set(k,[]);cases.get(k).push({q,t:tags});
}
const T=outside.flatMap((n,i)=>n?[i]:[]);
const results=solveLabels({...geometry,T,cases,profiles:[...cases.keys()].map(k=>({ns:k.split(",").map(Number)})),limit:35000});
assert.equal(reps[0].maps.length,3591);
assert.equal(outcome.local,7182);
assert.equal(outcome.pencils,3636);
assert.equal(results.length,2);
assert(results.every(r => r.numSystems === 1818 && r.searched === 0));
assert(results.every(r=>!r.timeouts.length&&!r.solutions.length));
console.log({maps:reps[0].maps.length,local:outcome.local,pencils:outcome.pencils,results});
