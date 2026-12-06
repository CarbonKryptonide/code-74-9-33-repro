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
  const T = pts.flatMap((p, i) =>
    p.filter(Boolean).length === 1 || ["111", "123"].includes(p.join("")) ? [i] : []);
  const lines = pts.map(u => pts.flatMap((p, i) => {
    const product = u.reduce((total, value, j) => total ^ fieldProduct[value][p[j]], 0);
    return product === 0 ? [i] : [];
  }));
  assert.equal(pts.length, 21);
  assert(lines.every(line => line.length === 5));
  assert.equal(T.length, 5);
  assert(lines.every(line => line.filter(i => T.includes(i)).length <= 2));
  return { pts, T, lines };
}

function multiplicityMaps({ pts, T, lines }) {
  const constraints = lines.map(line => ({
    points: line, lower: 2 + 2 * line.filter(i => T.includes(i)).length, upper: 7,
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
  visit(pts.map((_, i) => Number(T.includes(i))), pts.map(() => 2));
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
        if (message === 4 && w !== 20) continue;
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
      if (tags.length === 5) {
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

function verify(maps, profiles) {
 const {pts,T,lines}=maps;
 const parity=x=>(x^(x>>1)^(x>>2))&1;
 const counts={systems:0,local:0,pencils:0};
 const powers=pts.map((_,i)=>4**i);
 const contains=lines.map(l=>pts.map((_,i)=>l.includes(i)));
 for(const [q] of maps.reps){
   const m=powers.map(p=>Math.floor(q/p)%4);
   const z=lines.map(l=>l.reduce((sum,i)=>sum+m[i],0));
   const t=lines.map(l=>T.flatMap((i,j)=>l.includes(i)?[j]:[]));
   const capacity=z.map((n,j)=>n-t[j].length);
   const locations=lines.map((l,j)=>l.filter(i=>m[i]>Number(T.includes(i))));
   for(const {ns,tagsets} of profiles){
     const w=Array.from({length:8},(_,b)=>ns.reduce((sum,n,v)=>sum+parity(v&b)*n,0));
     for(const tags of tagsets){
       counts.systems++;
       const features=[];
       for(let j=0;j<21;j++){
         const range=[];
         for(let b=1;b<=3;b++){
           const outside=t[j].reduce((sum,i)=>sum+parity(b&tags[i]),0);
           const lower=Math.max(0,Math.ceil((2*z[j]+w[b]-16)/4)-outside);
           const upper=capacity[j]-Math.max(0,Math.ceil((2*z[j]+w[b+4]-16)/4)-outside);
           range.push([lower,upper]);
         }
         const possible=[];
         for(let a=range[0][0];a<=range[0][1];a++)
         for(let b=range[1][0];b<=range[1][1];b++)
         for(let c=range[2][0];c<=range[2][1];c++){
           const ab=(a+b-c)/2;
           if(!Number.isInteger(ab))continue;
           const n=[capacity[j]-a-b+ab,a-ab,b-ab,ab];
           if(n.some((v,i)=>v<0||v>Math.min(ns[i+4],locations[j].length)))continue;
           possible.push([a,b,c,...n]);
         }
         if(!possible.length)break;
         features.push(Array.from({length:7},(_,k)=>[Math.min(...possible.map(p=>p[k])),Math.max(...possible.map(p=>p[k]))]));
       }
       if(features.length!==21)continue;
       counts.local++;
       const totals=Array.from({length:7},(_,k)=>k<3?ns.slice(4).reduce((s,n,i)=>s+parity((k+1)&i)*n,0):ns[1+k]);
       let ok=true;
       for(let i=0;i<21 && ok;i++){
         const inside=m[i]-Number(T.includes(i));
         let subsetOK=false;
         for(let sub=0;sub<16;sub++){
           const bits=[0,1,2,3].map(j=>(sub>>j)&1);
           if(bits.reduce((s,b)=>s+b,0)!==inside)continue;
           const local=[1,2,3].map(b=>bits.reduce((sum,bit,j)=>sum+bit*parity(b&j),0)).concat(bits);
           if(local.every((x,k)=>{
             let low=0,high=0;
             for(let j=0;j<21;j++)if(contains[j][i]){low+=features[j][k][0];high+=features[j][k][1];}
             return low<=totals[k]+4*x&&totals[k]+4*x<=high;
           })){subsetOK=true;break;}
         }
         if(!subsetOK)ok=false;
       }
       if(ok)counts.pencils++;
     }
   }
 }
 return counts;
}

const maps = pointAndLineData();
maps.reps = multiplicityMaps(maps);
const profiles = binaryProfiles();
assert.equal(maps.reps.length, 2931);
assert.equal(profiles.length, 12);
assert.equal(profiles.reduce((sum, p) => sum + p.tagsets.length, 0), 175);
const result = verify(maps, profiles);
assert.equal(result.systems, 512925);
assert.equal(result.local, 1845);
assert.equal(result.pencils, 0);
console.log(result);
