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

function outsideRepresentatives({pts,lines}) {
  const index=new Map(pts.map((p,i)=>[p.join(""),i]));
  const frob=[0,1,3,2];
  const actions=[
    ([a,b,c])=>[b,a,c], ([a,b,c])=>[a,c,b],
    ([a,b,c])=>[fieldProduct[2][a],b,c], ([a,b,c])=>[a^b,b,c],
    p=>p.map(x=>frob[x]),
  ].map(fn=>pts.map(p=>{
    const v=fn(p);
    return index.get(v.map(x=>fieldProduct[frob[v.find(Boolean)]][x]).join(""));
  }));
  const lineMasks=lines.map(l=>l.reduce((s,i)=>s|(1<<i),0));
  const pc=Uint8Array.from({length:1<<21},()=>0);
  for(let i=1;i<pc.length;i++)pc[i]=pc[i>>1]+(i&1);
  const candidates=new Set();
  for(let mask=0;mask<pc.length;mask++){
    if(pc[mask]===5&&lineMasks.every(l=>pc[l&mask]<=3))candidates.add(mask*22);
    if(pc[mask]===4&&lineMasks.every(l=>pc[l&mask]<=3)){
      for(let d=0;d<21;d++)if((mask>>d)&1){
        if(lineMasks.every(l=>pc[l&mask]+((l>>d)&1)<=3))candidates.add(mask*22+d+1);
      }
    }
  }
  const reps=[];
  let visited=0;
  for(const key of candidates){
    const pending=[key];
    candidates.delete(key);
    for(let i=0;i<pending.length;i++){
      const mask=Math.floor(pending[i]/22), double=pending[i]%22-1;
      const points=pts.flatMap((_,j)=>((mask>>j)&1)?[j]:[]);
      for(const a of actions){
        const next=points.reduce((s,j)=>s|(1<<a[j]),0)*22+(double<0?0:a[double]+1);
        if(candidates.delete(next))pending.push(next);
      }
    }
    const mask=Math.floor(key/22), double=key%22-1;
    const outside=pts.map((_,j)=>((mask>>j)&1)+Number(j===double));
    reps.push({size:pending.length, outside});
    visited+=pending.length;
  }
  return {reps,visited};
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
      for (let w = 12; w <= 20; w += 2) {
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



module.exports = {pointAndLineData,outsideRepresentatives,binaryProfiles};
