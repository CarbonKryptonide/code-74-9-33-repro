const {pointAndLineData,outsideRepresentatives,binaryProfiles}=require('./geometry');
const g=pointAndLineData(), {reps}=outsideRepresentatives(g);
const p=binaryProfiles();
const assert=require('node:assert/strict');
assert.equal(p.length,12);
assert.deepEqual(reps.map(r=>r.size),[3360,10080,7560,10080,1008]);
console.log(g.lines.map(l=>l.join(' ')).join('\n'));
let out=[];
for(let i=0;i<reps.length;i++){
 const {outside}=reps[i],T=outside.flatMap((n,i)=>Array(n).fill(i));
 for(const {ns,tagsets} of p)for(const tags of tagsets){
  const at=outside.map((_,i)=>tags.filter((_,j)=>T[j]===i));
  if(at.some(l=>new Set(l).size!==l.length||l.length===2&&l.includes(0)))continue;
  const low=at.map(l=>l.reduce((s,v)=>s|(1<<v),0));
  if(process.argv.length>=3 && ns.join(',')!==process.argv[2])continue;
  out.push([i,...ns,...low].join(' '));
 }
}
console.log(out.length);
console.log(out.join('\n'));
