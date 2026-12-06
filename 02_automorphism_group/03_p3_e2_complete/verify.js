const assert=require("node:assert/strict");
const {spawnSync}=require("node:child_process");
function run(name){
 const r=spawnSync(process.execPath,[name+".js"],{cwd:__dirname,encoding:"utf8"});
 assert.equal(r.status,0,r.error?.message||r.stderr||name);
 const rows=r.stdout.split(/\r?\n/).filter(x=>x.startsWith("{\"")).map(x=>JSON.parse(x));
 for(const q of rows)assert.deepEqual(q.witnesses??q.witness,[],name);
 console.log(name+": "+rows.length+" checked rows, zero witnesses");
 return rows;
}
const sum=(a,k)=>a.reduce((s,r)=>s+r[k],0);
let r=run("cycles22-independent");
assert.deepEqual(r.map(q=>q.forms),[32,32,32]);assert.equal(sum(r,"systemsWithAllClasses"),82);assert.equal(sum(r,"visits"),745);
r=run("cycles22-dependent");assert.equal(r.length,1);assert.equal(r[0].forms,60);assert.equal(r[0].visits,60);
r=run("cycles23-rank4");assert.deepEqual(r.map(q=>q.nodes.visits),[0,1,0,44129,135101,1]);
r=run("cycles23-rank5");assert.equal(r.length,14);assert.equal(sum(r,"forms"),197);assert.equal(sum(r,"visits"),29);assert.equal(sum(r,"choices"),0);
r=run("cycles23-rank5-four-fives");assert.equal(r.length,1);assert.equal(r[0].envelopes,38);assert.equal(r[0].withFourBuckets,34);assert.equal(r[0].outerTests,3894164);assert.equal(r[0].compatiblePairs,30221);
console.log("PASS: all five exact checks completed.");

