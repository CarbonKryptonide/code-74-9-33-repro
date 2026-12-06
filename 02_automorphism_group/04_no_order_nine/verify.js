const fs=require('node:fs'), cp=require('node:child_process'), assert=require('node:assert/strict');
for(const name of ['cyclic-broader','elementary-broader']){
 const r=cp.spawnSync(process.execPath,[name+'.js'],{cwd:__dirname,encoding:'utf8'});
 assert.equal(r.status,0,r.stderr||r.error?.message);
 const lines=s=>s.trim().split(/\r?\n/).map(JSON.parse);
 const rows=lines(r.stdout);
 assert.equal(rows.length,name==='cyclic-broader'?8:14);
 assert(rows.every(q=>q.witnesses===0));
 assert.deepEqual(rows,lines(fs.readFileSync(__dirname+'/'+name+'.log','utf8')));
 console.log(name+': '+rows.length+' cases, zero witnesses');
}

