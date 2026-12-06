'use strict';
const assert=require('node:assert/strict');
const par=n=>{let r=0;for(;n;n&=n-1)r^=1;return r;};
function profiles(k){
 const N=1<<k,out=[],signs=[1];
 function visit(){
  if(signs.length<N){for(const b of [-1,1]){signs.push(b);visit();signs.pop();}return;}
  const mult=Array.from({length:N},(_,v)=>(70+2*signs.slice(1).reduce((s,x,j)=>s+x*(1-2*par(v&(j+1))),0))/N);
  if(mult.every(x=>Number.isInteger(x)&&x>=0))out.push(mult);
 }
 visit();
 return out;
}
const p3=profiles(3), p4=profiles(4);
const shapes=arr=>arr.reduce((tab,n)=>{const key=n.slice().sort((a,b)=>a-b).join(',');tab[key]=(tab[key]||0)+1;return tab;},{});
assert.deepEqual(shapes(p3),{'7,9,9,9,9,9,9,9':8,'8,8,8,9,9,9,9,10':56});
for(const n of p3.filter(t=>t.includes(10)))assert.equal(n.reduce((x,v,i)=>v===8||v===10?x^i:x,0),0);
assert.equal(p4.length,448);
for(const n of p4)assert.equal(n.filter(x=>x===5).length,6);
assert.deepEqual(Object.keys(shapes(p4)),['4,4,4,4,4,4,4,4,4,4,5,5,5,5,5,5']);
console.log({rank5:shapes(p3),rank4:shapes(p4)});
