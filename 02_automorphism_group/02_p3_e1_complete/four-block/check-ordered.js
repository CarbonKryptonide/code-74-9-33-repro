'use strict';
// An independent, ordered-bin audit. Farkas rows are checked on EACH orientation
// separately using the same pair variable, no orbit representative/canonicalization.
const assert=require('node:assert/strict'),fs=require('node:fs'),path=require('node:path');
const sig=k=>(k%2===0?1n:-1n), val=(w,s)=>(3*w+s)/2;
const legal=(w,s)=>w>=0&&w<=17&&s>=9&&s<=24&&w<=s&&(s+w)%2===0&&3*w+s>=34&&3*w+s<=70;
const legaltypes=new Set();for(let w=0;w<=17;w++)for(let s=0;s<=24;s++) if(legal(w,s))legaltypes.add(w+','+s);
const KK=[]; // coefficients by repeated polynomial multiplication
for(let n=0;n<=24;n++){KK[n]=[];for(let x=0;x<=n;x++){let k=[1n];for(let j=0;j<n;j++){const sg=j<x?-1n:1n;k.push(0n);for(let i=k.length-1;i>=1;i--)k[i]+=sg*k[i-1];}KK[n][x]=k;}}
function rCases(w,s,G,J){
 const ret=[];for(let r=0;r<3;r++){ // 0,P,ind
  if(r===0 && (sig(val(w,s))===-1n || ((w%2) && J!==0)))continue;
  if(r!==0 && G===-64 && sig(val(w,s))===1n)continue;
  if(r===1 && (w%2 || BigInt(J)!==sig(val(w,s))*BigInt(G)))continue;
  ret.push(['zero','p','ind'][r]);
 }return ret.sort()}
function chk(c,old){
 const [w,s,G,J,r]=c.args,n=[w,17-w,s,24-s],a=[w,0,s,0],z=[0,0,0,0];
 const ok=t=>{const [a,b,c,d]=t,W=a+b,S=c+d;
  return legal(W,S)&&!old.has(W+','+S)&&
     (r!=='zero'||(a+c)%2===0)&&(r!=='p'||(c+b)%2===0)&&
     !(G===-64&&sig(val(W,S))===1n&&(a+c)%2);};
 let rhs=0n,terms=[];
 for(const [name,raw] of Object.entries(c.multipliers)){
  assert(Number.isSafeInteger(raw));const m=BigInt(raw);
  if(name.startsWith('D')){
   const h=name.substring(1).split(',').map(Number);
   assert(h.length===4&&h.every((d,i)=>Number.isInteger(d)&&d>=0&&d<=n[i]));
   assert((h[0]+h[2])%2===0);
   const deg=h.reduce((a,b)=>a+b);
   const eq=deg===1||(deg===2&&(h[0]+h[1]===0||h[2]+h[3]===0))||String(h)===String([w,17-w,0,0])||String(h)===String([0,0,s,24-s]);
   assert(eq||m>=0n);
   const ev=t=>h.reduce((a,k,i)=>a*KK[n[i]][t[i]][k],1n);
   rhs+=m*ev(z);terms.push((u,t)=>-m*ev(u));continue;
  }
  const fun={
    count:[t=>1n,128],p:[t=>sig(t[0]+t[1]),0],r:[t=>sig(t[0]+t[2]),r==='zero'?128:0],
    pr:[t=>sig(t[1]+t[2]),r==='p'?128:0],G:[t=>sig(val(t[0]+t[1],t[2]+t[3])),G],
    J:[t=>sig(val(t[0]+t[1],t[2]+t[3])+t[0]+t[1]),J]
  }[name];assert(fun);const [f,U]=fun;rhs+=m*(BigInt(U)-f(a)-f(z));terms.push((u,t)=>m*(f(u)+f(t)));
 }
 assert(rhs<0n);
 for(let i=0;i<=n[0];i++)for(let j=0;j<=n[1];j++)for(let k=0;k<=n[2];k++)for(let l=0;l<=n[3];l++){
  const u=[i,j,k,l],t=[w-i,j,s-k,l];if(ok(t)&&ok(u))assert(terms.reduce((a,f)=>a+f(u,t),0n)>=0n);
 }
}
let count=0;for(const [G,J] of [[-64,0],[-32,-32],[-32,0]]){
 const layers=JSON.parse(fs.readFileSync(path.join(__dirname,'peel_'+G+'_'+J+'.json')));const old=new Set();
 for(const layer of layers){
  const fresh=new Set();for(const {pivot,certs} of layer){const [w,s]=pivot,pair=String(pivot);assert(legaltypes.has(pair)&&!old.has(pair)&&!fresh.has(pair));
   assert.deepEqual(certs.map(c=>c.args[4]).sort(),rCases(w,s,G,J));
   for(const c of certs){assert.deepEqual(c.args.slice(0,4),[w,s,G,J]);chk(c,old);count++;}
   fresh.add(pair);
  }for(const t of fresh)old.add(t);
 }assert.deepEqual(old,legaltypes);console.log('PASS ordered bins:',G,J,old.size,'types');
}console.log('PASS ordered-bin integer certificates:',count);assert.equal(count,310);
