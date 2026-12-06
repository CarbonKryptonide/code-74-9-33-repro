function parity(value) {
  let result = 0;
  for (; value; value &= value - 1) result ^= 1;
  return result;
}
function shift(value) {
  return ((value << 1) & 63) ^ ((value & 32) ? 9 : 0);
}
function rotate(value) {
  return ((value << 1) & 7) | (value >> 2);
}
function weights(columns) {
  return Array.from({length:512}, (_, message) =>
    columns.reduce((total, column) => total + parity(message & column), 0));
}

const power = [];
for (let x = 1; !power.includes(x); x = shift(x)) power.push(x);
if (power.length !== 9 || power[8] === 1) throw Error("bad field multiplication");
const all = Array.from({length:63},(_,i)=>i+1);
const seen = new Set();
const lifts = [];
for (const start of all) {
  if (seen.has(start)) continue;
  const orbit = [];
  for (let x = start; !orbit.includes(x); x = shift(x)) { orbit.push(x); seen.add(x); }
  if (orbit.length !== 9) throw Error("orbit count");
  lifts.push(orbit);
}

const choices = Array.from({length:8}, (_,i)=>i);
const good = w => w>=34 && w<=70 && w%2===0;
function solve(rotating, rank, oddCount) {
  const fixedCols=rank===3?[1,2,4]:[1,2,3];
  const fixed=weights(fixedCols), g=rank===3?7:4;
  const R=x=>!rotating?x:rank===3?rotate(x):((x&4)|((((x&1)<<1)^((x&2)?3:0))));
  const stats={rank,oddCount,rotating, pureAndInvariant:0, nodes:0, witnesses:0};
  const options=lifts.map(orbit=>choices.map(label=>{
    let current=label;
    const columns=orbit.map(x=>{
      const result=(x<<3)|current;
      if(rotating) current=R(current);
      return result;
    });
    return {label,columns,w:weights(columns)};
  }));
  const selected=[];
  function visitSupports(index, odd, even) {
    if (odd+even>2*(7-index)) return;
    if (index<7) {
      for(let i=0; i<=Math.min(2,odd); i++) {
        for(let j=0; j<=Math.min(2-i,even); j++) {
          selected[index]=[i,j];
          visitSupports(index+1,odd-i,even-j);
        }
      }
      return;
    }
    if (odd||even) throw Error("Bad support count");
    for(let m=8; m<512; m+=8) {
      let w=0;
      let plus=fixed[g];
      for(let j=0; j<7; j++){
        const weight=options[j][0].w[m];
        const [a,b]=selected[j];
        w+=(a+b)*weight;
        plus+=a*(9-weight)+b*weight;
      }
      if (!good(w) || !good(plus)) return;
    }
    stats.pureAndInvariant++;
    const variants=[];
    for (let j=0; j<7; j++) {
      const [a,b]=selected[j];
      if(a+b===0) continue;
      const list=[];
      for(let x=0; x<8; x++) {
        const first=options[j][x];
        const odds=parity(x&g);
        if(a+b===1) {
          if(odds===a) list.push(first);
          continue;
        }
        for(let y=x+1;y<8;y++) {
          if(odds+parity(y&g)!==a) continue;
          const second=options[j][y];
          list.push({label:[x,y],columns:[...first.columns,...second.columns],w:first.w.map((v,i)=>v+second.w[i])});
        }
      }
      variants.push(list);
    }
    variants.sort((a,b)=>a.length-b.length);
    const orbitMessages=[];
    const used=new Set();
    for(let m=1;m<512;m++){
      if(used.has(m)) continue;
      if((m&7)!==0 && (m&7)!==g) orbitMessages.push(m);
      let current=m;
      do {
        used.add(current);
        let next=0;
        for(let i=0;i<9;i++){
          const v=i<3?(rotating?R(1<<i):1<<i):(shift(1<<(i-3))<<3);
          next|=parity(current&v)<<i;
        }
        current=next;
      } while(current!==m);
    }
    const menus=variants.map(list=>list.map(o=>({
      original:o,
      w:Uint8Array.from(orbitMessages,m=>o.w[m]),
    })));
    const n=orbitMessages.length;
    const lower=Array.from({length:menus.length+1},()=>new Uint8Array(n));
    const upper=Array.from({length:menus.length+1},()=>new Uint8Array(n));
    const freeParity=Array.from({length:menus.length+1},()=>new Uint8Array(n));
    for(let depth=menus.length-1; depth>=0; depth--){
      for(let row=0; row<n; row++){
        const ws=menus[depth].map(o=>o.w[row]);
        lower[depth][row]=lower[depth+1][row]+Math.min(...ws);
        upper[depth][row]=upper[depth+1][row]+Math.max(...ws);
        freeParity[depth][row]=freeParity[depth+1][row]||ws.some(v=>(v^ws[0])&1);
      }
    }
    const partial=Uint8Array.from(orbitMessages,m=>fixed[m]);
    const picked=[];
    function walk(depth) {
      stats.nodes++;
      const lo=lower[depth], hi=upper[depth], fp=freeParity[depth];
      for(let row=0; row<n; row++){
        const wt=partial[row];
        if(wt+hi[row]<34 || wt+lo[row]>70 || (!fp[row]&&((wt+lo[row])&1))) return;
      }
      if(depth===menus.length){
        const columns=[...fixedCols,...picked.flatMap(o=>o.original.columns)];
        if(new Set(columns).size!==75 || weights(columns).slice(1).some(w=>!good(w))) throw Error("Bad witness");
        stats.witnesses++;
        console.log({rotating,columns});
        return;
      }
      for(const o of menus[depth]){
        for(let i=0;i<n;i++)partial[i]+=o.w[i];
        picked[depth]=o;
        walk(depth+1);
        for(let i=0;i<n;i++)partial[i]-=o.w[i];
      }
    }
    walk(0);
  }
  visitSupports(0,oddCount,8-oddCount);
  return stats;
}

for(const rank of [2,3])for(const odds of rank===2?[4,6]:[5,7])for(const r of [false,true])console.log(JSON.stringify(solve(r,rank,odds)));

