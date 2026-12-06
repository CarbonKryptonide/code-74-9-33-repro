const forms = [[1,0],[0,1],[1,1],[1,2]];
const group = Array.from({length:9},(_,i)=>forms.map(([a,b])=>(a*(i%3)+b*Math.floor(i/3))%3));
const pop = x => x === 0 ? 0 : 1+pop(x&(x-1));
function action(vector, phase){
  let v=vector&1;
  for(let i=0;i<4;i++){
    const value=(vector>>(1+2*i))&3;
    if(value) v|=(1+(value-1+phase[i])%3)<<(1+2*i);
  }
  return v;
}
function evaluate(m,x) {
  let bit=(m&x)&1;
  for(let i=0;i<4;i++){
    const a=(m>>(1+2*i))&3, b=(x>>(1+2*i))&3;
    if(a&&b&&(a+b-2)%3!==0) bit^=1;
  }
  return bit;
}
function orbit(v){return [...new Set(group.map(p=>action(v,p)))].sort((a,b)=>a-b);}
const canonSeen = new Set();
const messages=[], orbits=[];
for(let x=1;x<512;x++){
  if(canonSeen.has(x))continue;
  const columns=orbit(x);
  for(const c of columns)canonSeen.add(c);
  messages.push(x);
  orbits.push({x,columns});
}
const wt=(columns,m)=>columns.reduce((w,x)=>w+evaluate(m,x),0);
const supports = orbits.map(o=>{
  let mask=0;
  for(let i=0;i<4;i++) if((o.x>>(1+2*i))&3) mask|=1<<i;
  return mask;
});
const large = new Map();
const small = [];
for(let j=0;j<orbits.length;j++){
  const k=orbits[j];
  const weights=Uint8Array.from(messages,m=>wt(k.columns,m));
  if(k.columns.length===3){
    small.push({index:Math.log2(supports[j]),bit:k.x&1,weights,columns:k.columns});
  } else if(k.columns.length===9) {
    const key=2*supports[j]+(k.x&1);
    if(!large.has(key))large.set(key,[]);
    large.get(key).push({weights,columns:k.columns});
  }
}
if(messages.length!==63||small.length!==8)throw Error("orbits");
const denom=81;
function average(arity,length,bit){
  const sign=(bit?-1:1)*(-1)**arity;
  return (length*(81-sign*3**(4-arity)))/2;
}
for(const n of [1,4]) for(let s=0;s<=n;s++) for(let o=0;o<=8;o++){
  if(3*s+9*o<34||3*s+9*o>70||(s+o)%2)continue;
  const regular=8-(n===4?1:0);
  const bitZero = regular-o;
  if(bitZero<0)continue;
  const head=small.filter(o=>(n===4||o.index===0)&&o.bit===Number(o.index<s));
  const fixed=new Uint8Array(messages.length);
  for(const orbit of head) for(let j=0;j<fixed.length;j++)fixed[j]+=orbit.weights[j];
  const missing = [];
  for(let i=0;i<(1<<regular);i++)if(pop(i)<=regular-6)missing.push(i);
  const picks=[];
  let raw=0, averagePass=0;
  const shapes=new Map();
  function shape(depth){
    if(depth<4){
      for(const m of missing){
        let bad=false;
        for(let i=0;i<depth;i++){
          const x=picks[i];
          const w=4*regular+2*(pop(x)+pop(m))-8*pop(x&m)+2*(n===4?2:Number(i===0));
          if(w<34){bad=true;break;}
        }
        if(!bad){picks[depth]=m;shape(depth+1);}
      }
      return;
    }
    raw++;
    const keys=[];
    for(let j=0;j<regular;j++){
      let s=0;
      for(let i=0;i<4;i++)if(!(picks[i]&(1<<j)))s|=1<<i;
      if(pop(s)<2)return;
      keys.push(2*s+Number(j>=bitZero));
    }
    for(let k=1;k<16;k++)for(const add of [0,1]){
      let sum=0;
      for(const o of head)sum+=average(Number(Boolean(k&(1<<o.index))),3,add&&o.bit);
      for(const key of keys)sum+=average(pop(k&(key>>1)),9,add&&(key&1));
      if(sum<34*denom||sum>70*denom)return;
    }
    averagePass++;
    keys.sort((a,b)=>a-b);
    const domainKey=keys.join(",");
    shapes.set(domainKey,keys);
  }
  shape(0);
  const counts = { n, s, o, raw, averagePass, shapes: shapes.size };
  for(const [label, ks] of shapes) {
    if(ks.some(k=>!large.has(k)))throw Error(label);
  }
  let nodes=0;
  let witnesses=0;
  for(const shape of shapes.values()){
    // Independent scalar changes of basis put one regular orbit in this subspace
    // into its canonical representative. The group action sends distinct remaining
    // coordinate phases to candidate orbits in the same support class.
    const anchor=shape.reduce((a,b)=>pop(a>>1)>=pop(b>>1)?a:b);
    const keys=shape.slice();
    keys.splice(keys.indexOf(anchor),1);
    keys.sort((a,b)=>large.get(a).length-large.get(b).length||a-b);
    const L=messages.length;
    const menus=[[large.get(anchor)[0]],...keys.map(key=>large.get(key))];
    const lower=Array.from({length:menus.length+1},()=>new Uint8Array(L));
    const upper=Array.from({length:menus.length+1},()=>new Uint8Array(L));
    for(let d=menus.length-1;d>=0;d--){
      for(let i=0;i<L;i++){
        const values=menus[d].map(item=>item.weights[i]);
        lower[d][i]=lower[d+1][i]+Math.min(...values);
        upper[d][i]=upper[d+1][i]+Math.max(...values);
      }
    }
    const partial=Uint8Array.from(fixed);
    const chosen=[];
    function walk(depth){
      nodes++;
      const lo=lower[depth],hi=upper[depth];
      for(let i=0;i<L;i++)if(partial[i]+hi[i]<34||partial[i]+lo[i]>70)return;
      if(depth===menus.length){
        const cols=[...head.flatMap(o=>o.columns),...chosen.flatMap(o=>o.columns)];
        const weights=Array.from({length:511},(_,i)=>wt(cols,i+1));
        if(cols.length!==75 || new Set(cols).size!==75 || weights.some(w=>w<34||w>70||w%2)) throw Error("bad witness");
        witnesses++;
        console.log({n,cols});
        return;
      }
      const previous = depth>=2 && keys[depth-1]===keys[depth-2] ? chosen[depth-1].columns[0] : -1;
      for(const o of menus[depth]){
        if(o.columns[0]<=previous || chosen.slice(0,depth).includes(o))continue;
        for(let i=0;i<L;i++)partial[i]+=o.weights[i];
        chosen[depth]=o;
        walk(depth+1);
        for(let i=0;i<L;i++)partial[i]-=o.weights[i];
      }
    }
    walk(0);
  }
  const expected = n === 1 ? [308700, 47580, 174, 133790] : [1680, 1680, 47, 17689];
  if (witnesses !== 0)
    throw Error(JSON.stringify({ ...counts, nodes, witnesses }));
  console.log(JSON.stringify({ ...counts, nodes, witnesses }));
}

