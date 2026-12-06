"""B3-conditioned and maximum-weight sweeps in the joint continuous model."""
from gate8a_global_joint import *
from math import floor,ceil

@cache
def allowed(ht,cap):
    ws=set(range(34,cap+1,2))
    if ht[0]==1:ws.add(75-ht[2])
    keys={plane.P(tr) for tr in __import__('itertools').combinations_with_replacement(sorted(ws),3) if plane.triple_ok(75,tr)}
    return ws,keys

def small(ht,name,cap):
    ws,ps=allowed(ht,cap)
    def keep(k):
        if k.startswith('P'):return k in ps
        if k.startswith(('X','Y','A')):return int(k.lstrip('XYAHSMN')) in ws
        return True
    base=loadrows(ht,name)
    # Exact sign dominance on the restricted support gives a compact full LP.
    r=[]
    for n,d,s,b in base:
        rd={k:v for k,v in d.items() if keep(k)}
        if rd or b>0 or (b and s=='eq'):r.append((n,rd,s,b))
    capped=tuple(sorted(ws))
    for w,ts in plane.terms(75,capped).items():
        for i,j in plane.split_indices(w):
            ki,kj=plane.kt(w)[i],plane.kt(75-w)[j]
            if any(ki[0]*kj[0]+255*ki[a]*kj[b]<0 for _,_,a,b in ts):
                r.append(lp.standard((f'split.{w}.{i}.{j}',plane.raw_split(w,i,j,75,capped),'ge',0)))
    try:
        x=lp.basis_solve(r,options={'time_limit':2.0,'simplex_iteration_limit':5000})
    except (ArithmeticError,RuntimeError,ZeroDivisionError,AssertionError):
        return
    if x['status']=='LP_FEASIBLE':
        lp.validate(base+splits(),x)
        return x

def recpath(ht,case):
    return PART/('gate8a_'+'_'.join(map(str,ht))+'_'+case+'.json')

def cond(arg):
    ht,b=arg
    name='exactb'+str(b)
    f=recpath(ht,name)
    if f.exists():return
    ti=time.monotonic()
    x=small(ht,name,50)
    if not x:
        return task((ht,name))
    vals=lp.decode(x['primal'])
    x.update(genus=ht,case=name,seconds=round(time.monotonic()-ti,3),
             metrics={'A34':str(vals['A34']),'B3':str(b),'w_max':max(w for w in W if vals.get(plane.A(w),0))})
    f.write_text(json.dumps(x,separators=(',',':')),encoding='utf8')
    return ht,name,x['status'],x['seconds']

def wrange(ht):
    def run(n):
        task((ht,n))
        x=json.loads(recpath(ht,n).read_text())
        if x['status']=='UNRESOLVED':raise ValueError(x['detail'])
        return x['status']=='LP_FEASIBLE'
    lo,hi=-1,len(W)-1
    while hi-lo>1:
        k=(lo+hi)//2
        if run('maxwt'+str(W[k])):hi=k
        else:lo=k
    # The minimum attained spectrum from a cap LP has some positive coefficient
    # at that weight. Require >=1 at the high endpoint for integer relevance.
    largest=next(w for w in reversed(W) if run('haswt'+str(w)))
    print(ht,W[hi],largest,flush=True)

def main():
    a=argparse.ArgumentParser()
    a.add_argument('--workers',type=int,default=6)
    a.add_argument('--wmax',action='store_true')
    o=a.parse_args()
    gs=[tuple(x['genus']) for x in records() if x['case']=='b3max' and x['status']=='LP_FEASIBLE']
    args=[]
    for ht in gs:
        high=json.loads(recpath(ht,'b3max').read_text())
        p=recpath(ht,'b3min')
        low=Q(json.loads(p.read_text()).get('metrics',{}).get('B3',0)) if p.exists() else 0
        args.extend((ht,b) for b in range(ceil(low),floor(Q(high['metrics']['B3']))+1))
    # Uniform progress across genera independently of lexicographic order.
    args.sort(key=lambda r:(r[1],-r[0][0],r[0]))
    with ProcessPoolExecutor(max_workers=o.workers) as ex:
        fs=[ex.submit(wrange,ht) for ht in gs] if o.wmax else [ex.submit(cond,p) for p in args]
        for f in as_completed(fs):
            try:
                v=f.result()
                if v: print(v,flush=True)
            except Exception as e:print(repr(e),flush=True)

if __name__=='__main__':main()

