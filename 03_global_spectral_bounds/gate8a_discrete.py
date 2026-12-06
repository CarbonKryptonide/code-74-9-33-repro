"""A distinguished hull mark for h=1. Exact rows and a replayable spectrum sweep."""
from collections import Counter
from fractions import Fraction
from functools import cache
from itertools import product
from json import dumps, loads
from math import comb
from pathlib import Path
import argparse
import gate8a_planes as p
import gate8a_lp as lp

@cache
def cells(t):
    s=75-t
    return [(a,b,f'T{a}_{b}') for a in range(0,s//2+1,2) for b in range(0,t+1,2)
            if a+b in p.WEIGHTS and s-a+b in p.WEIGHTS]

@cache
def hullrows(t):
    """Counts one plane {u,x,u+x} per nonzero coset of the unique hull line.
    Each term is the value for one of the two companions; inside sizes a,s-a
    give identical Krawtchouks in even degree. The distinguished word u and
    the zero word supply the constant endpoint pair.
    """
    s=75-t
    ent=cells(t)
    out=[('Tmass',{v:1 for a,b,v in ent},'eq',255)]
    for w in p.WEIGHTS:
        coeff={p.A(w):-1}
        coeff.update({v:int(a+b==w)+int(s-a+b==w) for a,b,v in ent})
        out.append((f'Tspec{w}',coeff,'eq',-int(w==s)))
    for a,b,v in ent:
        tr=tuple(sorted((s,a+b,s-a+b)))
        out.append(('Tplane'+v,{p.P(tr):1,v:-1},'ge',0))
    for i in range(0,s//2+1,2):
        for j in range(t//2+1):
            # a and b even imply independent symmetry in both blocks.
            ra,rb=p.kt(s)[i],p.kt(t)[j]
            q=ra[0]*rb[0]
            dat={v:ra[a]*rb[b] for a,b,v in ent}
            if i+j not in (1,2) and min(dat.values())*255>=-q:
                continue
            out.append((f'Tsplit{i}.{j}',dat,'eq' if i+j in (1,2) else 'ge',-q))
    # The aggregate at s contains this one marked word. Remove its transform
    # and require positivity for every remaining mark. The remaining aggregate
    # need only obey simultaneous block-complement symmetry.
    for i,j in p.split_indices(s):
        ra,rb=p.kt(s)[i],p.kt(t)[j]
        if all(ra[0]*rb[0]+255*ra[a]*rb[b]>=0 for _,_,a,b in p.terms()[s]):
            continue
        coeff=p.raw_split(s,i,j)
        for a,b,v in ent:
            coeff[v]=-2*ra[a]*rb[b]
        out.append((f'Tothers{i}.{j}',coeff,'ge',2*ra[0]*rb[0]))
    return list(map(lp.standard,out))


def check_mark(vals,t,*,integral=False):
    """Direct reconstruction of both primal histograms and every dual coefficient."""
    s=75-t
    from math import lcm
    den=lcm(*(v.denominator for v in vals.values()))
    vals={k:int(v*den) for k,v in vals.items() if v}
    T=Counter({(0,0):den,(s,0):den})
    agg=Counter({(0,0):vals.get(p.A(s),0),(s,0):vals.get(p.A(s),0)})
    for a,b,v in cells(t):
        if v not in vals: continue
        for inside in (a,s-a):
            T[inside,b]+=vals.get(v,0)
    for v,m,a,b in p.terms()[s]:
        if v not in vals: continue
        for inside in (a,s-a):
            agg[inside,b]+=m*vals.get(v,0)
    assert sum(T.values())==512*den
    for w in (0,*p.WEIGHTS):
        assert sum(v for (i,j),v in T.items() if i+j==w)==(den if not w else vals.get(p.A(w),0))
    for i,j in product(range(s+1),range(t+1)):
        ra,rb=p.kt(s)[i],p.kt(t)[j]
        total=sum(v*ra[a]*rb[b] for (a,b),v in agg.items())
        single=sum(v*ra[a]*rb[b] for (a,b),v in T.items())
        if integral:assert total%512==0 and single%512==0
        assert total>=single>=0 and (i+j not in (1,2) or total==single==0)
    return (s+1)*(t+1)


def sweep_one(g,case):
    import gate8a_global_joint as gj
    _,g0,t=g
    rows=gj.loadrows(g,case)+hullrows(t)
    obj=gj.extrema_obj(case)
    if case=='b3min':
        archive=Path(__file__).with_name('gate8a_discrete.json')
        prev=next((r for r in loads(archive.read_text()) if tuple(r['genus'])==g
                   and r['case']=='b3zero' and 'primal' in r),None) if archive.exists() else None
        if prev:
            name,co,_,_=next(r for r in rows if r[0]=='global.3')
            v=next(iter(co))
            factor=Fraction(obj[v],co[v])
            assert factor>0
            rec={**prev,'case':case,'dual':lp.encode({name:factor})}
            lp.validate(rows,rec,obj)
            return rec
    split=gj.splits()
    active=set()
    def metric(nums,den):
        b3=p.kt(75)[3][0]*den+sum(p.kt(75)[3][w]*nums.get(p.A(w),0) for w in p.WEIGHTS)
        return {'B3':str(Fraction(b3,512*den)),'A34':str(Fraction(nums['A34'],den)),
                'w_max':max(w for w in p.WEIGHTS if nums.get(p.A(w),0))}
    while True:
        rec=lp.solve(rows,obj)
        if 'primal' not in rec:
            break
        nums={k:int(v) for k,v in rec['primal']['num'].items()}
        violated=[]
        for l,(_,r,_,_) in enumerate(split):
            if l not in active:
                diff=sum(c*nums.get(k,0) for k,c in r.items())
                if diff<0:
                    violated.append((diff/max(map(abs,r.values())),l))
        if not violated:
            rec['metrics']=metric(nums,int(rec['primal']['den']))
            break
        for _,l in sorted(violated)[:100]:
            rows.append(split[l])
            active.add(l)
    return {'genus':g,'case':case,**rec}


def verify(rec):
    import gate8a_global_joint as gj
    g=tuple(rec['genus'])
    name=rec['case']
    rows=gj.loadrows(g,name)+hullrows(g[2])+gj.splits()
    lp.validate(rows,rec,gj.extrema_obj(name))
    if rec['status']=='LP_FEASIBLE':
        return check_mark(lp.decode(rec['primal']),g[2])
    assert rec['status']=='LP_INFEASIBLE' and 'dual' in rec


def task(arg):
    return sweep_one(*arg)

if __name__=='__main__':
    from concurrent.futures import ProcessPoolExecutor, as_completed
    ap=argparse.ArgumentParser()
    ap.add_argument('--verify',action='store_true')
    ap.add_argument('--workers',type=int,default=3)
    ap.add_argument('--cases',default='free,b3zero')
    args=ap.parse_args()
    dest=Path(__file__).with_name('gate8a_discrete.json')
    if args.verify:
        rr=loads(dest.read_text())
        for r in rr:
            verify(r)
        print('Verified',len(rr),'exact single-hull refinements.')
    else:
        cases=args.cases.split(',')
        rr=loads(dest.read_text()) if dest.exists() else []
        done={(tuple(r['genus']),r['case']) for r in rr}
        todo=[((1,g0,t),k) for g0 in (-32,0,32) for t in range(11 if g0 else 9,40,4)
              for k in cases if ((1,g0,t),k) not in done]
        with ProcessPoolExecutor(max_workers=args.workers) as ex:
            futures={ex.submit(task,arg):arg for arg in todo}
            for future in as_completed(futures):
                try:
                    r=future.result()
                except (ArithmeticError, RuntimeError, AssertionError) as err:
                    print(futures[future],type(err).__name__,str(err),flush=True)
                    continue
                rr.append(r)
                dest.write_text(dumps(rr,separators=(',',':'))+'\n')
                print(r['genus'],r['case'],r['status'],flush=True)



