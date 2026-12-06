"""Joint continuous plane/Gram model. Run --solve or --verify in the workspace.
Solver dependencies (only for discovery) are highspy, numpy and python-flint.
"""
import argparse,json,sys,time
from collections import Counter
from concurrent.futures import ProcessPoolExecutor,as_completed
from fractions import Fraction as Q
from functools import cache
from math import lcm
from pathlib import Path
import gate8a_lp as lp
import gate8a_planes as plane
import gate8a_cosets as coset

ROOT=Path(__file__).resolve().parent
FILE=ROOT/'gate8a_global_joint.json'
PART=ROOT/'gate8a_results'
W=plane.WEIGHTS

@cache
def base():
    return list(map(lp.standard,plane.base_rows()))

@cache
def splits():
    return list(map(lp.standard,plane.split_rows()))

def extrema_obj(name):
    if name=='a34min': return {'A34':1}
    if name=='a34max': return {'A34':-1}
    if name in ('b3min','b3max'):
        sign=1 if name=='b3min' else -1
        return {plane.A(w):sign*plane.kt(75)[3][w] for w in W}
    return {}

def extra(name):
    if name=='b3zero':
        return [lp.standard(('fixB3',{plane.A(w):plane.kt(75)[3][w] for w in W},'eq',-plane.kt(75)[3][0]))]
    if name.startswith('exactb'):
        b=int(name[6:])
        out=[lp.standard(('fixB3',{plane.A(w):plane.kt(75)[3][w] for w in W},'eq',512*b-plane.kt(75)[3][0]))]
        for w in W:
            d=Counter(plane.raw_split(w,0,3))
            d.update(plane.raw_split(w,2,1))
            d[plane.A(w)]-=512*b
            out.append(lp.standard((f'markB3.{w}',d,'eq',0)))
        return out
    if name.startswith('maxwt'):
        k=int(name[5:])
        return [('maxwt',{plane.A(w):1 for w in W if w>k},'eq',0)]
    if name.startswith('haswt'):
        k=int(name[5:])
        return [('haswt',{plane.A(k):1},'ge',1),('maxwt',{plane.A(w):1 for w in W if w>k},'eq',0)]
    return []

def loadrows(ht,case):
    cs=list(map(lp.standard,coset.rows(*ht)))
    if case.startswith('h1'):
        from gate8a_discrete import hullrows
        assert ht[0]==1
        return base()+cs+extra(case[2:])+hullrows(ht[2])
    return base()+cs+extra(case)

def evaluate(ht,case):
    rows=loadrows(ht,case)
    obj=extrema_obj(case)
    # A contradiction in this projection is also one in the full joint system.
    proj=[r for r in rows if not any(k[0]=='P' for k in r[1])]
    found=lp.solve(proj)
    if found['status']=='LP_INFEASIBLE':
        return found
    # Use exact separation. Only the final feasible point or a verified
    # infeasible subsystem is accepted; every necessary row participates.
    pool=splits()
    active=set()
    for iteration in range(80):
        found=lp.solve(rows,obj)
        if found['status']=='LP_INFEASIBLE':
            return found
        nums={k:int(v) for k,v in found['primal']['num'].items()}
        bad=[]
        for idx,(_,d,_,_) in enumerate(pool):
            if idx in active:continue
            diff=sum(nums[k]*v for k,v in d.items() if k in nums)
            if diff<0:
                bad.append((diff/max(abs(v) for v in d.values()),idx))
        if not bad:
            vals=lp.decode(found['primal'])
            found['metrics']={'A34':str(vals.get('A34',0)),'B3':str((plane.kt(75)[3][0]+sum(plane.kt(75)[3][w]*vals.get(plane.A(w),0) for w in W))/Q(512)),'w_max':max(w for w in W if vals.get(plane.A(w),0))}
            return found
        for _,idx in sorted(bad)[:80]:
            active.add(idx)
            rows.append(pool[idx])
    raise RuntimeError('cut iteration limit')

def task(arg):
    ht,case=arg
    path=PART/('gate8a_'+'_'.join(map(str,ht))+'_'+case+'.json')
    if path.exists():return 'cached'
    start=time.monotonic()
    out={'genus':ht,'case':case}
    try: out.update(evaluate(ht,case))
    except Exception as exc:
        out.update(status='UNRESOLVED',detail=repr(exc))
    out['seconds']=round(time.monotonic()-start,3)
    path.write_text(json.dumps(out,separators=(',',':')),encoding='utf8')
    return ht,case,out['status'],out['seconds']

def sweep(cases,workers,honly):
    PART.mkdir(exist_ok=True)
    items=[(g,n) for n in cases for g in sorted(coset.genera(),reverse=True) if g[0] in honly]
    with ProcessPoolExecutor(max_workers=workers) as ex:
        fs=[ex.submit(task,i) for i in items]
        for f in as_completed(fs):
            r=f.result()
            if r!='cached':print(r,flush=True)

def records():
    return [json.loads(p.read_text()) for p in sorted(PART.glob('gate8a_*.json'))]

if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('--solve',action='store_true')
    ap.add_argument('--verify',action='store_true')
    ap.add_argument('--workers',type=int,default=4)
    ap.add_argument('--cases',default='free,b3zero')
    ap.add_argument('--h',default='1,3,5,7')
    ap.add_argument('--assemble',action='store_true',help='Package completed search records and regenerate the Markdown table.')
    ap.add_argument('--integer',nargs=3,type=int,metavar=('H','G0','T'),help='Run the exact variable-parent integer model in one genus.')
    ap.add_argument('--b3',type=int)
    ap.add_argument('--wmax',type=int)
    ap.add_argument('--seconds',type=float,default=30)
    opts=ap.parse_args()
    if opts.integer:
        from gate8a_integer_model import run
        print(json.dumps(run(*opts.integer,opts.seconds,opts.b3,opts.wmax),indent=2))
    if opts.assemble:
        from gate8a_report import package,report
        report(package())
    if opts.solve:
        sweep(opts.cases.split(','),opts.workers,set(map(int,opts.h.split(','))))
    if opts.verify:
        from gate8a_audit import verify
        verify(FILE)


