"""Exact simultaneous row/column generation for numerically degenerate faces."""
import json,math
from concurrent.futures import ProcessPoolExecutor,as_completed
from gate8a_envelope import *
def column_solve(rows,optional,obj,ht):
    allrows={r[0]:r for r in rows+optional}
    nkeys=set().union(*(r[1] for r in allrows.values()))
    ws,ps=allowed(ht,46)
    keys={v for v in nkeys if not v.startswith('P') or v in ps}
    act={r[0]:r for r in rows}
    for it in range(180):
        rr=[(n,{k:v for k,v in d.items() if k in keys},s,b) for n,d,s,b in act.values()]
        rr=[r for r in rr if r[1] or r[3]>0 or (r[3] and r[2]=='eq')]
        try:rec=lp.basis_solve(rr,obj,options={'solver':'simplex','time_limit':5.0,'simplex_strategy':4,'presolve':'on'})
        except (RuntimeError,ArithmeticError,ZeroDivisionError,AssertionError):
            try:rec=lp.basis_solve(rr,obj,options={'solver':'ipm','presolve':'off','time_limit':12})
            except (RuntimeError,ArithmeticError,ZeroDivisionError,AssertionError):
                rec=lp.solve(rr,obj)
        if 'primal' in rec:
            x={k:int(v) for k,v in rec['primal']['num'].items()}
            bad=[]
            for n,d,s,b in optional:
                if n in act:continue
                diff=sum(c*x[k] for k,c in d.items() if k in x)
                if diff<0:bad.append((diff/max(abs(c) for c in d.values()),n))
            if bad:
                for _,n in sorted(bad)[:40]:act[n]=allrows[n]
                continue
        if 'dual' in rec:
            den=int(rec['dual']['den'])
            c=obj if 'primal' in rec else {}
            acc=Counter()
            for n,u in rec['dual']['num'].items():
                u=int(u)
                for k,v in allrows[n][1].items():acc[k]+=u*v
            bad=sorted(((v-den*c.get(k,0),k) for k,v in acc.items() if k not in keys and v>den*c.get(k,0)),reverse=True)
            if bad:
                keys.update(k for _,k in bad[:12])
                continue
        lp.validate(allrows.values(),rec,obj)
        return rec
    raise RuntimeError('column generation limit')

def recover(arg):
    ht,case=arg
    rows=loadrows(ht,case);obj=extrema_obj(case)
    x=column_solve(rows,splits(),obj,ht)
    if 'primal' in x:
        vals=lp.decode(x['primal'])
        x['metrics']={'A34':str(vals['A34']),'B3':str((plane.kt(75)[3][0]+sum(plane.kt(75)[3][w]*vals.get(plane.A(w),0) for w in W))/Q(512)),'w_max':max(w for w in W if vals.get(plane.A(w),0))}
    x.update(case=case,genus=ht,method='row_column_generation')
    recpath(ht,case).write_text(json.dumps(x,separators=(',',':')))
    print(ht,case,x['status'],flush=True)

if __name__=='__main__':
    todo=[]
    # Include failed runs and the small number of interrupted bound jobs.
    import sys
    for case in ('free','b3zero','b3min','b3max','a34min','a34max'):
        for ht in coset.genera():
            p=recpath(ht,case)
            if not p.exists() or 'UNRESOLVED' in p.read_text():
                todo.append((ht,case))
    # Fast selection uses only the current sweep's explicit failures.
    import re
    for n in ('bscan','wscan'):
        for line in (ROOT/f'gate8a_{n}.log').read_text(encoding='utf-16' if (ROOT/f'gate8a_{n}.log').read_bytes().startswith(b'\xff\xfe') else 'utf8').splitlines():
            m=re.search(r"\(\((\d+), (-?\d+), (\d+)\), '(exactb\d+)', 'UNRESOLVED'",line)
            if m:todo.append((tuple(map(int,m.groups()[:3])),m[4]))
    with ProcessPoolExecutor(max_workers=6) as ex:
        fs=[ex.submit(recover,i) for i in todo]
        for f in as_completed(fs):
            try:f.result()
            except Exception as exc:print(repr(exc),flush=True)

