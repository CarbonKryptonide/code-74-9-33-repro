"""Exact integer branching on ordinary and hull counts near LP endpoints.
Each eliminated slice is a finite binary cover with a Farkas certificate at
every leaf. Relaxation uses the parent/coset projection, so all cuts lift.
"""
from gate8a_envelope import *
from gate8a_cosets import structure
from gate8a_glop import glop
def projection(ht,b):
    rr=loadrows(ht,'exactb'+str(b))
    return [r for r in rr if not any(k.startswith('P') for k in r[1]) and not r[0].startswith('markB3')]
def integrals(ht):
    group,_=structure(*ht[:2])
    ds={plane.A(w):1 for w in W}
    ds.update({'XH'+str(w):1 for w in W})
    for a,z in group.items():
        if a=='H':continue
        ds['C'+a]=len(z)
        for w in W:ds['X'+a+str(w)]=ds['Y'+a+str(w)]=len(z)
    return ds
def cut(k,scale,n,right,depth):
    return (f'branch{depth}',{k:scale if right else -scale},'ge',n+1 if right else -n)
def search(arg,limit=70):
    ht,b=arg
    rr=projection(ht,b)
    ds=integrals(ht)
    count=0
    def visit(path):
        nonlocal count
        count+=1
        if count>limit:raise StopIteration
        try:res=lp.basis_solve(rr+path)
        except (ArithmeticError,AssertionError,ZeroDivisionError,RuntimeError):
            res=glop(rr+path)
        if 'dual' in res:return {'dual':res['dual']}
        vals=lp.decode(res['primal'])
        frac=[(k,vals[k]*n) for k,n in ds.items() if k in vals and (vals[k]*n).denominator>1]
        if not frac:raise StopIteration
        # A nonintegral small positive count typically removes a weight entirely.
        k,value=max(frac,key=lambda q:(q[0].startswith('C'),q[0].startswith(('A','XH')),q[1]<1,min(q[1]%1,(-q[1])%1)))
        n=floor(value)
        return {'var':k,'floor':n,'le':visit(path+[cut(k,ds[k],n,False,len(path))]),'gt':visit(path+[cut(k,ds[k],n,True,len(path))])}
    try:
        tree=visit([])
        rec={'genus':ht,'B3':b,'tree':tree,'nodes':count}
        verify_one(rec)
        return rec
    except (StopIteration,ValueError,ArithmeticError,RuntimeError,AssertionError):return None
def verify_one(rec):
    ht=tuple(rec['genus']);b=rec['B3']
    rows=projection(ht,b);ds=integrals(ht)
    nvisited=0
    def check(tree,path):
        nonlocal nvisited
        nvisited+=1
        if 'dual' in tree:
            lp.validate(rows+path,tree)
            return
        k,n=tree['var'],tree['floor']
        assert type(n)==int
        for right,key in [(False,'le'),(True,'gt')]:
            check(tree[key],path+[cut(k,ds[k],n,right,len(path))])
    check(rec['tree'],[])
    assert nvisited==rec['nodes']
def main():
    f=ROOT/'gate8a_branch.json'
    results=[]
    d=json.loads(FILE.read_text(encoding='utf8'))
    todo=[]
    for e in d['envelope']:
        if e['genus'][0] not in (3,5,7) or not e.get('integer_B3_with_rational_witness'):continue
        hi=e['integer_B3_with_rational_witness'][-1][1]
        todo.extend((tuple(e['genus']),b) for b in (hi,hi-1))
    with ProcessPoolExecutor(max_workers=6) as ex:
        for future in as_completed([ex.submit(search,i) for i in todo]):
            rec=future.result()
            if rec:
                results.append(rec);print(rec['genus'],rec['B3'],rec['nodes'],flush=True)
                f.write_text(json.dumps(results,separators=(',',':')))
if __name__=='__main__':main()

