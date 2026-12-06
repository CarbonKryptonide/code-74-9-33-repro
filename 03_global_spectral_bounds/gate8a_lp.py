"""Exact replay of LP bases and dual obstructions. Variables are nonnegative.
Each row is (id, integer coefficient mapping, 'eq' or 'ge', integer rhs).
HiGHS supplies a candidate basis only. All accepted decisions use exact arithmetic.
"""
from fractions import Fraction as Q
from math import gcd,lcm
from pathlib import Path
import sys

DEPS = Path(__file__).resolve().with_name('gate8a_deps')
if DEPS.is_dir():
    sys.path.insert(0,str(DEPS))

def standard(r):
    name,d,s,b=r
    d={k:v for k,v in d.items() if v}
    if s in ('<=','le'):
        d={k:-v for k,v in d.items()}
        b=-b
        s='ge'
    s={'=':'eq','==':'eq','>=':'ge'}.get(s,s)
    assert s in ('eq','ge')
    den=lcm(*(getattr(x,'denominator',1) for x in [b,*d.values()]))
    b=int(b*den)
    d={k:int(v*den) for k,v in d.items()}
    g=gcd(b,*d.values()) or 1
    if g!=1:
        b//=g
        d={k:v//g for k,v in d.items()}
    return name,d,s,b

def encode(values):
    den=lcm(*(v.denominator for v in values.values()))
    return {'den':str(den),'num':{k:str(int(v*den)) for k,v in values.items() if v}}

def decode(packed):
    return {k:Q(int(v),int(packed['den'])) for k,v in packed['num'].items()}

def validate(rows, rec, objective=None):
    """Check exact primal equalities, inequalities and a dual lower bound."""
    rows={n:(d,s,b) for n,d,s,b in rows}
    c=(objective or {}) if 'primal' in rec else {}
    if 'primal' in rec:
        enc=rec['primal']
        den=int(enc['den'])
        x={k:int(v) for k,v in enc['num'].items()}
        assert den>0 and all(v>=0 for v in x.values())
        for name,(d,s,b) in rows.items():
            err=sum(v*x.get(k,0) for k,v in d.items())-b*den
            if err<0 or (s=='eq' and err):
                raise ArithmeticError(('primal',name,err))
    if 'dual' in rec:
        enc=rec['dual']
        den=int(enc['den'])
        assert den>0
        y={k:int(v) for k,v in enc['num'].items()}
        acc={}
        bsum=0
        for name,u in y.items():
            d,s,b=rows[name]
            if s=='ge' and u<0: raise ArithmeticError(('dual sign',name))
            bsum+=u*b
            for k,v in d.items():
                acc[k]=acc.get(k,0)+u*v
        for k in c: acc.setdefault(k,0)
        if any(v>den*c.get(k,0) for k,v in acc.items()):
            raise ArithmeticError('dual column')
        if 'primal' in rec:
            assert Q(bsum,den)==Q(sum(v*x.get(k,0) for k,v in c.items()),int(rec['primal']['den']))
        else: assert bsum>0

def basis_solve(rows, objective=None, phase=False, options=None):
    import numpy as np
    import highspy as hp
    from flint import fmpz_mat
    objective=objective or {}
    rr=[(n,{**d,**({'@':b} if phase and b else {})},s,b) for n,d,s,b in rows]
    c={'@':1} if phase else objective
    keys=sorted(set(c).union(*(d.keys() for _,d,_,_ in rr)))
    idx={k:i for i,k in enumerate(keys)}
    costs=[c.get(k,0) for k in keys]
    solver=hp.Highs()
    for k,v in {'output_flag':False,'threads':1,'time_limit':12.0,'simplex_iteration_limit':15000,'solver':'simplex','primal_feasibility_tolerance':1e-8,'dual_feasibility_tolerance':1e-9,**(options or {})}.items():
        solver.setOptionValue(k,v)
    inf=hp.kHighsInf
    solver.addCols(len(keys),costs,np.zeros(len(keys)),np.full(len(keys),inf),0,[],[],[])
    a=[]; j=[]; start=[]; lo=[]; hi=[]
    for _,d,s,b in rr:
        scale=max(1,max(map(abs,d.values()),default=0))
        start.append(len(j))
        lo.append(b/scale)
        hi.append(b/scale if s=='eq' else inf)
        for k,v in d.items():
            j.append(idx[k]);a.append(v/scale)
    solver.addRows(len(rr),lo,hi,len(j),start,j,a)
    solver.run()
    status=solver.getModelStatus()
    if status!=hp.HighsModelStatus.kOptimal:
        if status==hp.HighsModelStatus.kInfeasible and not phase:
            return basis_solve(rows,objective,True,options)
        raise RuntimeError(str(status))
    status,base=solver.getBasicVariables()
    assert status==hp.HighsStatus.kOk
    slack={-int(i)-1 for i in base if i<0}
    active=[i for i in range(len(rr)) if i not in slack]
    basic=[keys[int(i)] for i in base if i>=0]
    assert len(basic)==len(active)
    M=fmpz_mat([[rr[i][1].get(k,0) for k in basic] for i in active])
    def vals(v):
        return [Q(int(z.p),int(z.q)) for z in v.entries()]
    if phase and solver.getObjectiveValue()>.001:
        y=vals(M.transpose().solve(fmpz_mat([[c.get(k,0)] for k in basic])))
        ret={'status':'LP_INFEASIBLE','dual':encode({rr[i][0]:v for i,v in zip(active,y) if v})}
        validate(rows,ret)
        return ret
    x=dict(zip(basic,vals(M.solve(fmpz_mat([[rr[i][3]] for i in active])))))
    if x.pop('@',0):raise ArithmeticError('positive phase objective at witness')
    ret={'status':'LP_FEASIBLE','primal':encode(x)}
    if objective and not phase:
        y=vals(M.transpose().solve(fmpz_mat([[c.get(k,0)] for k in basic])))
        ret['dual']=encode({rr[i][0]:v for i,v in zip(active,y) if v})
    validate(rows,ret,objective)
    return ret

def solve(rows,objective=None):
    exc=None
    for op in ({},{'presolve':'off'},{'presolve':'off','simplex_strategy':4},{'presolve':'on','simplex_scale_strategy':3,'primal_feasibility_tolerance':1e-10}):
        try:
            return basis_solve(rows,objective,options=op)
        except (ArithmeticError,RuntimeError,ZeroDivisionError,AssertionError) as e:
            exc=e
    raise RuntimeError(f'No exact basis recovered: {exc}')


