"""Independent GLOP basis proposal with exact FLINT reconstruction."""
from gate8a_lp import *
def glop(rows,obj=None,phase=False):
    import sys
    sys.path.insert(0,str(Path(__file__).with_name('gate8a_integral_deps')))
    from ortools.linear_solver import pywraplp as py
    from flint import fmpz_mat
    s=py.Solver.CreateSolver('GLOP')
    s.SetTimeLimit(16000)
    s.SetSolverSpecificParametersAsString("use_dual_simplex: false\nsolution_feasibility_tolerance: 1e-6\n")
    obj=obj or {}
    c={'@':1} if phase else obj
    vs={}
    cons=[]
    coeff=[{**d,**({'@':b} if phase and b else {})} for n,d,e,b in rows]
    for (n,_,sense,b),d in zip(rows,coeff):
        scale=max(1,abs(b),max(map(abs,d.values()),default=0))
        co=s.Constraint(b/scale,b/scale if sense=='eq' else s.infinity(),n)
        for k,v in d.items():
            if k not in vs:vs[k]=s.NumVar(0,s.infinity(),k)
            co.SetCoefficient(vs[k],v/scale)
        cons.append(co)
    s.Minimize(sum(u*vs[k] for k,u in c.items()))
    stat=s.Solve()
    if stat!=py.Solver.OPTIMAL:
        if not phase and stat in (py.Solver.INFEASIBLE,py.Solver.ABNORMAL):
            return glop(rows,obj,True)
        raise ValueError(('GLOP status',stat))
    active=[i for i,co in enumerate(cons) if co.basis_status()!=py.Solver.BASIC]
    basic=[k for k,v in vs.items() if v.basis_status()==py.Solver.BASIC]
    assert len(basic)==len(active)
    m=fmpz_mat([[coeff[i].get(k,0) for k in basic] for i in active])
    def vals(v):
        return [Q(int(z.p),int(z.q)) for z in v.entries()]
    def dual():
        return encode(dict(zip([rows[i][0] for i in active],vals(m.transpose().solve(fmpz_mat([[c.get(k,0)] for k in basic]))))))
    if phase and s.Objective().Value()>.5:
        rec={'status':'LP_INFEASIBLE','dual':dual()}
    else:
        x=dict(zip(basic,vals(m.solve(fmpz_mat([[rows[i][3]] for i in active])))))
        assert not x.pop('@',0)
        rec={'status':'LP_FEASIBLE','primal':encode(x)}
        if obj:rec['dual']=dual()
    validate(rows,rec,obj)
    return rec
if __name__=='__main__':
    import gate8a_recover as r,sys
    # Use an all-row basis first. If numerically ill-conditioned, add rows lazily.
    ht=tuple(map(int,sys.argv[1:4]));case=sys.argv[4]
    orig=r.lp.basis_solve
    r.lp.basis_solve=lambda rr,o=None,**kw:glop(rr,o)
    r.recover((ht,case))

