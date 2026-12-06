"""Weight-class counts of the lines in PG(8,2), coupled across marked words."""
from collections import Counter,defaultdict
from itertools import combinations_with_replacement
from math import comb
from time import perf_counter
from gate2_macwilliams import krawtchouk_table
from ortools.sat.python import cp_model


def run(A, seconds, fixed_split=None):
    weights = sorted(w for w in A if w)
    model = cp_model.CpModel()
    triples = {}
    pair_terms = defaultdict(list)
    h = {w:defaultdict(list) for w in weights}
    for triple in combinations_with_replacement(weights,3):
        i,j,k = triple
        if k>i+j or i+j+k>150:
            continue
        cnt = Counter(triple)
        pair_counts = Counter()
        for x in range(3):
            for y in range(x):
                pair_counts[triple[y],triple[x]]+=1
        bound=min((comb(A[s],2) if s==t else A[s]*A[t])//n for (s,t),n in pair_counts.items())
        if not bound: continue
        v = model.new_int_var(0,bound,"plane_"+"_".join(map(str,triple)))
        triples[triple]=v
        for key,n in pair_counts.items(): pair_terms[key].append(n*v)
        for w,m in cnt.items():
            others=list(triple)
            others.remove(w)
            for u,n in Counter(others).items():
                pair=list(others)
                pair.remove(u)
                z=pair[0]
                a=(w+u-z)//2
                b=u-a
                h[w][a,b].append(m*n*v)
    for i,j in combinations_with_replacement(weights,2):
        model.add(sum(pair_terms[i,j]) == (comb(A[i],2) if i==j else A[i]*A[j]))
    rows={}
    for w in weights:
        h[w][0,0].append(A[w])
        h[w][w,0].append(A[w])
        rows[w]={key:sum(terms) for key,terms in h[w].items()}
        words=rows[w]
        kn=krawtchouk_table(75-w)
        kw=krawtchouk_table(w)
        for i,j in [(0,1),(0,2),(2,0)]:
            model.add(sum(kw[i][a]*kn[j][b]*n for (a,b),n in words.items())==0)
        if w==34:
            for i,j in [(34,0),(34,1)]:
                model.add(sum(kw[i][a]*kn[j][b]*n for (a,b),n in words.items())==0)
            # Every single mark contains at least one b=17 pair and one b=18 pair.
            for b in (17,18):
                model.add(sum(n for (a,j),n in words.items() if j==b)>=2*A[w])
            if fixed_split:
                for a,b,n in fixed_split:
                    model.add(words.get((a,b),0)>=n*(1+(a==17)))
                    model.add(words.get((34-a,b),0)>=n*(1+(a==17)))
    # Check the conditional split transforms after the integer search. Each answer
    # includes its exact integer witness and full postcheck if available.
    solver=cp_model.CpSolver()
    solver.parameters.num_workers=1
    start=perf_counter()
    solver.parameters.max_time_in_seconds=seconds
    from ortools.linear_solver import pywraplp
    mip=pywraplp.Solver.CreateSolver("SCIP")
    mip.SetTimeLimit(int(1000*seconds))
    mip.SetNumThreads(1)
    mip_vars=[mip.IntVar(v.domain[0],list(v.domain)[-1],v.name) for v in model.proto.variables]
    for c in model.proto.constraints:
        if not c.has_linear():
            if c.has_bool_and() and not c.bool_and.literals: continue
            assert c.has_bool_or() and len(c.bool_or.literals)==1, str(c)
            lit=c.bool_or.literals[0]
            assert lit>=0
            mip.Add(mip_vars[lit]==1)
            continue
        row=c.linear
        con=mip.Constraint(row.domain[0],list(row.domain)[-1])
        for i,k in zip(row.vars,row.coeffs):
            con.SetCoefficient(mip_vars[i],int(k))
    proposal=mip.Solve()
    if proposal in (pywraplp.Solver.OPTIMAL,pywraplp.Solver.FEASIBLE):
        for v,mv in zip([model.get_int_var_from_proto_index(i) for i in range(len(mip_vars))],mip_vars):
            model.add(v==round(mv.solution_value()))
    solver.parameters.max_time_in_seconds=5 if proposal in (0,1) else 1
    status=solver.solve(model)
    out=dict(status=solver.status_name(status),wall_seconds=perf_counter()-start,
             branches=solver.num_branches,scip_limit_seconds=seconds,scip_status=proposal,cp_limit_seconds=solver.parameters.max_time_in_seconds,parent_weights=A)
    if status in (cp_model.OPTIMAL,cp_model.FEASIBLE):
        planes=[[i,j,k,solver.value(v)] for (i,j,k),v in triples.items() if solver.value(v)]
        out["planes"]=planes
        hist={}
        for w in weights:
            r={key:solver.value(expr) for key,expr in rows[w].items()}
            assert sum(r.values())==512*A[w]
            assert all(sum(n for (a,b),n in r.items() if a+b==u)==A[w]*v for u,v in A.items())
            kw,kn=krawtchouk_table(w),krawtchouk_table(75-w)
            violations=Counter()
            for i in range(0,w//2+1,2):
                for j in range(76-w):
                    num=sum(kw[i][a]*kn[j][b]*v for (a,b),v in r.items())
                    if num%512: violations["divisibility"]+=1
                    if num<0: violations["sign"]+=1
            hist[w]=dict(violations)
        out["higher_split_transform_violation_counts"]=hist
    return out





