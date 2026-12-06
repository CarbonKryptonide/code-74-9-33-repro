"""Gate 8A fixed spectra. Rows stored in native integer scale; phase I is only a proposer."""
from fractions import Fraction
from math import comb, gcd, lcm
from functools import cache, reduce
from itertools import combinations_with_replacement
from collections import Counter, defaultdict
from pathlib import Path
import argparse, json, sys
ROOT=Path(__file__).resolve().parent
SPECTRA={
    'a17_min': {0:1,34:117,36:248,38:4,40:38,42:55,44:8,46:12,48:25,50:3,58:1},
    'anisotropic_fixed': {0:1,34:174,36:101,38:125,40:1,42:54,44:19,46:26,48:6,54:5}}
@cache
def kk(n,i,a):
    return sum((-1)**r*comb(a,r)*comb(n-a,i-r)
               for r in range(max(0,i+a-n), min(a,i)+1))
def planes(A):
    triples=[]; bounds=[]; weights=sorted(set(A)-{0})
    for T in combinations_with_replacement(weights,3):
        i,j,k=T
        if k>i+j or i+j+k>150: continue
        pairs=Counter([(i,j),(j,k),(i,k)])
        ub=min((A[s]*A[t] if s!=t else comb(A[s],2))//f for (s,t),f in pairs.items())
        if ub:
            triples.append(T);bounds.append(ub)
    return weights,triples,bounds
def rows(name, gram):
    """Row convention a.P >= b or a.P = b; split rows give 512 times B."""
    A=SPECTRA[name]; W,T,U=planes(A)
    for s,t in combinations_with_replacement(W,2):
        values={v:sum((p,q)==(s,t) for p,q in ((i,j),(i,k),(j,k))) for v,(i,j,k) in enumerate(T)}
        yield ['pair',s,t],True,{v:x for v,x in values.items() if x},A[s]*A[t] if s!=t else comb(A[s],2)
    hull=Counter();const=0
    for w in W:
        terms={}
        for v,tr in enumerate(T):
            if w not in tr: continue
            others=list(tr);others.remove(w)
            u,z=others
            a=(w+u-z)//2
            terms[v]=(a,u-a,tr.count(w))
        for i in range(0,w+1,2):
            for j in range(76-w):
                # Complement symmetry includes every omitted row. Odd i are identically zero.
                if (i,j)>(w-i,75-w-j):continue
                key=min((i,j),(w-i,75-w-j))
                d=min(i+j,75-i-j)
                exact= d in (1,2) or (w==34 and key in ((0,41),(0,40)))
                rhs=0
                if name=='a17_min' and d==3:exact=True
                if gram and key==(0,75-w-1):exact=True
                if gram and key==(0,75-w) and name=='anisotropic_fixed':
                    exact=True
                    rhs=512*A[w]*int(w%4==0)
                c=2*A[w]*kk(w,i,0)*kk(75-w,j,0)
                vals={v:2*m*kk(w,i,a)*kk(75-w,j,b) for v,(a,b,m) in terms.items()}
                vals={v:x for v,x in vals.items() if x}
                if key==(0,75-w):hull.update(vals);const+=c
                yield ['split',w,i,j],exact,vals,rhs-c
    if gram:yield ['hull'],True,dict(hull),512*((1<<(5 if name=='a17_min' else 7))-1)-const
def phase(name,gram):
    sys.path.insert(0,str(ROOT/'gate8a_integral_deps'))
    from ortools.linear_solver import pywraplp
    W,T,U=planes(SPECTRA[name])
    solver=pywraplp.Solver.CreateSolver('GLOP')
    var=[solver.NumVar(0,u,'') for u in U]
    delta=solver.NumVar(0,solver.infinity(),'')
    cons=[]; data=list(rows(name,gram))
    for key,eq,a,b in data:
        scale=max([abs(b),1]+[abs(c) for c in a.values()])
        for sign in ((1,-1) if eq else (1,)):
            con=solver.Constraint(sign*b/scale,solver.infinity())
            con.SetCoefficient(delta,1)
            for k,c in a.items(): con.SetCoefficient(var[k],sign*c/scale)
            cons.append((con,sign,scale,key))
    solver.Minimize(delta)
    status=solver.Solve()
    if status!=solver.OPTIMAL: raise ValueError(status)
    print(name,gram,len(T),len(data),'phase',delta.solution_value(),flush=True)
    if delta.solution_value()>1e-8:
        dual=defaultdict(Fraction)
        for con,sign,scale,key in cons:
            if con.dual_value()>1e-12:
                dual[tuple(key)]+=sign*Fraction(con.dual_value()).limit_denominator(10**10)/scale
        rec=dict(name=name,gram=gram,status='EXACT_LP_INFEASIBLE',multipliers=[[list(k),str(y)] for k,y in dual.items() if y])
        rec['contradiction_gap']=str(verify(rec))
        return rec
    rec = recover(name,gram,data,var,U) or dict(name=name,gram=gram,status='LP_CANDIDATE')
    return rec
def recover(name,gram,data,var,u):
    # Freeze numerical boundary values, then solve the active equalities rationally.
    guess=[v.solution_value() for v in var]
    x={j:Fraction(round(v)) for j,v in enumerate(guess) if abs(v)<1e-7 or abs(v-u[j])<1e-7}
    free=set(range(len(u)))-set(x)
    piv={}
    for key,eq,a,b in sorted(data,key=lambda rec:not rec[1]):
        if not eq and abs(sum(c*guess[j] for j,c in a.items())-b)>1e-7*max(1,abs(b)):continue
        row={j:Fraction(c) for j,c in a.items() if j in free}
        rhs=b-sum(c*x[j] for j,c in a.items() if j in x)
        while row:
            j=min(row)
            if j not in piv:
                d=row[j]
                piv[j]=({k:v/d for k,v in row.items() if k!=j},rhs/d)
                break
            mul=row.pop(j);other,beta=piv[j]
            rhs-=mul*beta
            for k,v in other.items():
                row[k]=row.get(k,0)-mul*v
                if not row[k]:del row[k]
        if len(piv)==len(free):break
    if len(piv)!=len(free):return None
    for j,(row,rhs) in sorted(piv.items(),reverse=True):x[j]=rhs-sum(v*x[k] for k,v in row.items())
    rec=dict(name=name,gram=gram,status='EXACT_LP_FEASIBLE',P=[[j,str(v)] for j,v in sorted(x.items()) if v])
    verify(rec)
    return rec

def verify(rec):
    A=SPECTRA[rec['name']];W,T,U=planes(A)
    if 'P' in rec:
        x=dict((j,Fraction(z)) for j,z in rec['P'])
        assert all(0<=v<=U[j] for j,v in x.items())
        for key,eq,a,b in rows(rec['name'],rec['gram']):
            actual=sum(c*x.get(k,0) for k,c in a.items())
            assert actual==b if eq else actual>=b,(key,actual,b)
        return 'verified'
    ds={tuple(k):Fraction(v) for k,v in rec['multipliers']}
    acc=Counter();right=Fraction(0)
    for k,eq,a,b in rows(rec['name'],rec['gram']):
        if tuple(k) not in ds:continue
        y=ds.pop(tuple(k));assert eq or y>=0
        for idx,v in a.items():acc[idx]+=v*y
        right+=b*y
    assert not ds
    gap=right-sum(max(0,v)*U[idx] for idx,v in acc.items())
    assert gap>0 and ('contradiction_gap' not in rec or str(gap)==rec['contradiction_gap'])
    # Check the same dual under the unrounded rational pair-incidence bounds.
    def rational_bound(tr):
        i,j,k=tr
        pairs=Counter(((i,j),(i,k),(j,k)))
        return min(Fraction(comb(A[a],2) if a==b else A[a]*A[b],v) for (a,b),v in pairs.items())
    assert right-sum(v*rational_bound(T[idx]) for idx,v in acc.items() if v>0)==gap
    return gap
def integer_model(name,seconds):
    sys.path.insert(0,str(ROOT/'gate8a_integral_deps'))
    from ortools.sat.python import cp_model
    model=cp_model.CpModel()
    A=SPECTRA[name];W,T,U=planes(A)
    X=[model.new_int_var(0,u,'p%d'%j) for j,u in enumerate(U)]
    norows=0
    for key,eq,a,b in rows(name,True):
        if key[0]=='split' and not eq:
            w=key[1]
            # From total marked incidences sum mP=255 A_w.
            if all(v*255*A[w]>=b*T[j].count(w) for j,v in a.items()) and b<=0:
                continue
        g=reduce(gcd,[abs(b)]+[abs(i) for i in a.values()]) or 1
        b//=g;a={j:v//g for j,v in a.items()}
        # Shift a mark-incidence multiple out of a row to reduce its norm.
        if sum(abs(v)*U[j] for j,v in a.items())>10**17:
            raise OverflowError(key)
        lhs=sum(v*X[j] for j,v in a.items())
        model.add(lhs==b if eq else lhs>=b);norows+=1
    mods=0
    for w in W:
        for i in range(9):
            for j in range(9-i):
                mod=512>>(i+j)
                # Mixed binomial moments form a unitriangular generating-function basis.
                c=(A[w]*(int(i==0)+comb(w,i))*int(j==0))%mod
                co={}
                for t,tr in enumerate(T):
                    if w not in tr:continue
                    others=list(tr);others.remove(w);u,z=others
                    a=(w+u-z)//2;b=u-a
                    v=tr.count(w)*(comb(a,i)+comb(w-a,i))*comb(b,j)
                    v%=mod
                    if v>mod//2:v-=mod
                    if v:co[t]=v
                if not co:
                    assert c==0
                    continue
                # No modulus information when gcd divides all terms by mod.
                g=reduce(gcd,[mod,c]+list(co.values()))
                mod//=g;c//=g;co={t:v//g for t,v in co.items()}
                lo=c+sum(min(0,v)*U[t] for t,v in co.items())
                hi=c+sum(max(0,v)*U[t] for t,v in co.items())
                model.add(c+sum(v*X[t] for t,v in co.items())==mod*model.new_int_var(-((-lo)//mod),hi//mod,''))
                mods+=1
    err=model.validate()
    if err:raise RuntimeError(err)
    s=cp_model.CpSolver();s.parameters.num_workers=4;s.parameters.max_time_in_seconds=seconds
    print('MIP rows',norows,'congruences',mods,flush=True)
    status=s.solve(model)
    print('MIP',s.status_name(status),s.wall_time,flush=True)
    record=dict(status=s.status_name(status),solver='OR-Tools CP-SAT',limit_seconds=seconds,workers=4,wall_seconds=s.wall_time)
    if status in (cp_model.FEASIBLE,cp_model.OPTIMAL):
        record['witness']=dict(name=name,gram=True,status='EXACT_INTEGER_FEASIBLE',P=[[j,str(s.value(v))] for j,v in enumerate(X) if s.value(v)])
        verify(record['witness'])
    return record


if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('--verify',action='store_true');ap.add_argument('--solve',action='store_true')
    args=ap.parse_args()
    path=ROOT/'gate8a_fixed.json'
    if args.verify:
        for q in json.loads(path.read_text()):print(q['name'],verify(q))
    else:
        result=[]
        for name in SPECTRA:
            r=phase(name,False)
            if r['status']!='EXACT_LP_INFEASIBLE':r=phase(name,True)
            result.append(r)
        path.write_text(json.dumps(result,indent=2)+'\n',encoding='utf-8')


