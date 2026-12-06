"""Rank-one moving module: enumerate label subsets canonically, modulo AGL(5,2)."""
from itertools import combinations,product
from collections import Counter
import json
from gate7_auto import ROOT,orbits

T=range(32)
P=[sum(((u&t).bit_count()%2)<<u for u in T) for t in T]
def mask(points):return sum(1<<p for p in points)
def wt(x):return tuple((p&x).bit_count() for p in P)
def automorphisms(S):
    # Columns are fixed-coordinate labels including 0. GL preserves each
    # assigned moving orbit type. Build basis images and check every new coset.
    colors=[tuple((s>>u)&1 for s in S) for u in T]
    src=[0]; layers=[]
    for _ in range(5):
        a=min(set(T)-set(src),key=lambda u: sum(c==colors[u] for c in colors))
        cos=[u^a for u in src]
        layers.append((a,[colors[u] for u in cos]))
        src+=cos
    def rec(image,depth):
        if depth==5:yield dict(zip(src,image));return
        a,cs=layers[depth]
        for b in T:
            if b in image or colors[b]!=colors[a]:continue
            nxt=[v^b for v in image]
            if all(colors[v]==c for v,c in zip(nxt,cs)):yield from rec(image+nxt,depth+1)
    return rec([0],0)

def fives():
    # An unordered 5-subset has a linearly independent basis, with at most
    # two remaining elements in its span. Generate all possibilities then
    # use the 5-point permutations to check equivalence.
    from itertools import permutations
    reps=[]
    for dim in range(3,6):
        bas=[1<<j for j in range(dim)]
        for rest in combinations(set(range(1<<dim))-set(bas),5-dim):
            src=sorted(bas+list(rest))
            # Dependency code on the 5 points determines binary GL equivalence.
            def rels(cols):
                span=[0]
                for u in cols:span+=[u^v for v in span]
                return tuple(i for i,v in enumerate(span) if v==0)
            sig=min(rels(perm) for perm in permutations(src))
            if any(key==sig for key,m in reps):continue
            reps.append((sig,mask(src)))
    return [m for key,m in reps]

def solve13():
    from ortools.sat.python import cp_model
    M=orbits(4,0,[31])
    w=sorted(set(tuple(sum((v&y).bit_count()%2 for v in o) for o in M) for y in range(1,16)))
    assert w==[(2,2,4),(2,4,2),(4,2,2)]
    # Translate only the notation of the three types: multiplicity-5 type comes first.
    allowed={}
    c=13; sizes=(5,4,4)
    for k in product(*(range(a+1) for a in sizes)):
        s=sum(k); coeff=[5*s]+[2*c+2*a+s-4*b for a,b in zip(sizes,k)]
        allowed[k]=[f for f in range(11) if all(34<=b+f<=70 and (b+f)%2==0 for b in coeff)]
    all4=[(mask(vs),wt(mask(vs))) for vs in combinations(T,4)]
    stats=Counter()
    for A in fives():
        aw=wt(A)
        opt=[(b,bw) for b,bw in all4 if all(any(allowed[a,k,l] for l in range(5)) for a,k in zip(aw[1:],bw[1:]))]
        group=list(automorphisms([A]))
        seen=set()
        for b,bw in opt:
            if b in seen:continue
            points=[u for u in T if b>>u&1]
            seen.update(mask(g[u] for u in points) for g in group)
            stats["B_representatives"]+=1
            # Requirements per character on C. Represent allowed subset via integers.
            valid=[sum(1<<l for l in range(5) if allowed[a,k,l]) for a,k in zip(aw,bw)]
            for C,cw in opt:
                if any(not(valid[t]>>cw[t]&1) for t in T if t):continue
                stats["triples"]+=1
                from operator import xor
                from functools import reduce
                required=reduce(xor,(u for u in T if ((A^b^C)>>u)&1),0)
                # End fixed-word weights via recursive inverse Fourier
                # extension. At every fixed subspace, recover how many of 10
                # fixed labels have each projection. At leaves enforce 0/1
                # multiplicity and absence of the zero vector.
                opts={t:allowed[aw[t],bw[t],cw[t]] for t in T if t}
                # Expected fixed support is small, initialize a 0-1 solve.
                model=cp_model.CpModel()
                zz=[model.new_bool_var(str(u)) for u in range(1,32)]
                model.add(sum(zz)==10)
                for t,ls in opts.items():
                    z=model.new_int_var_from_domain(cp_model.Domain.from_values(ls),"a"+str(t))
                    model.add(sum(zz[u-1] for u in range(1,32) if (u&t).bit_count()%2)==z)
                sol=cp_model.CpSolver();sol.parameters.num_workers=1
                status=sol.solve(model)
                if sol.status_name(status)=="INFEASIBLE":continue
                assert sol.status_name(status) in ("FEASIBLE","OPTIMAL")
                cols=[u for u,z in enumerate(zz,1) if sol.value(z)]
                for n,orb in zip([A,b,C],M):cols.extend((v<<5)|u for u in T if n>>u&1 for v in orb)
                from gate7_witness import verify
                verify([[(u>>j)&1 for u in cols] for j in range(9)],"order 5, 13 cycles")
                return True,stats
        print("A",A,"group",len(group),"opt",len(opt),stats,flush=True)
    return False,stats
if __name__=="__main__":
    status,stats=solve13()
    (ROOT/"gate7_auto_five.json").write_text(json.dumps(dict(status="SAT" if status else "UNSAT",stats=stats),indent=1))
