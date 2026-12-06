"""Prime order action on binary generator columns; use Python -B to reproduce."""
import argparse
import json
import math
import sys
import time
from collections import Counter
from pathlib import Path
from itertools import combinations_with_replacement
from functools import reduce
from operator import xor

ROOT=Path(__file__).resolve().parent
DEPS=ROOT/"gate7_auto_deps"
if DEPS.is_dir(): sys.path.insert(0,str(DEPS))
PRIMES=[3,5,7,11,13,17,19,23,29,31,37,73]
POLYS={3:[7],5:[31],7:[11,13]}

def order(p):
    d=1
    while pow(2,d,p)!=1: d+=1
    return d

def ceiling(x,n):
    return (x+n-1)//n

def gr(k,d):
    return sum(ceiling(d,1<<i) for i in range(k))

def action(f,blocks):
    def image(x):
        y=x&((1<<f)-1)
        shift=f
        for poly in blocks:
            degree=poly.bit_length()-1
            a=((x>>shift)&((1<<degree)-1))<<1
            if a&(1<<degree): a^=poly
            y|=a<<shift
            shift+=degree
        return y
    return image

def orbits(dim,f,blocks):
    trans=action(f,blocks)
    seen=set()
    out=[]
    for u in range(1,1<<dim):
        if u in seen: continue
        orb=[u]; v=trans(u)
        while v!=u:
            assert v not in orb
            orb.append(v);v=trans(v)
        assert not seen.intersection(orb)
        out.append(orb); seen.update(orb)
    return out

def exclusions(p,d,a,f,c,r):
    # Every nonzero functional has weight >=34 on the entire length.
    if (1<<(a*d-1))*p*c < 34*((1<<(a*d))-1): return "moving_characters_average"
    if f and r<34:
        # The projections of the c cycle labels to the fixed summand span it:
        # a functional annihilating them would have weight at most r.
        dd=ceiling(34-r,p)
        if r==0: dd+=dd%2
        if gr(f,dd)>c: return "fixed_cycle_label_Griesmer"
        if (1<<f)*sum(math.comb(c,i) for i in range((dd-1)//2+1))>1<<c:
            return "fixed_cycle_label_Hamming"
    return None

def solve(p,f,blocks,c,r,seconds):
    from ortools.sat.python import cp_model
    O=orbits(9,f,blocks)
    model=cp_model.CpModel()
    x=[model.new_bool_var("O"+str(o[0])) for o in O]
    model.add(sum(v for v,o in zip(x,O) if len(o)==1)==r)
    model.add(sum(v for v,o in zip(x,O) if len(o)==p)==c)
    for j in range(f):
        parity=model.new_int_var(0,37,"h"+str(j))
        model.add(sum(v for v,o in zip(x,O) if (o[0]>>j)&1)==2*parity)
    if f==3 and r==5: # GL(3,2) transitive on two distinct omitted points
        for v,o in zip(x,O):
            if len(o)==1: model.add(v==int(o[0] not in [1,2]))
    profiles=set()
    for y in range(1,512):
        s=tuple(sum((u&y).bit_count()%2 for u in o) for o in O)
        if s in profiles: continue
        profiles.add(s)
        L=sum(i*v for i,v in zip(s,x) if i)
        model.add(L>=34)
        model.add(L<=70)
    solver=cp_model.CpSolver()
    solver.parameters.num_workers=1
    solver.parameters.max_time_in_seconds=seconds
    solver.parameters.random_seed=41
    # Do not enable floating MIP-bound termination.
    stat=solver.solve(model)
    name=solver.status_name(stat)
    if name in ("OPTIMAL","FEASIBLE"):
        cols=[u for v,o in zip(x,O) if solver.value(v) for u in o]
        from gate7_witness import verify
        verify([[(u>>j)&1 for u in cols] for j in range(9)],dict(p=p,f=f,blocks=blocks,cycles=c))
    return dict(status={"INFEASIBLE":"UNSAT","UNKNOWN":"UNRESOLVED_TIMEOUT"}.get(name,name),
        method="CP-SAT orbit selection",wall_seconds=solver.wall_time,branches=solver.num_branches,
        conflicts=solver.num_conflicts,limit_seconds=seconds,distinct_weight_rows=len(profiles),
        boolean_orbits=len(O))

def main(seconds):
    import ortools
    data=dict(ortools=ortools.__version__,model="Choose distinct nonzero column orbits; exactly r singleton and c size-p orbits. XOR=0 on the fixed summand (moving orbit sums are zero there in the nontrivial summands). Each nonzero character has weight between 34 and 70 inclusive. These conditions force dimension 9. For f=3,r=5 fix the pair of omitted fixed points by GL(3,2).",
      structural_proofs=dict(GL_order="No nontrivial irreducible summand over F2 fits in dimension 9: ord_p(2)>9.",
      length="A fixed column belongs to a space with 2^f-1 nonzero elements, where f=9-a*ord_p(2). Length must equal p*c+r.",
      moving_characters_average="In the e-dimensional moving character space every moving point is evaluated to one by 2^(e-1) characters. Fixed points contribute zero, so p*c*2^(e-1) >= 34*(2^e-1).",
      fixed_cycle_label_Griesmer="For r<34 the c cycle labels projected to F2^f generate a rank-f binary length-c code of distance at least ceil((34-r)/p). For r=0 all of its weights are even. Apply the Griesmer bound.",
      fixed_cycle_label_Hamming="Apply the disjoint Hamming balls bound to the same projected label code.",
      seven_isotypic_lines="The two equal irreducible modules form GF(8)^2 with scalar action. The projected 7-cycles lie on nine GF(8) lines. A nonzero trace character perpendicular to a given line contributes zero there and four on every other selected orbit, so 4*(c-m_line)>=34 forces m_line<=1 at c=10, impossible."),
      classes=[],scope_p3="All 25-cycle subcases; other cycle counts are listed with elementary bound screening only.")
    file=ROOT/"gate7_automorphisms.json"
    def save():
        temp=file.with_suffix(".pending")
        temp.write_text(json.dumps(data,indent=1)+"\n");temp.replace(file)
    todo=[]
    for p in PRIMES:
        d=order(p)
        if d>9:
            data["classes"].append(dict(p=p,ord2=d,status="UNSAT",proof="GL_order"))
        for a in range(1,9//d+1):
            f=9-a*d
            choices=[(c,75-p*c) for c in range(1,76//p+1) if 0<=75-p*c<(1<<f)]
            if not choices:
                data["classes"].append(dict(p=p,ord2=d,moving_multiplicity=a,f=f,status="UNSAT",proof="length"));continue
            for c,r in choices:
                proof=exclusions(p,d,a,f,c,r)
                if proof or p==3 and c!=25:
                    data["classes"].append(dict(p=p,ord2=d,moving_multiplicity=a,f=f,cycles=c,fixed_points=r,status="UNSAT" if proof else "UNTESTED",proof=proof));continue
                for blocks in combinations_with_replacement(POLYS[p],a):
                    # Interchange the two GF(8) irreducibles via inversion of the cyclic generator.
                    if p==7 and blocks.count(11)<blocks.count(13): continue
                    rec=dict(p=p,ord2=d,moving_multiplicity=a,f=f,cycles=c,fixed_points=r,blocks=list(blocks))
                    if p==7 and a==2 and len(set(blocks))==1:
                        rec.update(status="UNSAT",proof="seven_isotypic_lines")
                    elif p==7 and a==2:
                        from gate7_auto_seven import run
                        run()
                        rec.update(status="UNSAT",proof="mixed modules: exhausted moving projections and all binary sign allocations for each fixed character",artifact="gate7_auto_seven.json")
                    elif p==5 and c==14:
                        from gate7_auto_moments import probe
                        results=[probe((u,v,14-u-v),5,8) for u in range(3,9) for v in range(u,9) if 14-u-v>=v]
                        assert len(results)==5 and all(r["status"]=="INFEASIBLE" for r in results)
                        rec.update(status="UNSAT",proof="Character incidence profile integer moments: Parseval, cross moments, Krawtchouk counts for the four sets of fixed labels.",
                                   projected_multiplicity_subcases=results,script="gate7_auto_moments.py")
                    elif p==5 and c==13 and (ROOT/"gate7_auto_five.json").exists():
                        result=json.loads((ROOT/"gate7_auto_five.json").read_text())
                        rec.update(status=result["status"],proof="Exact GL(5,2) reduction and fixed-label feasibility",artifact="gate7_auto_five.json")
                    else:
                        rec["status"]="PENDING"
                        todo.append(rec)
                    data["classes"].append(rec)
    save()
    for rec in sorted(todo,key=lambda r:(r["p"]==3,r["p"])):
        if (ROOT/"gate7_witness.json").exists(): return
        result=solve(rec["p"],rec["f"],rec["blocks"],rec["cycles"],rec["fixed_points"],seconds)
        rec.update(result);save()
        print(rec,flush=True)

if __name__=="__main__":
    ap=argparse.ArgumentParser()
    ap.add_argument("--seconds",type=float,default=120)
    main(ap.parse_args().seconds)
