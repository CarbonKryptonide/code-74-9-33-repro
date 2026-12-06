"""Exhaust the two nonisomorphic order-seven moving blocks via character projections."""
import json
from collections import Counter
from functools import reduce
from itertools import combinations_with_replacement, product
from operator import xor
from pathlib import Path
from time import perf_counter
from gate7_auto import orbits

def run():
    start=perf_counter()
    move=orbits(6,0,[11,13])
    W=sorted(set(tuple(sum((y&v).bit_count()%2 for v in o) for o in move) for y in range(1,64)))
    assert len(W)==len(move)==9
    fixed=[3,4,5,6,7]
    fw=[sum((t&u).bit_count()%2 for u in fixed) for t in range(8)]
    fm=reduce(xor,fixed)
    totals=Counter()
    survivors=[]
    for partition in combinations_with_replacement(range(9),10):
        totals["projected_count_vectors"]+=1
        m=tuple(partition.count(i) for i in range(9))
        if max(m)>8: continue
        base=[sum(a*b for a,b in zip(w,m)) for w in W]
        if min(base)<34: continue
        totals["pure_moving_pass"]+=1
        table={}
        for t in range(1,8):
            key=fw[t]
            if key in table: continue
            allowed=[]
            for k in product(*(range(n+1) for n in m)):
                # The t=1 group flips each orbit contribution from W to 7-W.
                wt=7*sum(k)+key
                if wt%2 or not 34<=wt<=70: continue
                if all(34<=b+key+sum((7-2*u)*z for u,z in zip(w,k))<=70 for b,w in zip(base,W)):
                    allowed.append(k)
            table[key]=allowed
        if any(not lst for lst in table.values()): continue
        totals["all_fixed_character_profiles_nonempty"]+=1
        # A partial Fourier table describes how many cycles of each moving
        # type carry each label projected onto the first l fixed coordinates.
        # On adjoining character t the old bin splits into nonnegative counts;
        # at level three each bin contains at most one selected column orbit.
        def visit(depth,bins,mom):
            if depth==3:
                totals["realizable_label_assignments"]+=1
                cols=fixed.copy()
                for u,row in enumerate(bins):
                    for i,b in enumerate(row):
                        if b: cols.extend((v<<3)|u for v in move[i])
                from gate7_witness import verify
                verify([[(v>>j)&1 for v in cols] for j in range(9)],"order 7 mixed")
                return True
            n=1<<depth
            # For each new character, its fixed-word constraints stand alone.
            # Filter after each choice using capacity of every projected bin.
            partial=[[0]*9 for _ in range(n)]
            def assign(k):
                if k==n:
                    plus=[[(a+v//n)//2 for a,v in zip(bins[u],partial[u])] for u in range(n)]
                    minus=[[a-b for a,b in zip(bins[u],plus[u])] for u in range(n)]
                    return visit(depth+1,plus+minus,mom)
                for counts in table[fw[n+k]]:
                    signed=[a-2*b for a,b in zip(m,counts)]
                    for u in range(n):
                        sign=-1 if (k&u).bit_count()%2 else 1
                        for i in range(9): partial[u][i]+=sign*signed[i]
                    ok=True
                    if k==n-1:
                        cap=1<<(2-depth)
                        for u in range(n):
                            for i,s in enumerate(partial[u]):
                                parent=bins[u][i]
                                if (s+n*parent)%(2*n) or abs(s)>n*parent or (n*parent+abs(s))//(2*n)>cap:
                                    ok=False;break
                            if not ok:break
                    if ok and assign(k+1): return True
                    for u in range(n):
                        sign=-1 if (k&u).bit_count()%2 else 1
                        for i in range(9): partial[u][i]-=sign*signed[i]
                return False
            return assign(0)
        if visit(0,[list(m)],[]): break
    out=dict(status="SAT" if totals["realizable_label_assignments"] else "UNSAT",
             counts=dict(totals),fixed_cols=fixed,irred_polys=[11,13],moving_orbits=move,
             wall_seconds=perf_counter()-start)
    Path("gate7_auto_seven.json").write_text(json.dumps(out,indent=1)+"\n")
    print(out["status"],dict(totals))
if __name__=="__main__": run()
