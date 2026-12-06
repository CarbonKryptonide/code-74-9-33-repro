"""Produce one [42,8,18] parent outside the single-pair family to check the published cap."""
import json
import subprocess
from collections import Counter
from pathlib import Path

ROOT=Path(__file__).resolve().parent
def main():
    seed=json.loads((ROOT/"gate6_orbits"/"explicit-05.json").read_text())["columns40"]
    freq=Counter(seed)
    duplicate,=[v for v,n in freq.items() if n==2]
    # Fix both copies on the same side, then reduce by adding a seed row.
    span={0,duplicate}
    fixed=[duplicate,duplicate]
    free=[]
    for v,n in sorted(freq.items()):
        if n==2: continue
        if v in span: free.append(v)
        else:
            fixed.append(v)
            span.update([w^v for w in span])
    left,right,last=free[:16],free[16:-1],free[-1]
    rows=[[len(left),len(right),0,1,90]]
    def bits(y,points):
        return sum(((v&y).bit_count()%2)<<i for i,v in enumerate(points))
    for y in range(128):
        # Two lifts of projected zero always contribute two to an odd-row word.
        rows.append([bits(y,left),bits(y,right),bits(y,[last]),16-bits(y,fixed).bit_count()])
    inp="".join(" ".join(map(str,r))+"\n" for r in rows)
    out=subprocess.run(["./gate2_sample_ext"],cwd=ROOT,input=inp,text=True,capture_output=True,check=True)
    solution=next(line for line in out.stdout.splitlines() if line.startswith("S "))
    _,l,r,p=solution.split()
    mask=int(l) | int(r)<<len(left) | int(p)<<(len(free)-1)
    parent=sorted([128,128]+fixed+[v|(((mask>>i)&1)<<7) for i,v in enumerate(free)])
    weights=Counter(sum((v&y).bit_count()%2 for v in parent) for y in range(1,256))
    counts=Counter(parent)
    assert len(parent)==42 and 0 not in counts and sorted(counts.values())==[1]*38+[2,2]
    assert min(weights)==18 and all(w%2==0 for w in weights) and sum(weights.values())==255
    data=dict(columns42=parent,rank=8,distance=18,dual_distance=2,seed="explicit-05",
              repeated_columns=[v for v,n in counts.items() if n==2],weights=weights)
    (ROOT/"gate6_parent_count_witness.json").write_text(json.dumps(data,indent=1)+"\n")
    print(data["repeated_columns"],dict(weights))
if __name__=="__main__": main()
