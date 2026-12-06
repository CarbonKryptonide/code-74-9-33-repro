"""Dimension-five necessary integer character moments for one moving order-five block."""
import json
import math
from itertools import combinations,product
from gate7_auto import ROOT
from ortools.sat.python import cp_model
def probe(m,r,sec):
    c=sum(m)
    rows=[]
    for f in range(r+1):
        for k in product(*(range(a+1) for a in m)):
            s=sum(k)
            weights=[5*s+f]+[f+2*c+2*size+s-4*ki for size,ki in zip(m,k)]
            if all(34<=w<=70 and w%2==0 for w in weights):
                rows.append((f,*k))
    mod=cp_model.CpModel()
    x=[mod.new_int_var(0,31,"x"+str(i)) for i in range(len(rows))]
    mod.add(sum(x)==31)
    sizes=(r,*m)
    for i,a in enumerate(sizes):
        mass=sum((a-2*t[i])*v for t,v in zip(rows,x))+a
        if i: mod.add(mass==32*mod.new_bool_var("z"+str(i)))
        else: mod.add(mass==0)
        mod.add(sum((a-2*t[i])**2*v for t,v in zip(rows,x))+a*a==32*a)
    for i,j in combinations(range(4),2):
        inner=sum((sizes[i]-2*t[i])*(sizes[j]-2*t[j])*v for t,v in zip(rows,x))+sizes[i]*sizes[j]
        mod.add(inner==32*mod.new_int_var(0,min(sizes[i],sizes[j]),"int"+str(i)+str(j)))
    # Each one-block primal enumerator has a nonnegative integral dual.
    def K(n,x,j): return sum((-1)**k*math.comb(x,k)*math.comb(n-x,j-k) for k in range(j+1) if k<=x and j-k<=n-x)
    for i,a in enumerate(sizes):
        for j in range(3,a+1):
            val=math.comb(a,j)+sum(K(a,t[i],j)*v for t,v in zip(rows,x))
            mod.add(val==32*mod.new_int_var(0,math.comb(a,j),"B"+str(i)+"_"+str(j)))
    s=cp_model.CpSolver();s.parameters.max_time_in_seconds=sec;s.parameters.num_workers=1
    status=s.solve(mod)
    return dict(c=c,r=r,m=m,nprofiles=len(rows),status=s.status_name(status),branches=s.num_branches,seconds=s.wall_time)
if __name__=="__main__":
    out=[]
    for c,r in [(13,10),(14,5)]:
        for a in range(17-c,c+1):
            for b in range(a,c+1):
                d=c-a-b
                if d<b: continue
                res=probe((a,b,d),r,8);out.append(res);print(res,flush=True)
    (ROOT/"gate7_auto_moments.json").write_text(json.dumps(out,indent=1))
