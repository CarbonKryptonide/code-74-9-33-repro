#!/usr/bin/env python3
"""Replay exact integer inequalities; no external solver."""
from math import comb
from pathlib import Path
import json

data=json.loads(Path(__file__).with_name("hull-one-certificate.json").read_text())
den=int(data["denominator"])
assert den>0
bins=[(w,s) for w in range(18) for s in range(25) if (w+s)%2==0 and 34<=3*w+s<=70 and w<=s]
assert bins and len(set(bins))==len(bins)
def C(n,k):return comb(n,k) if 0<=k<=n else 0
def K(n,i,w):return sum((-1)**t*C(w,t)*C(n-w,i-t) for t in range(i+1))
def row(key,J,fixed):
    # A row always denotes an upper bound a*x <= b, made equality if exact.
    if key=="count":return [1]*len(bins),127,True
    if key=="even":return [int(w%2==0) for w,s in bins],63,True
    if key=="fixed-parity":return [(-1)**s for w,s in bins],-1,True
    if key=="G":return [(-1)**((3*w+s)//2) for w,s in bins],-17,True
    if key=="J":return [(-1)**((3*w+s)//2+w) for w,s in bins],J-1,True
    typ,a,b=key.split("/")
    a,b=int(a),int(b)
    if typ=="N":
        assert key in fixed
        return [int((w,s)==(a,b)) for w,s in bins],fixed[key],True
    assert typ=="D" and 0<=a<=17 and 0<=b<=24
    exact=(a,b) in {(0,0),(0,1),(0,2),(1,0),(2,0),(17,0),(0,24)}
    D=fixed.get(key,int((a,b)==(0,0)))
    return [-K(17,a,w)*K(24,b,s) for w,s in bins],C(17,a)*C(24,b)-128*D,exact or key in fixed

def objective(key):
    typ,a,b=key.split("/")
    a,b=int(a),int(b)
    if typ=="N":
        assert (a,b) in bins
        return [int((w,s)==(a,b)) for w,s in bins],0,1
    assert typ=="D" and 0<=a<=17 and 0<=b<=24
    return [K(17,a,w)*K(24,b,s) for w,s in bins],C(17,a)*C(24,b),128

boundCount=0
def bound_side(coeff,offset,factor,mults,J,fixed):
    global boundCount
    rr=0
    cc=[0]*len(bins)
    for k,s in mults.items():
        m=int(s); vec,b,exact=row(k,J,fixed)
        assert m<=0 or exact
        rr+=m*b
        cc=[a+m*v for a,v in zip(cc,vec)]
    assert all(a<=den*b for a,b in zip(cc,coeff))
    result=-((-rr-den*offset)//(den*factor))
    boundCount+=1
    return result

def check_range(spec,J,fixed):
    assert spec["type"]=="range"
    c,o,d=objective(spec["key"])
    lo=bound_side(c,o,d,spec["lower"],J,fixed)
    hi=-bound_side([-x for x in c],-o,d,spec["upper"],J,fixed)
    assert lo==spec["lo"] and hi==spec["hi"]
    return lo,hi

def check_farkas(spec,J,fixed):
    assert spec["type"]=="farkas"
    q=[0]*len(bins); rhs=0
    for k,s in spec["multipliers"].items():
        m=int(s);v,b,exact=row(k,J,fixed)
        assert m>=0 or exact
        rhs+=m*b
        q=[x+m*y for x,y in zip(q,v)]
    assert min(q)>=0 and rhs<0

assert [case["J"] for case in data["cases"]]==[-16,0,16]
for case in data["cases"]:
    J=case["J"]
    if "direct" in case:
        check_farkas(case["direct"],J,{})
        print(f"J={J}: direct exact contradiction")
        continue
    assert case["start"]["key"]=="N/9/9"
    lo,hi=check_range(case["start"],J,{})
    assert [c["m"] for c in case["branches"]]==list(range(lo,hi+1))
    for branch in case["branches"]:
        fixed={"N/9/9":branch["m"]}
        for i,spec in enumerate(branch["steps"]):
            x,y=check_range(spec,J,fixed)
            if i==len(branch["steps"])-1:
                assert x>y
            else:
                assert x==y and spec["key"] not in fixed
                fixed[spec["key"]]=x
        assert branch["steps"]
    print(f"J={J}: all {hi-lo+1} integer branches ({lo} through {hi}) contradicted")
print(f"Exact checks passed: {len(bins)} bins, {boundCount} signed bounds.")
