"""The two supplied parent spectra with exact unordered-pair multiplicities."""
from collections import Counter
from itertools import combinations_with_replacement
from math import comb
from gate8a_global_joint import base,splits,loadrows,Q
import gate8a_lp as lp
import gate8a_planes as pl
from gate8a_fixed import SPECTRA

def model(name, *, full=True):
    A=SPECTRA[name]
    ht=(5,128,0) if name=='a17_min' else (7,-256,0)
    W=sorted(set(A)-{0})
    pairs={}
    for u,v in combinations_with_replacement(W,2):
        pairs[u,v]=comb(A[u],2) if u==v else A[u]*A[v]
    vars={}
    for tr in combinations_with_replacement(W,3):
        if not pl.triple_ok(75,tr):continue
        m=Counter((tr[i],tr[j]) for i in range(3) for j in range(i+1,3))
        if all(pairs[key]>=cnt for key,cnt in m.items()): vars[pl.P(tr)]=m
    rows=[]
    for n,d,s,b in loadrows(ht,'free')+(splits() if full else []):
        b-=sum(v*A.get(int(k[1:]),0) for k,v in d.items() if k.startswith('A'))
        d={k:v for k,v in d.items() if not k.startswith('A') and (not k.startswith('P') or k in vars)}
        if d or (s=='eq' and b) or b>0:
            rows.append(lp.standard((n,d,s,b)))
    for pair,total in pairs.items():
        rows.append(lp.standard(('pair.%d.%d'%pair,{k:m[pair] for k,m in vars.items() if m[pair]},'eq',total)))
    return rows

if __name__=='__main__':
    import json
    for name in SPECTRA:
        rows=model(name);print(name,len(rows),flush=True)
        ans=lp.solve(rows)
        print(ans['status'],flush=True)
        with open('gate8a_fixedjoint_'+name+'.json','w') as f:json.dump(ans,f)

