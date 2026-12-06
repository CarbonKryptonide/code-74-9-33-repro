"""Independent full-grid verification of the fixed integer plane table."""
from itertools import combinations
from collections import Counter
from math import comb
from fractions import Fraction
from functools import cache
from pathlib import Path
import json
from gate8a_fixed import SPECTRA,planes
@cache
def K(n,s,d):
    # Coefficient of (1+z)^(n-d)(1-z)^d in binomial-moment form.
    return sum((-2)**r*comb(d,r)*comb(n-r,s-r) for r in range(min(s,d)+1))
def verify_full(rec):
    A={int(w):v for w,v in rec.get('parent_weights',SPECTRA[rec['name']]).items()}
    weights,T,U=planes(A)
    P={int(j):int(n) for j,n in rec['P']}
    assert all(0<=j<len(T) and 0<n<=U[j] for j,n in P.items())
    pairs=Counter()
    H={w:Counter({(0,0):A[w],(w,0):A[w]}) for w in weights}
    for v,n in P.items():
        t=T[v]
        for i,j in combinations(t,2):pairs[i,j]+=n
        for j,w in enumerate(t):
            for r in range(3):
                if r==j:continue
                u,z=t[r],t[3-j-r]
                a=(w+u-z)//2
                H[w][a,u-a]+=n
    assert sum(P.values())==511*255//3
    for i in weights:
        for j in weights:
            if j>=i:assert pairs[i,j]==(A[i]*A[j] if j!=i else comb(A[i],2))
    B=[]
    for k in range(76):
        val=sum(n*K(75,k,w) for w,n in A.items())
        assert val>=0 and val%512==0
        B.append(val//512)
    field=Counter();total=Counter();number=0
    for w in weights:
        hh=H[w];bb=Counter()
        for u,cnt in A.items():assert sum(n for (a,b),n in hh.items() if a+b==u)==A[w]*cnt
        for i in range(w+1):
            for j in range(76-w):
                value=sum(n*K(w,i,a)*K(75-w,j,b) for (a,b),n in hh.items())
                assert value>=0 and value%512==0,(w,i,j,value)
                q=value//512
                assert q==0 if 1<=i+j<=2 else True
                if w==34 and (i,j) in ((34,0),(0,41),(34,1),(0,40)):assert q==0
                if i==w and j==0:assert q==A[w]*int(w%4==0)
                if i==w and j==1:assert q==0
                for s in (1,2):field[s,i+j]+=comb(i,s)*q
                bb[i+j]+=q;number+=1
        assert all(bb[k]==A[w]*B[k] for k in range(76))
    mismatches=[[s,k,field[s,k]-(512>>s)*comb(k,s)*B[k]] for s in (1,2) for k in range(76)
                if field[s,k]!=(512>>s)*comb(k,s)*B[k]]
    return dict(positive_plane_classes=len(P),plane_sum=sum(P.values()),all_split_rows=number,
                B3=B[3],all_mark_further_moment_mismatches=mismatches)
def verify_complete(rec):
    assert rec['genus']=={'h':7,'G0':-256,'t':0}
    A={int(w):n for w,n in rec['parent_weights'].items()}
    W,T,U=planes(A);ix={t:j for j,t in enumerate(T)}
    cells=rec['planes']
    assert len({(i,j,k) for i,j,k,n in cells})==len(cells)
    witness={'name':'anisotropic_fixed','parent_weights':A,'P':[[ix[(i,j,k)],n] for i,j,k,n in cells]}
    ans=verify_full(witness)
    assert not ans['all_mark_further_moment_mismatches']
    C=[{int(w):n for w,n in row.items()} for row in rec['quotient']]
    assert len(C)==4
    for z,row in enumerate(C):
        assert all(isinstance(n,int) and n>0 for n in row.values())
        assert sum(row.values())==128 and row.get(0,0)==int(z==0)
        assert all(w in A and w%4==2*int(z!=0) for w in row)
        assert sum(w*n for w,n in row.items())==4800
    assert all(sum(row.get(w,0) for row in C)==n for w,n in A.items())
    for u in range(4):
        for j in range(76):
            q=sum((-1)**((((u>>1)*(z&1)+(u&1)*(z>>1))%2))*n*K(75,j,w)
                  for z,row in enumerate(C) for w,n in row.items())
            assert q>=0 and q%512==0
            if j==1:assert q==0
            if j==2:assert q<=37*512 if u else q==0
    for j in range(76):
        q=sum(n*K(75,j,w) for w,n in C[0].items())
        assert q>=0 and q%128==0
    assert sum((-1)**(w//2)*n for w,n in A.items())==-256
    assert ans['B3']==rec['B3'] and rec['A34']==A[34] and rec['w_max']==max(A)
    ans['quotient_fourier_rows']=304
    return ans

if __name__=='__main__':
    import sys
    src=Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).with_name('gate8a_lattice_witness.json')
    rec=json.loads(src.read_text())
    print(verify_complete(rec) if 'quotient' in rec else verify_full(rec))
