"""Exact enumerator at the anisotropic upper endpoint."""
from collections import Counter
from itertools import product
from pathlib import Path
from math import comb
import json
from gate8a_planes import kt
ROOT=Path(__file__).resolve().parent

def enumerate_A(b):
    # H moments sum h_i=127, sum i h_i=57. N moments sum n_j=384,
    # sum j n_j=336. Joint second moment sum i^2 h_i+j^2 n_j=831.
    # Their third moment gives
    # sum i(i-2)(2i-3) h_i + sum 2j(j-2)(j-3) n_j = 3(337-4B3).
    # For b >=83 no i or j >=4 can be occupied.
    budget=3*(337-4*b)
    for h1,h3,n1 in product(range(budget+1),range(budget//9+1),range(budget//4+1)):
        if h1+9*h3+4*n1!=budget:continue
        h2,r=divmod(57-h1-3*h3,2)
        if r:continue
        u=336-n1;v=831-h1-4*h2-9*h3-n1
        n3,r=divmod(v-2*u,3)
        if r:continue
        n2,r=divmod(u-3*n3,2)
        if r:continue
        A={0:1,36:127-h1-h2-h3,40:h1,44:h2,48:h3,34:384-n1-n2-n3,38:n1,42:n2,46:n3}
        if min(A.values())<0:continue
        assert [sum(kt(75)[j][w]*v for w,v in A.items()) for j in range(4)]==[512,0,0,512*b]
        yield {w:v for w,v in A.items() if v}

def cosets(A):
    H={w:v for w,v in A.items() if w%4==0}
    N=tuple(A.get(w,0) for w in (34,38,42,46))
    baseline=[sum(kt(75)[j][w]*v*(1 if w%4==0 else -1) for w,v in A.items()) for j in range(76)]
    valid={}
    for a in range(N[1]+1):
        for c in range(N[3]+1):
            b,r=divmod(112-a-3*c,2)
            t=(128-a-b-c,a,b,c)
            if r or any(not 0<=x<=limit for x,limit in zip(t,N)):continue
            s=dict(zip((34,38,42,46),t))
            for j in range(76):
                num=baseline[j]+2*sum(kt(75)[j][w]*x for w,x in s.items())
                if num<0 or num%512 or (j==2 and num>512*37):break
            else:valid[t]=s
    for x in valid:
        for y in valid:
            z=tuple(n-a-b for n,a,b in zip(N,x,y))
            if z in valid:return [H,valid[x],valid[y],valid[z]]
    return None

def solve():
    from gate8a_integral_lattice import lattice
    from gate8a_integral_verify import pack,verify_record
    out=[]
    for b in (84,83):
        for A in enumerate_A(b):
            rec={'b3':b,'A':A,'quotient':cosets(A)}
            if rec['quotient']:
                u=lattice(A,2)
                rec['status']=u['status']
                if 'values' in u: 
                    rec['witness']=pack(7,-256,rec['quotient'],u['values'])
                    verify_record(rec['witness'])
            else:rec['status']='NO_INTEGER_QUOTIENT'
            print(b,rec['status'],flush=True)
            out.append(rec);(ROOT/'gate8a_top.json').write_text(json.dumps(out))
            if 'witness' in rec:break
def verify(records=None):
    from gate8a_integral_verify import verify_record
    from fractions import Fraction
    # Check the budget identity symbolically on every allowed weight.
    # v columns span the four exact moments (class, index, index squared).
    # Constant terms use 127 H positives and 384 elsewhere.
    # 12 B3 = (3/128) sum K3 A. The two cubic leading coefficients cancel.
    def poly(cls,i):
        w=(36 if cls=='H' else 34)+4*i
        cost=i*(i-2)*(2*i-3) if cls=='H' else 2*i*(i-2)*(i-3)
        return Fraction(3*kt(75)[3][w],128)+cost
    triple={}
    for cls in ('H','N'):
        c=poly(cls,0); aa=(poly(cls,2)-2*poly(cls,1)+c)/2;bb=poly(cls,1)-c-aa
        triple[cls]=aa,bb,c
        assert all(poly(cls,i)==aa*i*i+bb*i+c for i in range((70-(36 if cls=='H' else 34))//4+1))
    a,h,c=triple['H'];a2,n,d=triple['N']
    assert a==a2 and Fraction(3*kt(75)[3][0],128)+a*831+h*57+n*336+c*127+d*384==1011
    if records is None:records=json.loads((ROOT/'gate8a_top.json').read_text())
    got=[]
    for rec in records:
        if 'witness' not in rec:continue
        A={int(w):x for w,x in rec['A'].items()}
        assert A in enumerate_A(rec['b3'])
        ck=verify_record(rec['witness'])
        assert int(ck['B3'])==rec['b3']
        got.append(rec['b3'])
    assert sorted(got)==[83,84]
    return got

if __name__=='__main__':
    import sys
    if '--verify' not in sys.argv:solve()
    print('verified exact integer anisotropic endpoints',verify())

