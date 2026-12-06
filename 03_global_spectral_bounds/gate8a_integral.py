"""Search small-support anisotropic spectra with equal nonzero-coset counts.
For each candidate, the spectrum of each of three nonzero cosets is identical.
No failure in this restricted search is a genus elimination.
"""
from pathlib import Path
import sys, json, time, argparse
from itertools import combinations
from collections import Counter, defaultdict
from math import comb,gcd
from functools import reduce,lru_cache
ROOT=Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT/'gate8a_integral_deps'))
from gate8a_cosets import K,hull_ok


def supports(base,n,total):
    maxidx=(70-base)//4
    for j in range(1,maxidx+1):
        for k in range(j,maxidx+1):
            for b in range(total//k+1):
                if b==0 and k!=j or b and j==k:continue
                a,rem=divmod(total-b*k,j)
                if not a or rem or n-a-b<=0:continue
                s={base:n-a-b,base+4*j:a}
                if b:s[base+4*k]=b
                yield j*j*a+k*k*b,s


def candidates():
    ns=defaultdict(list)
    for tot,s in supports(34,128,112):ns[831-3*tot].append(s)
    out=[]
    for tot,hh in supports(36,127,57):
        if not all(hull_ok(7,-256,0,w) for w in hh): continue
        for cc in ns[tot]:
            H={0:1,**hh}
            N=cc.copy()
            Hk=[sum(K(75,j,w)*a for w,a in H.items()) for j in range(38)]
            Nk=[sum(K(75,j,w)*a for w,a in N.items()) for j in range(38)]
            b2=(Hk[2]-Nk[2])//512
            if not 0<=b2<=37:continue
            if any((h+3*n)%512 or (h-n)%512 or min(h+3*n,h-n)<0 for h,n in zip(Hk,Nk)):continue
            b3=(Hk[3]+3*Nk[3])//512
            A=H.copy()
            A.update({w:3*n for w,n in N.items()})
            out.append((b3,A,N))
    return sorted(out,key=lambda a:(len(a[1]),a[0],max(a[1])))


if __name__=='__main__':
    c=candidates();print(len(c),Counter((len(A),b==0) for b,A,N in c));print(c[:3])
from gate8a_planes import terms,raw_split,split_indices,kt,P,A as aname,check_plane_witness
from itertools import combinations_with_replacement

@lru_cache(None)
def table(supp,anisotropic=True):
    tm=terms(75,supp)
    planes=sorted({p for rr in tm.values() for p,m,a,b in rr})
    # Two hull points must have their sum in H.
    pr={p:tuple(map(int,p[1:].split('_'))) for p in planes if not anisotropic or sum(int(w)%4==0 for w in p[1:].split('_'))!=2}
    equations=[]; ineq=[]; congr=[]
    def push(entry,w,i,j,is_eq,factor):
        raw=raw_split(w,i,j,75,supp)
        row={p:raw[p] for p in pr if p in raw}
        row[aname(w)]=raw[aname(w)]-factor
        entry.append((row,is_eq,0))
    for w in supp:
        for i,j in [(0,1),(0,2),(2,0),(w,1)]+([(w,0)] if anisotropic else []):
            push(equations,w,i,j,True,512*int(w%4==0 and i==w and j==0))
        for i,j in split_indices(w):
            ki,kj=kt(w)[i],kt(75-w)[j]
            if all(ki[0]*kj[0]+255*ki[a]*kj[b]>=0 for p,_,a,b in tm[w] if p in pr):
                continue
            push(ineq,w,i,j,False,0)
        for i in range(9):
            for j in range(9-i):
                m=1<<(9-i-j)
                row={aname(w):((i==0)+comb(w,i))*(j==0)%m}
                for p,mul,a,b in tm[w]:
                    if p in pr:
                        row[p]=mul*(comb(a,i)+comb(w-a,i))*comb(b,j)%m
                row={p:((v+m//2)%m)-m//2 for p,v in row.items() if v%m}
                if row:congr.append((row,m))
    for d in (3,4,5):
        for i in range(0,d+1,2):
            c=Counter()
            f=(1<<(10-d))*comb(d,i)-int(i==0)
            for w in supp:
                c.update(raw_split(w,i,d-i,75,supp))
                c[aname(w)]-=f*K(75,d,w)
            equations.append((dict((p,v) for p,v in c.items() if p in pr or p[0]=='A'),True,f*K(75,d,0)))
    for b in (17,18):
        c={p:m for p,m,a,v in tm[34] if p in pr and v==b}; c['A34']=-1
        ineq.append((c,False,0))
    return pr,equations,ineq,congr

def solve_case(A,N,seconds):
    from ortools.sat.python import cp_model
    supp=tuple(sorted(set(A)-{0}));pr,eq,ineq,congr=table(supp)
    mdl=cp_model.CpModel()
    var={};ub={}
    target=lambda w,u: A[w]*A[u] if w!=u else comb(A[w],2)
    for p,tr in pr.items():
        ub[p]=min(target(w,u)//m for (w,u),m in Counter(combinations(tr,2)).items())
        var[p]=mdl.new_int_var(0,ub[p],p)
    for w,u in combinations_with_replacement(supp,2):
        mdl.add(sum(tr.count(w)*(tr.count(u)-(w==u))//(1+(w==u))*var[p] for p,tr in pr.items())==target(w,u))
    for row,iseq,rhs in eq+ineq:
        rhs-=sum(v*A[int(k[1:])] for k,v in row.items() if k[0]=='A')
        co={k:v for k,v in row.items() if v and k in var}
        g=gcd(rhs,*co.values()) or 1
        rhs//=g;co={k:v//g for k,v in co.items()}
        if abs(rhs)+sum(abs(v)*ub[k] for k,v in co.items())>=2**62: raise OverflowError('split row')
        lhs=sum(v*var[k] for k,v in co.items())
        mdl.add(lhs==rhs if iseq else lhs>=rhs)
    for row,m in congr:
        c=sum(v*A[int(k[1:])] for k,v in row.items() if k[0]=='A')%m
        co={k:v for k,v in row.items() if k in var}
        g=gcd(c,m,*co.values())
        c//=g;m//=g;co={k:v//g for k,v in co.items()}
        if m==1:continue
        lo=c+sum(min(0,v)*ub[k] for k,v in co.items())
        hi=c+sum(max(0,v)*ub[k] for k,v in co.items())
        dom=mdl.new_int_var(-((-lo)//m),hi//m,'')
        mdl.add(c+sum(v*var[k] for k,v in co.items())==m*dom)
    solver=cp_model.CpSolver();solver.parameters.num_workers=1;solver.parameters.max_time_in_seconds=seconds
    status=solver.solve(mdl);s=solver.status_name(status)
    out={'A':A,'N':N,'status':s}
    if s in ('OPTIMAL','FEASIBLE'):
        x={p:solver.value(v) for p,v in var.items() if solver.value(v)}
        x.update({aname(w):A[w] for w in supp})
        out.update(check=check_plane_witness(x,integral=True,exact_pairs=True),values=x)
    return out

if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('--solve',action='store_true');ap.add_argument('--seconds',type=float,default=4)
    args=ap.parse_args()
    if args.solve:
        out=[]
        for i,(b3,A,N) in enumerate(candidates()):
            d=solve_case(A,N,args.seconds)
            print(i,b3,d['status'],flush=True);out.append(d)
            (ROOT/'gate8a_integral.json').write_text(json.dumps(out)+'\n')
            if 'values' in d:break
def fixed_cosets():
    A={0:1,34:174,36:101,38:125,40:1,42:54,44:19,46:26,48:6,54:5}
    h={w:v for w,v in A.items() if w%4==0}
    total={w:v for w,v in A.items() if w%4==2}
    Wn=tuple(sorted(total)); nh=128
    const=[sum(K(75,j,w)*a*(1 if w%4==0 else -1) for w,a in A.items()) for j in range(76)]
    valid={}
    for a54 in range(6):
        for a46 in range(27):
            for a42 in range(55):
                a38=112-5*a54-3*a46-2*a42
                a34=128-a38-a42-a46-a54
                tup=(a34,a38,a42,a46,a54)
                if any(not 0<=n<=total[w] for w,n in zip(Wn,tup)):continue
                s2=const[2]+2*sum(K(75,2,w)*n for w,n in zip(Wn,tup))
                if not 0<=s2<=512*37 or s2%512:continue
                if any((x:=const[j]+2*sum(K(75,j,w)*n for w,n in zip(Wn,tup)))<0 or x%512 for j in range(76)):continue
                valid[tup]=dict(zip(Wn,tup))
    for x in valid:
        for y in valid:
            z=tuple(total[w]-a-b for w,a,b in zip(Wn,x,y))
            if z in valid:
                sol={'h':7,'g0':-256,'t':0,'A':A,'quotient':[h,valid[x],valid[y],valid[z]]}
                verify_fixed_cosets(sol)
                return sol
    raise ArithmeticError('no quotient table')

def verify_fixed_cosets(sol):
    from gate8a_planes import kt
    A={int(k):v for k,v in sol['A'].items()}
    s=[{int(k):v for k,v in row.items()} for row in sol['quotient']]
    for z,row in enumerate(s):
        assert sum(row.values())==128 and all(w%4==2*bool(z) for w in row)
        assert sum(w*v for w,v in row.items())==128*75//2
        assert row.get(0,0)==int(not z) and all(v>=0 and isinstance(v,int) for v in row.values())
    assert Counter(A)==sum((Counter(row) for row in s),Counter())
    for b in range(4):
        for j in range(76):
            num=sum((1 if z in (0,b) or b==0 else -1)*kt(75)[j][w]*v
                    for z,row in enumerate(s) for w,v in row.items())
            assert num>=0 and num%512==0
            if j==1:assert num==0
            if j==2:assert (num<=512*37 if b else num==0)
    return True

