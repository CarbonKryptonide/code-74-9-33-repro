"""Solve a fixed anisotropic split integer system after exact affine-lattice reduction."""
from gate8a_integral import *
import gate8a_lp
from flint import fmpz_mat
from math import prod

def lattice(A,seconds=8,hull=None,selected=None):
    from scipy.optimize import milp,Bounds,LinearConstraint
    import numpy as np
    supp=tuple(sorted(set(A)-{0}));pr,eq,ineq,congr=table(supp,hull is None)
    p=list(pr); n=len(p)
    # M rows generate all possible increments of vector x.
    M=fmpz_mat([[int(i==j) for j in range(n)] for i in range(n)])
    x=fmpz_mat(1,n,[0]*n)
    fixed=[]; signs=[]
    target=lambda w,u: A[w]*A[u] if w!=u else comb(A[w],2)
    for w,u in combinations_with_replacement(supp,2):
        co={v:tr.count(w)*(tr.count(u)-(w==u))//(1+(w==u)) for v,tr in pr.items()}
        fixed.append((co,target(w,u),0))
    extra=[]
    if hull is not None:
        for w in supp:
            extra.append((raw_split(w,w,0,75,supp),True,512*hull.get(w,0)))
    if selected is not None:
        eq=[e for e in eq if e[0] not in [raw_split(w,w,1,75,supp) for w in supp]]
        for w in supp:
            extra.append((raw_split(w,w,1,75,supp),True,512*selected.get(w,0)))
    for row,iseq,rhs in eq+extra+ineq:
        rhs-=sum(v*A[int(k[1:])] for k,v in row.items() if k[0]=='A')
        dic={k:v for k,v in row.items() if k in pr}
        if iseq:fixed.append((dic,rhs,0))
        else: signs.append((dic,rhs))
    if sum(K(75,3,w)*v for w,v in A.items())==0:
        for w in supp:
            for i in (0,2):
                dic=raw_split(w,i,3-i,75,supp)
                rhs=-A[w]*dic.pop(aname(w))
                fixed.append((dic,rhs,0))
    for row,m in congr:
        rhs=-sum(v*A[int(k[1:])] for k,v in row.items() if k[0]=='A')
        fixed.append((row,rhs,m))
    def center(M,x):
        if not M.nrows():return x
        y=(M*M.transpose()).solve(M*x.transpose())
        delta=[(2*int(v.p)+int(v.q))//(2*int(v.q)) for v in y.entries()]
        return x-fmpz_mat(1,len(delta),delta)*M
    for t,(row,b,m) in enumerate(fixed):
        a=fmpz_mat(n,1,[row.get(v,0) for v in p])
        rhs=b-int((x*a)[0,0])
        if m:rhs%=m
        if not M.nrows():
            if rhs:return {'status':'NO_INTEGER_EQUALITY_SOLUTION'}
            continue
        g=M*a
        if m:g=fmpz_mat(g.nrows(),1,[int(z)%m for z in g.entries()])
        if g.is_zero():
            if rhs:return {'status':'NO_INTEGER_EQUALITY_SOLUTION'}
            continue
        H,T=g.hnf(transform=True)
        u=int(H[0,0]);f=gcd(u,m)
        if rhs%f:return {'status':'NO_INTEGER_EQUALITY_SOLUTION'}
        if m and f==m:continue
        L=T*M; d=L.nrows()
        step=rhs//u if not m else rhs//f*pow(u//f,-1,m//f)%(m//f)
        x=x+step*fmpz_mat(1,n,[L[0,i] for i in range(n)])
        if m:
            for j in range(n):L[0,j]*=m//f
            M=L
        else:M=fmpz_mat(d-1,n,[L[i,j] for i in range(1,d) for j in range(n)])
        if M.nrows() and (t%4==0 or max(abs(int(v)).bit_length() for v in M.entries())>45):
            M=M.lll(delta=.77);x=center(M,x)
    M=M.lll();x=center(M,x);dim=M.nrows()
    for i,v in enumerate(p):signs.append(({v:1},0))
    if dim:
        C=[];rhs=[]
        for row,b in signs:
            a=fmpz_mat(n,1,[row.get(v,0) for v in p]);v=b-int((x*a)[0,0]);rr=[int(v) for v in (M*a).entries()]
            scale=max(1,*map(abs,rr))
            C.append([v/scale for v in rr]);rhs.append(v/scale)
        res=milp(np.zeros(dim),integrality=np.ones(dim),bounds=Bounds(-np.inf,np.inf),
                 constraints=LinearConstraint(C,rhs,np.inf),options={'time_limit':seconds})
        if res.x is None:return {'status':str(res.message),'dimension':dim}
        x+=fmpz_mat(1,dim,[round(z) for z in res.x])*M
    vals={k:int(x[0,j]) for j,k in enumerate(p) if x[0,j]}
    vals.update({aname(w):A[w] for w in supp})
    chk=check_plane_witness(vals,integral=True,exact_pairs=True)
    return dict(status='EXACT_INTEGER_FEASIBLE',dimension=dim,values=vals,check=chk)

if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--skip',type=int,default=0)
    args=ap.parse_args();out=[]
    for i,rec in enumerate(json.loads((ROOT/'gate8a_integral_b3zero.json').read_text())):
        if i<args.skip:continue
        A={int(k):v for k,v in rec['A'].items()}
        q=lattice(A);q['i']=i;out.append(q)
        print(i,q['status'],flush=True)
        (ROOT/'gate8a_integral_lattice.json').write_text(json.dumps(out))
        if 'values'in q:break


