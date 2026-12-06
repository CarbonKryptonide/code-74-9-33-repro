"""Independent small-code controls for the full marked and quotient transforms."""
from collections import Counter
from functools import reduce
from itertools import combinations
from math import comb
from operator import xor

import gate8a_planes as planes


def make_control(columns):
    n, dim = len(columns), max(columns).bit_length()
    size=1<<dim
    assert len(set(columns))==n and 0 not in columns and reduce(xor,columns)==0
    words=[sum(((x&p).bit_count()%2)<<s for s,p in enumerate(columns))
           for x in range(size)]
    wt=[x.bit_count() for x in words]
    counts=Counter(wt)
    weights=tuple(sorted(set(wt)-{0}))
    assert len(set(words))==size and all(w%2==0 for w in wt)
    d=min(weights)
    L=[reduce(xor,(p for i,p in enumerate(columns) if c>>i&1),0) for c in words]
    H=[x for x in range(size) if L[x]==0]
    h=len(H).bit_length()-1
    U=set(L)
    assert U=={p for p in range(size) if not any((p&x).bit_count()%2 for x in H)}
    points=set(columns)&U
    t=len(points)
    g0=sum((-1)**(w//2) for w in wt)
    g1=sum((-1)**(w//2)*(n-2*w) for w in wt)
    assert g0 in (0,1<<((dim+h)//2),-(1<<((dim+h)//2)))
    assert min(wt[x] for x in H if x)>=d+2
    assert t<=min(len(U)-1,n-sum((d+2+(1<<i)-1)//(1<<i) for i in range(h)))
    quotient={p:Counter(wt[x] for x,y in enumerate(L) if y==p) for p in U}
    rep={p:L.index(p) for p in U}
    for p,r in quotient.items():
        assert sum(r.values())==1<<h
        if p==0 or p in points:
            assert r[d]==0
        if g0:
            assert all((w-wt[rep[p]])%4==0 for w in r)
        else:
            assert sum(v for w,v in r.items() if w%4)==1<<(h-1)
        assert sum((n-2*w)*v for w,v in r.items())==(1<<h)*sum(
            (-1)**((rep[p]&s).bit_count()%2) for s in points)
    if g0:
        minus=sum(wt[rep[s]]%4==2 for s in points)
        assert g1==g0*(t-2*minus)
        if d%4==2:
            assert counts[d]<=(size-g0)//2-(1<<h)*minus
    fw=[sum((-1)**((wt[x]//2)+((s&x).bit_count()%2)) for x in range(size)) for s in range(size)]
    assert g1==sum(fw[s] for s in columns)
    if not g0:
        assert all(v==0 or abs(v)==(1<<((dim+h)//2)) for v in fw)
        assert set(i for i,v in enumerate(fw) if v)=={i for i in range(size) if all(
            (i&x).bit_count()%2==(wt[x]//2)%2 for x in H)}

    # Check the orbit-projected selected and unselected coset mass/mean
    # inequalities, including the contribution of the selected label itself.
    orbits={}
    for p in U:
        tag='H' if not p else ('M' if not g0 else wt[rep[p]]//2%2)
        orbits.setdefault(tag,[]).append(p)
    for tag,group in orbits.items():
        if tag=='H':
            continue
        for selected in (True,False):
            subset=[p for p in group if (p in points)==selected]
            mass=sum(quotient[p][w] for p in subset for w in weights)
            assert mass==len(subset)*(1<<h)
            if selected:
                assert sum(quotient[p][d] for p in subset)==0
            if not g0:
                assert sum(quotient[p][w] for p in subset for w in weights if w%4==2)==mass//2
            signed=sum((n-2*w)*quotient[p][w] for p in subset for w in weights)
            assert mass*((2-t) if selected else -t)<=signed<=mass*t
    # All hull words are self-orthogonal. In the range w<2(d+2) the
    # restriction to their complement has a one-dimensional kernel.
    for x in H:
        if not x:
            continue
        w=wt[x]
        if h==1:
            assert w==n-t
        elif w<2*(d+2):
            residual=[(words[v]&~words[x]).bit_count() for v in H]
            assert residual.count(0)==2 and all(a%2==0 for a in residual)
            mind=max(0,d+2-w//2)
            mind+=mind%2
            assert min(a for a in residual if a)>=mind
            assert n-t-w>=sum((mind+(1<<i)-1)//(1<<i) for i in range(h-1))

    # Walk every coordinate subset once; no MacWilliams formula is used here.
    sy_counts=[Counter() for _ in range(size)]
    dual=[]
    syn=0
    for a in range(1<<n):
        if a:
            syn ^= columns[(a & -a).bit_length()-1]
        mask=a^(a>>1)
        sy_counts[syn][mask.bit_count()]+=1
        if syn==0:
            dual.append(mask)
    assert len(dual)==1<<(n-dim)
    def explicit_k(i,n,a):
        return sum((-1)**s*comb(a,s)*comb(n-a,i-s) for s in range(max(0,i-n+a),min(i,a)+1))
    kn=[[explicit_k(i,n,a) for a in range(n+1)] for i in range(n+1)]
    assert tuple(map(tuple,kn))==planes.kt(n)
    def hull_dual(j):
        return sum(explicit_k(j,n-t,wt[x]) for x in H)
    assert hull_dual(1)==0
    assert all(hull_dual(j)>=0 and hull_dual(j)%(1<<h)==0 for j in range(n-t+1))
    for p in U:
        for j in range(n+1):
            num=sum((-1)**((p&x).bit_count()%2)*kn[j][wt[x]] for x in range(size))
            assert num==size*sy_counts[p][j]
            from_cosets=sum((-1)**((p&rep[q]).bit_count()%2)*v*kn[j][w]
                            for q,r in quotient.items() for w,v in r.items())
            assert num==from_cosets
        assert sy_counts[p][2]<=n//2 and sy_counts[p][1]==int(p in points)

    ptriples=Counter()
    for x,y in combinations(range(1,size),2):
        if y<x^y:
            ptriples[tuple(sorted((wt[x],wt[y],wt[x^y])))]+=1
    vals={planes.A(w):counts[w] for w in weights}
    vals.update({planes.P(tr):v for tr,v in ptriples.items()})
    pairs=Counter()
    for tr,v in ptriples.items():
        assert planes.triple_ok(n,tr)
        for pair in combinations(tr,2):
            pairs[pair]+=v
    for u in weights:
        for w in weights:
            if u<=w:
                assert pairs[u,w]==(counts[u]*counts[w] if u!=w else comb(counts[u],2))
    if h==1:
        # Isolate the distinguished hull mark inside its weight class and
        # check the signed difference by literal dual words.
        u=next(x for x in H if x)
        s=wt[u]
        assert s==n-t
        Tp=Counter()
        for x in range(size):
            if x and x!=u and x<(x^u):
                a=(words[x]&words[u]).bit_count()
                b=wt[x]-a
                assert a%2==b%2==0
                Tp[min(a,s-a),b]+=1
        assert sum(Tp.values())==size//2-1
        for (a,b),v in Tp.items():
            assert ptriples[tuple(sorted((s,a+b,s-a+b)))]>=v
        eps=Counter()
        agg=Counter()
        for y in dual:
            k=y.bit_count()
            for x in range(size):
                if wt[x]!=s:
                    continue
                i=(words[x]&y).bit_count()
                agg[i,k-i]+=1
                if x==u:
                    eps[i,k-i]+=1
        for i in range(s+1):
            for j in range(t+1):
                ra,rb=planes.kt(s)[i],planes.kt(t)[j]
                k=(ra[0]+ra[s])*rb[0]+sum((ra[a]+ra[s-a])*rb[b]*v
                                             for (a,b),v in Tp.items())
                assert agg[i,j]>=eps[i,j] and k==size*eps[i,j]
    circuit=Counter()
    total=0
    for w in weights:
        dsplit=Counter()
        prim=Counter()
        label=Counter()
        for x,c in enumerate(words):
            if wt[x]!=w:
                continue
            lab=L[x]
            label[lab]+=1
            for v in dual:
                i=(v&c).bit_count()
                dsplit[i,v.bit_count()-i]+=1
            for v in words:
                a=(v&c).bit_count()
                prim[a,v.bit_count()-a]+=1
        assert sum(m*vals.get(p,0) for p,m,a,b in planes.terms(n,weights)[w])==(size//2-1)*counts[w]
        for k in range(n+1):
            assert sum(val for (i,j),val in dsplit.items() if i+j==k)==counts[w]*sy_counts[0][k]
        assert dsplit[w,0]==dsplit[0,n-w]==label[0]==quotient[0][w]
        assert dsplit[w,1]==dsplit[0,n-w-1]==sum(quotient[p][w] for p in points)
        for i in range(w+1):
            for j in range(n-w+1):
                target=size*dsplit[i,j]
                raw=planes.raw_split(w,i,j,n,weights)
                assert sum(v*vals.get(s,0) for s,v in raw.items())==target
                lhs=sum(planes.kt(w)[i][a]*planes.kt(n-w)[j][b]*v for (a,b),v in prim.items())
                assert lhs==target
                if i+j in (1,2) or (w==d and (i,j) in ((d,0),(d,1),(0,n-d),(0,n-d-1))):
                    assert target==0
                assert dsplit[i,j]==dsplit[w-i,n-w-j]
                if i%2:
                    assert target==0
                if i+j in (3,4,5):
                    circuit[i+j,i]+=dsplit[i,j]
                total+=1
    for k in (3,4,5):
        for i in range(0,k+1,2):
            assert circuit[k,i]==((1<<(dim-k+1))*comb(k,i)-int(i==0))*sy_counts[0][k]
    return dict(columns=columns,n=n,dimension=dim,d=d,h=h,G0=g0,G1=g1,t=t,
                spectrum=dict(sorted(counts.items())),dual_words=len(dual),
                literal_subsets=1<<n,split_coefficients=total,
                quotient_coefficients=len(U)*(n+1),B3=sy_counts[0][3])


def control():
    # Cover nonzero-radical, both signs of the Gaussian sum and anisotropic rank two.
    return [make_control(columns) for columns in (
        [4,19,30,25,20,8,18,16,9,2,26,1,13,22,5],
        [1,3,4,5,10,11,15,21,26,29,31],
        [2,3,4,5,6,7,8,16,19,21,25,26,28],
        [2,4,7,8,9,10,11,12,13,14,15,16,19,21,22,26,27,28,29,30,31],
    )]


if __name__=='__main__':
    print(control())



