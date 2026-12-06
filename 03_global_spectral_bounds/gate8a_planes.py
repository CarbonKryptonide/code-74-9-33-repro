"""Exact plane incidences, aggregate split transforms and circuit incidences for Gate 8A.

Rows use sum(coeff[x]*x) == rhs ('eq') or >= rhs ('ge'), x >= 0.
No Gate 1--7 module is imported. All reported proof rows use Python integers.
"""
from collections import Counter
from functools import lru_cache
from itertools import combinations_with_replacement
from math import comb, gcd, lcm
from fractions import Fraction

N, DIM = 75, 9
WEIGHTS = tuple(range(34, 71, 2))


@lru_cache(None)
def kt(n):
    """K[i][a] from the coefficients of (1-X)^a(1+X)^(n-a)."""
    cols = []
    for a in range(n+1):
        col = [1]
        for i in range(n):
            col.append(((n-2*a)*col[i]-(n-i+1)*(col[i-1] if i else 0))//(i+1))
        cols.append(col)
    return tuple(zip(*cols))


def A(w):
    return f'A{w}'


def P(tr):
    return 'P'+'_'.join(map(str,tr))


def triple_ok(n, tr):
    i,j,k = tr
    both = i+j-k
    if both < 0 or both % 2:
        return False
    s = (i+j+k)//2
    # These four nonnegative counts explicitly realize a binary 2-space.
    cells = (n-s, both//2, i-both//2, j-both//2)
    if min(cells)<0:
        return False
    # Griesmer on the support; Plotkin via the three nonzero weights.
    assert s >= i+(i+1)//2 and 3*i <= 2*s and sum(cells)==n
    return True


@lru_cache(None)
def terms(n=N, weights=WEIGHTS):
    """Rows per mark (plane variable, number of marks, a<=w/2, b).
    For each marked slot the two companions have inside sizes a and w-a.
    """
    ret = {w:[] for w in weights}
    for tr in combinations_with_replacement(weights,3):
        if not triple_ok(n,tr):
            continue
        for w,m in Counter(tr).items():
            rest=list(tr)
            rest.remove(w)
            u,v=rest
            a=(w+u-v)//2
            b=u-a
            ret[w].append((P(tr),m,a,b))
    return ret


def raw_split(w,i,j,n=N,weights=WEIGHTS):
    """Numerator of the split MacWilliams coefficient, unnormalized."""
    if i%2:
        return {}
    ki,kj=kt(w)[i],kt(n-w)[j]
    ret={A(w):2*ki[0]*kj[0]}
    for p,m,a,b in terms(n,weights)[w]:
        c=2*m*ki[a]*kj[b]
        if c:
            ret[p]=c
    return ret


def marked_syndrome_row(w,d):
    return raw_split(w,w,d)


def row(name, c, sense='eq', rhs=0):
    c={v:x for v,x in c.items() if x}
    g=gcd(*c.values(),rhs) or 1
    return name, {v:x//g for v,x in c.items()}, sense, rhs//g


def base_rows():
    yield row('dimension',{A(w):1 for w in WEIGHTS},rhs=511)
    yield row('minimum',{A(34):1},'ge',1)
    k=kt(N)
    for j in range(1,N//2+1):
        rhs=-k[j][0]
        c={A(w):k[j][w] for w in WEIGHTS}
        # K_(N-j)(w)=K_j(w) for even w; normalization and nonnegativity
        # imply a row whenever C(N,j)+511 min_w K_j(w) >=0.
        if j>2 and 511*min(c.values())>=rhs:
            continue
        yield row(f'global.{j}',c,'eq' if j in (1,2) else 'ge',rhs)
    for w,planes in terms().items():
        c={p:m for p,m,a,b in planes}
        c[A(w)]=-255
        yield row(f'incidence.{w}',c)
        for i,j in ((0,1),(0,2),(2,0)):
            yield row(f'projective.{w}.{i}.{j}',raw_split(w,i,j))
        # (1,1) and (1,0) identically vanish, by companion pairing.
    for j in (0,1):
        yield row(f'gate6.34.34.{j}',raw_split(34,34,j))
        # Their respective complements (0,41), (0,40) are equal since C is even.
    for b0 in (17,18):
        c={p:m for p,m,a,b in terms()[34] if b==b0}
        c[A(34)]=-1
        yield row(f'residual.{b0}',c,'ge')
    # A zero-sum k-subset, 3<=k<=5, has rank k-1. A proper dependency
    # would partition it into two zero-sum sets each of size >=3.
    for degree in (3,4,5):
        for i in range(0,degree+1,2):
            factor=(1<<(DIM-degree+1))*comb(degree,i)-int(i==0)
            c=Counter()
            for w in WEIGHTS:
                c.update(raw_split(w,i,degree-i))
                c[A(w)]-=factor*k[degree][w]
            yield row(f'circuit.{degree}.{i}',c,rhs=factor*k[degree][0])


def split_indices(w):
    """Only representatives; complement flips (i,j) to (w-i,N-w-j)."""
    for i in range(0,w//2+1,2):
        for j in range((N-w)//2+1 if 2*i==w else N-w+1):
            if i+j in (1,2) or (w==34 and i==0 and j in (40,41)):
                continue
            yield i,j


def split_rows():
    """All nonredundant-by-termwise-sign rows; no numerical threshold."""
    for w,planes in terms().items():
        for i,j in split_indices(w):
            ki,kj=kt(w)[i],kt(N-w)[j]
            # With sum m P = 255 A, add the constant per marked slot.
            if all(ki[0]*kj[0]+255*ki[a]*kj[b]>=0 for _,_,a,b in planes):
                continue
            yield row(f'split.{w}.{i}.{j}',raw_split(w,i,j),'ge')


def separated_rows(values):
    """Margins use native arithmetic (pass Fractions for exact separation)."""
    for r in split_rows():
        if sum(v*values.get(x,0) for x,v in r[1].items())<0:
            yield r


def fractions_to_counts(values):
    vals={x:Fraction(v) for x,v in values.items() if v and x.startswith(('A','P'))}
    den=lcm(*(f.denominator for f in vals.values()))
    return den, {x:int(v*den) for x,v in vals.items()}


def check_plane_witness(values, *, integral=False, exact_pairs=False):
    """Direct, all indices, independent split transform from ordered slots.

    Returns findings for rational plane table. Raises on a failed required row.
    exact_pairs=True enforces the nonlinear pair identities and marked dual
    marginals. integral=True also tests P, A and every split/global dual entry.
    """
    d,vals=fractions_to_counts(values)
    a={w:vals.get(A(w),0) for w in WEIGHTS}
    trlist=[]
    for x,v in vals.items():
        if x.startswith('P'):
            tr=tuple(map(int,x[1:].split('_')))
            assert len(tr)==3 and tuple(sorted(tr))==tr and set(tr)<=set(WEIGHTS)
            assert triple_ok(N,tr)
            trlist.append((tr,v))
    assert all(v>=0 for v in vals.values()) and a[34]>=d and sum(a.values())==511*d
    if integral:
        assert d==1
    dual=[sum(kt(N)[j][w]*v for w,v in a.items())+kt(N)[j][0]*d for j in range(N+1)]
    assert min(dual)>=0 and dual[1]==dual[2]==0
    if integral:
        assert all(v%512==0 for v in dual)
    pair=Counter()
    h={w:Counter({(0,0):a[w],(w,0):a[w]}) for w in WEIGHTS}
    for tr,count in trlist:
        for s,w in enumerate(tr):
            for t,u in enumerate(tr):
                if s==t:
                    continue
                if s<t:
                    pair[tuple(sorted((w,u)))]+=count
                a0=(w+u-tr[3-s-t])//2
                h[w][a0,u-a0]+=count
    if exact_pairs:
        for u,v in combinations_with_replacement(WEIGHTS,2):
            assert pair[u,v]*d*(1+(u==v))==a[u]*(a[v]-d*int(u==v))
    for b in (17,18):
        assert sum(c for (i,j),c in h[34].items() if j==b)>=2*a[34]
    marg=[0]*(N+1)
    circuits=Counter()
    baddiv=0
    entries=0
    for w in WEIGHTS:
        assert sum(h[w].values())==512*a[w]
        kx,ky=kt(w),kt(N-w)
        diag=[0]*(N+1)
        for i in range(w+1):
            interm=Counter()
            for (x,y),c in h[w].items():
                interm[y]+=c*kx[i][x]
            for j in range(N-w+1):
                value=sum(c*ky[j][y] for y,c in interm.items())
                assert value>=0 and (i+j not in (1,2) or value==0)
                if w==34 and (i,j) in ((34,0),(34,1),(0,41),(0,40)):
                    assert value==0
                if integral:
                    assert value%512==0
                baddiv+=int(value%(512*d)!=0)
                entries+=1
                diag[i+j]+=value
                marg[i+j]+=value
                if i+j in (3,4,5):
                    circuits[i+j,i]+=value
        if exact_pairs:
            assert all(v*d==a[w]*u for v,u in zip(diag,dual))
    assert all(m==511*v for m,v in zip(marg,dual))
    for k in (3,4,5):
        for i in range(0,k+1,2):
            assert circuits[k,i]==((1<<(DIM-k+1))*comb(k,i)-int(i==0))*dual[k]
    return dict(split_rows_checked=entries,nonintegral_split_entries=baddiv,
                A34=str(Fraction(a[34],d)),B3=str(Fraction(dual[3],512*d)),
                w_max=max(w for w,v in a.items() if v))


def fractions_rows_satisfied(rows, values):
    for name,coeff,sense,rhs in rows:
        lhs=sum(v*values.get(x,0) for x,v in coeff.items())
        assert lhs==rhs if sense=='eq' else lhs>=rhs, (name,lhs,rhs)
