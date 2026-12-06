"""Orbit projection of the continuous Gram-coset system for Gate 8A.

All masses are PER representative label, not totals across its orbit. The
orbits are {0}, nonzero singular and nonsingular vectors of O(q), or {0}
and all nonzero vectors of Sp if q is nonzero on the radical. Equalizing
variables within each orbit is lossless for the continuous symmetric system
by averaging. It is not a normalization for integer feasibility.
"""
from collections import Counter
from functools import lru_cache
from fractions import Fraction
from math import comb

W = tuple(range(34, 71, 2))


def griesmer(dim, d):
    return sum((d + (1 << k) - 1) >> k for k in range(dim))


def tmax(h):
    return min(2 ** (9 - h) - 1, 75 - griesmer(h, 36))


def genera():
    for h in (1, 3, 5, 7):
        s = 1 << ((9 + h) // 2)
        for g0 in (0, s, -s):
            for t in range(tmax(h) + 1):
                yield h, g0, t


def symp(x, y, r):
    return sum((((x >> i) & 1) * ((y >> (i+1)) & 1)
                + ((x >> (i+1)) & 1) * ((y >> i) & 1))
               for i in range(0, r, 2)) % 2


def q(x, r, negative):
    return (sum((x >> i) & (x >> (i+1)) & 1 for i in range(0, r, 2))
            + int(negative)*((x & 1) + ((x >> 1) & 1))) % 2


def label(x, r, g0):
    if not x:
        return 'H'
    if not g0:
        return 'M'
    return 'N' if q(x, r, g0 < 0) else 'S'


@lru_cache(None)
def structure(h, g0):
    r = 9-h
    groups = {}
    for x in range(1 << r):
        groups.setdefault(label(x, r, g0), []).append(x)
    S = {(a,b): sum((-1)**symp(xs[0],y,r) for y in ys)
         for a,xs in groups.items() for b,ys in groups.items()}
    return groups, S


@lru_cache(None)
def K(n,j,w):
    return sum((-1)**k * comb(w,k) * comb(n-w,j-k)
               for k in range(max(0,j-n+w),min(j,w)+1))


def hull_ok(h,g0,t,w):
    n = 75-t
    if w < 36 or w > n or (g0 and w%4):
        return False
    if h == 1:
        return w == n and (w%4 == (0 if g0 else 2))
    # A second hull word supported inside this one is impossible: its
    # complementary word would have weight <36. The residual has rank h-1.
    # Each intersection within this self-orthogonal subcode has even size.
    d = 36 - w//2
    return n-w >= griesmer(h-1, d + d%2)


def keys(h,g0,t):
    groups, _ = structure(h,g0)
    return {(a,w): 'X'+a+str(w) for a in groups for w in W
            if ((a != 'H' or hull_ok(h,g0,t,w))
                and (not g0 or (w%4==2) == (a=='N')))}


def rows(h, g0, t, *, links=True):
    """Yield (name, integer coefficients, '=' or '>=', integer RHS)."""
    from gate8a_planes import marked_syndrome_row
    nh = 1 << h
    groups,S = structure(h,g0)
    X = keys(h,g0,t)
    C = {a:'C'+a for a in groups if a!='H'}
    # Y[a,w] is mass on selected cosets per label of orbit a.
    # Gate 6 removes w=34 from the selected component.
    Y = {(a,w):'Y'+a+str(w) for a,w in X if a!='H' and w!=34 and t}
    yield 'C_t', {v:len(groups[a]) for a,v in C.items()}, '=', t
    if t > tmax(h):
        yield 'C_griesmer',{},'>=',t-tmax(h)
    for a in groups:
        row = {v:1 for (b,w),v in X.items() if b==a}
        yield 'C_mass_'+a,row,'=',nh-int(a=='H')
        if not g0:
            yield 'C_half_'+a, {v:1 for (b,w),v in X.items() if b==a and w%4==2},'=',nh//2
        row = {v:75-2*w for (b,w),v in X.items() if b==a}
        row.update({c:-nh*S[a,b] for b,c in C.items()})
        yield 'C_mean_'+a,row,'=',-75*int(a=='H')
        if a=='H':
            continue
        c = C[a]
        yield 'C_cap_'+a,{c:-1},'>=',-1
        if not t:
            continue
        vrow = {v:1 for (b,w),v in Y.items() if b==a}
        vrow[c] = -nh
        yield 'C_sel_mass_'+a,vrow,'=',0
        if not g0:
            vrow={v:2 for (b,w),v in Y.items() if b==a and w%4==2}
            vrow[c]=-nh
            yield 'C_sel_half_'+a,vrow,'=',0
        for (b,w),v in Y.items():
            if b==a:
                yield f'C_sel_bound_{a}{w}',{X[a,w]:1,v:-1},'>=',0
        # In a selected coset B(z,z)=0 contributes +1 to the character
        # sum on the t columns, so its signed sum is in [2-t,t].
        for k,d in [('lo',1),('hi',-1)]:
            vrow={v:d*(75-2*w) for (b,w),v in Y.items() if b==a}
            vrow[c]=-nh*d*(2-t if d==1 else t)
            yield 'C_sel_mean_'+k+a,vrow,'>=',0
        # On the remaining component the signed sum is in [-t,t].
        for d in [1,-1]:
            vrow={v:d*(75-2*w) for (b,w),v in X.items() if b==a}
            vrow.update({v:-d*(75-2*w) for (b,w),v in Y.items() if b==a})
            vrow[c]=-nh*t
            yield f'C_unsel_mean_{a}{d}',vrow,'>=',-nh*t
    for w in W:
        row={'A'+str(w):-1}
        row.update({v:len(groups[a]) for (a,u),v in X.items() if u==w})
        yield f'C_parent_{w}',row,'=',0
        if links:
            for j in (0,1):
                row=dict(marked_syndrome_row(w,j))
                if j==0 and ('H',w) in X:
                    row[X['H',w]]=-512
                if j==1:
                    row.update({v:-512*len(groups[a]) for (a,u),v in Y.items() if u==w})
                yield f'C_plane_{w}_{j}',row,'=',0
    for a in groups:
        # For even parent weights, high degree 75-j is identical to j.
        for j in range(2,38):
            row={v:S[a,b]*K(75,j,w) for (b,w),v in X.items()
                 if S[a,b]*K(75,j,w)}
            const=comb(75,j)
            yield f'C_dual_{a}_{j}',row, '=' if j==2 and a=='H' else '>=',-const
            if j==2 and a!='H':
                yield 'C_pair_cap_'+a,{v:-k for v,k in row.items()},'>=',const-512*37
    # Hull after removal of its exact t zero coordinates. This condition
    # holds for each actual code, also after orbit averaging.
    n = 75-t
    for j in range(2,n//2+1):
        row={v:K(n,j,w) for (a,w),v in X.items() if a=='H'}
        yield f'C_hull_dual_{j}', row, '>=',-comb(n,j)


def verify(h,g0,t,values, *, integral=False):
    """Independent exact direct Fourier transform on *all* labels and all degrees.
    Integral=True asserts integrality of the expanded tables. For LP averaging
    these tables usually have denominators, even when an integer orbit exists.
    Plane links are validated by the caller's independent plane transform.
    """
    val = {k:Fraction(v) for k,v in values.items()}
    r,nh=9-h,1<<h
    assert 0<=t<=tmax(h)
    supp = range(1<<r)
    cnt=Counter(label(z,r,g0) for z in supp)
    c={a:val.get('C'+a,0) if a!='H' else 0 for a in cnt}
    assert sum(c[a]*n for a,n in cnt.items())==t
    assert all(0<=v<=1 for v in c.values())
    if integral: assert all(v in (0,1) for v in c.values())
    spectra,selected={},{}
    for z in supp:
        a=label(z,r,g0)
        sp={w:val.get('X'+a+str(w),0) for w in W}
        sp[0]=int(z==0)
        sel={w:val.get('Y'+a+str(w),0) for w in W}
        assert all(0<=sel[w]<=sp[w] for w in W)
        assert sel[34]==0 and sum(sel.values())==nh*c[a]
        assert sum(sp.values())==nh and (z or sp[34]==0)
        if a=='H':
            assert all(hull_ok(h,g0,t,w) for w in W if sp[w])
        if g0:
            assert all(w//2%2==q(z,r,g0<0) for w,n in sp.items() if n)
        else:
            assert sum(n for w,n in sp.items() if w%4==2)==nh//2
            assert sum(n for w,n in sel.items() if w%4==2)==nh*c[a]/2
        if integral: assert all(int(n)==n for n in sp.values())
        target=sum(((-1)**symp(z,b,r))*c[label(b,r,g0)] for b in supp)
        assert sum((75-2*w)*n for w,n in sp.items())==nh*target
        if z:
            ms=sum((75-2*w)*n for w,n in sel.items())
            assert nh*c[a]*(2-t)<=ms<=nh*c[a]*t
            assert abs(nh*target-ms)<=nh*(1-c[a])*t
        spectra[a],selected[a]=sp,sel
    for w in W:
        assert sum(cnt[a]*sp[w] for a,sp in spectra.items())==val.get('A'+str(w),0)
    # Compute K by polynomial multiplication recurrence, independently of K().
    from math import lcm
    den=lcm(*(Fraction(n).denominator for sp in spectra.values() for n in sp.values()))
    scaled = {a:{w:int(n*den) for w,n in sp.items() if n} for a,sp in spectra.items()}
    def polynomial(n,w):
        co=[1]
        for i in range(n):
            s=1 if i>=w else -1
            co=[(co[j] if j<len(co) else 0)+(s*co[j-1] if j else 0)
                for j in range(len(co)+1)]
        return co
    pol={w:polynomial(75,w) for w in (0,*W)}
    sums={a:[sum(n*pol[w][j] for w,n in sp.items()) for j in range(76)] for a,sp in scaled.items()}
    for b in supp:
        char=Counter()
        for z in supp:
            char[label(z,r,g0)]+=(-1)**symp(z,b,r)
        for j in range(76):
            num=sum(m*sums[a][j] for a,m in char.items())
            assert num>=0
            if integral: assert num%(512*den)==0
            if j==1: assert num==512*den*c[label(b,r,g0)]
            if j==2: assert num<=512*den*37 if b else num==0
    n=75-t
    dual=Counter()
    for w,m in scaled['H'].items():
        for j,k in enumerate(polynomial(n,w)):
            dual[j]+=m*k
    assert all(a>=0 for a in dual.values()) and dual[1]==0
    return {w:(spectra['H'][w],sum(cnt[a]*sel[w] for a,sel in selected.items())) for w in W}
