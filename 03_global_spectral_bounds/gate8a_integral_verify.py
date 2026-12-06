"""Direct integer recheck of the joint witness catalog; uses no optimizer."""
from pathlib import Path
from collections import Counter
from math import comb
import json
from gate8a_planes import check_plane_witness,kt
from gate8a_cosets import label,symp,griesmer,hull_ok
BASE=Path(__file__).resolve().parent

def verify_record(rec):
    h,t,g0=rec['h'],rec['t'],rec['g0'];r=9-h; size=1<<r; nh=1<<h
    cs=set(rec.get('selected',[])); assert len(cs)==t and 0 not in cs and cs<=set(range(size))
    assert h in (1,3,5,7) and (g0==0 or abs(g0)==1<<((9+h)//2))
    sp=[{int(w):m for w,m in row.items()} for row in rec['quotient']]
    assert len(sp)==size
    A=sum((Counter(row) for row in sp),Counter())
    assert A[0]==1 and A[34]>=1
    assert all(w==0 or w in range(34,71,2) for w in A)
    assert all(isinstance(n,int) and n>=0 for row in sp for n in row.values())
    for z,row in enumerate(sp):
        assert sum(row.values())==nh and sum(w*n for w,n in row.items())==nh*(75-sum((-1)**symp(z,b,r) for b in cs))//2
        assert row.get(0,0)==int(z==0)
        assert not(z in cs and row.get(34,0))
        if g0: assert all((w%4==2)==(label(z,r,g0)=='N') for w,n in row.items() if n)
        else: assert sum(n for w,n in row.items() if w%4==2)==nh//2
    assert all(hull_ok(h,g0,t,w) for w,n in sp[0].items() if w and n)
    K=kt(75)
    raw=[[sum(K[j][w]*n for w,n in row.items()) for j in range(76)] for row in sp]
    for b in range(size):
        signs=[(-1)**symp(z,b,r) for z in range(size)]
        for j in range(76):
            num=sum(row[j]*s for row,s in zip(raw,signs))
            assert num>=0 and num%512==0
            if j==1:assert num==512*(b in cs)
            if j==2:assert (num<=512*37 if b else num==0)
    assert all((z:=sum(kt(75-t)[j][w]*v for w,v in sp[0].items()))>=0 and z%nh==0 for j in range(76-t))
    values={'A'+str(w):v for w,v in A.items() if w}
    hull=Counter({w:2*n for w,n in A.items() if w}); col=Counter({w:2*n*(75-w) for w,n in A.items() if w})
    for i,j,k,n in rec['planes']:
        assert isinstance(n,int) and n>0
        tr=[i,j,k];key='P'+'_'.join(map(str,tr));assert key not in values
        values[key]=n
        for x,w in enumerate(tr):
            u,v=tr[(x+1)%3],tr[(x+2)%3];a=(w+u-v)//2; b=u-a
            hull[w]+=n*2*(-1)**a
            col[w]+=n*2*(-1)**a*(75-w-2*b)
    assert all(x==512*sp[0].get(w,0) for w,x in hull.items()) and all(x==512*sum(sp[b].get(w,0) for b in cs) for w,x in col.items())
    chk=check_plane_witness(values,integral=True,exact_pairs=True)
    assert (h,t,g0,int(chk['B3']),int(chk['A34']),chk['w_max'])==tuple(rec['stratum'])
    return chk

def verify_catalog(records=None):
    if records is None:records=json.loads((BASE/'gate8a_integral_catalog.json').read_text())
    return [verify_record(r) for r in records]

def pack(h,g0,sp,vals,cs=()):
    A=sum((Counter({int(k):v for k,v in row.items()}) for row in sp),Counter())
    b3=sum(kt(75)[3][w]*v for w,v in A.items())//512
    q={'h':h,'g0':g0,'t':len(cs),'selected':list(cs),'stratum':[h,len(cs),g0,b3,A[34],max(A)],'quotient':sp,
       'planes':[[*map(int,k[1:].split('_')),v] for k,v in vals.items() if k[0]=='P' and v]}
    return q

def compile_catalog():
    load=lambda f:json.loads((BASE/f).read_text())
    out=[]
    for d in load('gate8a_integral_anisotropic_sweep.json'):
        if 'values' not in d: continue
        sp=[{k:v for k,v in d['A'].items() if int(k)%4==0}]+[d['N']]*3
        out.append(pack(7,-256,sp,d['values']))
    for d in load('gate8a_integral_other_witnesses.json'):
        h,g=d['h'],d['g0']
        sp=[d['orbits'][label(z,9-h,g)] for z in range(1<<(9-h))]
        out.append(pack(h,g,sp,d['values']))
    az=load('gate8a_integral_b3zero.json')
    for d in load('gate8a_integral_lattice.json'):
        if 'values' in d:out.append(pack(7,-256,az[d['i']]['quotient'],d['values']))
    # Retain the separately solved Gate 7 anisotropic fixed spectrum.
    from gate8a_fixed import planes
    d=load('gate8a_integral_fixed_cosets.json')
    A={int(k):v for k,v in d['A'].items()}
    T=planes(A)[1];vals={'P'+'_'.join(map(str,T[j])):int(v) for j,v in load('gate8a_lattice_witness.json')['P']}
    out.append(pack(7,-256,d['quotient'],vals))
    for d in load('gate8a_integral_t1_witnesses.json'):
        out.append(pack(d['h'],d['g0'],d['quotient'],d['values'],[d['anchor']]))
    unique={tuple(d['stratum']):d for d in out}
    records=sorted(unique.values(),key=lambda d:d['stratum'])
    verify_catalog(records)
    (BASE/'gate8a_integral_catalog.json').write_text(json.dumps(records,separators=(',',':'))+'\n')
    return records
if __name__=='__main__':
    import sys
    if '--compile' in sys.argv:compile_catalog()
    else:print('verified',len(verify_catalog()),'integral joint witnesses')

