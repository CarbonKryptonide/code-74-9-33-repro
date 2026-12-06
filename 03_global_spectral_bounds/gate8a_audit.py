"""Independent verification of the delivered proof records, without an LP engine."""
from collections import Counter,defaultdict
from fractions import Fraction as Q
from functools import cache
from itertools import combinations_with_replacement
from math import comb,ceil,floor
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import json

import gate8a_global_joint as g
import gate8a_planes as p
import gate8a_cosets as c
import gate8a_lp as lp

def formula_check():
    """Independent binomial coefficients, explicit mark slots and companions."""
    @cache
    def K(n,i,a):
        return sum((-1)**b*comb(a,b)*comb(n-a,i-b) for b in range(max(0,i-(n-a)),min(i,a)+1))
    lengths={75,*g.W,*(75-w for w in g.W)}
    for n in lengths:
        for i in range(n+1):
            assert all(v==K(n,i,a) for a,v in enumerate(p.kt(n)[i]))
    triples=[tr for tr in combinations_with_replacement(g.W,3) if p.triple_ok(75,tr)]
    for tr in triples:
        a,b,d=tr
        assert min(75-(a+b+d)//2,(a+b-d)//2,(a+d-b)//2,(b+d-a)//2)>=0
    for w in g.W:
        slots=defaultdict(list)
        for tr in triples:
            for s,wt in enumerate(tr):
                if wt!=w:continue
                for t,v in enumerate(tr):
                    if t==s:continue
                    a=(w+v-tr[3-s-t])//2
                    slots[p.P(tr)].append((a,v-a))
        for i,j in {(0,1),(0,2),(1,1),(2,0),(w,0),(w,1),(0,3),(2,1),*p.split_indices(w)}:
            ki,kj=p.kt(w)[i],p.kt(75-w)[j]
            raw=p.raw_split(w,i,j)
            assert raw.get(p.A(w),0)==(ki[0]+ki[w])*kj[0]
            assert all(raw.get(key,0)==sum(ki[a]*kj[b] for a,b in marks) for key,marks in slots.items())
    return len(triples)

def verify_integral(data):
    import gate8a_integral_verify as iv
    return iv.verify_catalog(data)

def checkgroup(arg):
    ht,runs,extra=arg
    fixed={r[0]:r for r in g.loadrows(ht,'free')+g.splits()}
    stored={}
    def check(rec,extra_rows=(),direct=False):
        name=rec['case']; obj=g.extrema_obj(name)
        rows=fixed.copy()
        rows.update((r[0],r) for r in extra_rows)
        if name.startswith('h1'):
            from gate8a_discrete import hullrows
            rows.update((r[0],r) for r in hullrows(ht[2]))
        rows.update((r[0],r) for r in g.extra(name.removeprefix('h1')))
        if rec['status']=='LP_INFEASIBLE':
            assert 'dual' in rec and 'primal' not in rec
            lp.validate((rows[k] for k in rec['dual']['num']),rec)
            return
        assert rec['status']=='LP_FEASIBLE' and 'primal' in rec
        if obj:assert 'dual' in rec
        enc=rec['primal'];x={k:int(v) for k,v in enc['num'].items()};den=int(enc['den'])
        # Multiply a sparse witness into the exact row columns. This also
        # checks inferred zero rows, since all unlisted entries are zero.
        kind=(bool(extra_rows) or name.startswith('h1'))
        if kind not in stored:
            common=fixed.copy()
            if kind:
                from gate8a_discrete import hullrows
                common.update((r[0],r) for r in hullrows(ht[2]))
            col=defaultdict(list)
            meta=[]
            for i,(n,d,s,b) in enumerate(common.values()):
                meta.append((s,b,n))
                for k,v in d.items():col[k].append((i,v))
            stored[kind]=(col,meta)
        col,meta=stored[kind]
        assert den>0 and all(v>0 and k in col for k,v in x.items())
        tally=[0]*len(meta)
        for k,v in x.items():
            for i,u in col[k]:
                tally[i]+=u*v
        for value,(s,b,n) in zip(tally,meta):
            assert value==b*den if s=='eq' else value>=b*den,(ht,name,n)
        # Optional constraints and exact optimality proof.
        small=g.extra(name.removeprefix('h1'))+list(extra_rows)
        if 'dual' in rec:small.extend(rows[k] for k in rec['dual']['num'])
        lp.validate(small,rec,obj)
        got={'A34':str(Q(x['A34'],den)),'B3':str(Q(den*p.kt(75)[3][0]+sum(p.kt(75)[3][w]*x.get(p.A(w),0) for w in g.W),512*den)),'w_max':max(w for w in g.W if x.get(p.A(w),0))}
        assert got==rec['metrics'],(ht,name,got,rec['metrics'])
        if direct:
            val=lp.decode(enc)
            assert p.check_plane_witness(val)['B3']==got['B3']
            links=c.verify(*ht,val)
            for w in g.W:
                for j in (0,1):
                    assert sum(u*val.get(k,0) for k,u in p.marked_syndrome_row(w,j).items())==512*links[w][j]
    for rec in runs:
        check(rec,direct=rec['case']=='free')
    for rec in extra:
        from gate8a_discrete import hullrows,check_mark
        check(rec,hullrows(ht[2]))
        if rec['case']=='free' and 'primal' in rec:check_mark(lp.decode(rec['primal']),ht[2])
    return len(runs)+len(extra)

def coverage(data):
    from gate8a_envelope import W
    gs=set(c.genera())
    grouped=defaultdict(dict)
    for r in data['runs']:
        ht=tuple(r['genus'])
        assert ht in gs and r['case'] not in grouped[ht]
        grouped[ht][r['case']]=r
    assert set(grouped)==gs and len(gs)==180
    for ht,rows in grouped.items():
        for case in ('free','a34min','a34max','b3max','b3zero'):
            assert case in rows
        if rows['free']['status']=='LP_INFEASIBLE':continue
        top=floor(Q(rows['b3max']['metrics']['B3']))
        lo=ceil(Q(rows['b3min']['metrics']['B3'])) if 'metrics' in rows.get('b3min',{}) else 0
        assert all('exactb'+str(b) in rows for b in range(lo,top+1)),ht
    for e in data['envelope']:
        if not e.get('integer_B3_with_rational_witness'):continue
        ht=tuple(e['genus']);rr=grouped[ht];pre='h1' if ht[0]==1 else ''
        if pre:
            bot=ceil(Q(e['unconditioned_B3_bounds'][0]));top=floor(Q(e['unconditioned_B3_bounds'][1]))
            assert all(pre+'exactb'+str(b) in rr for b in range(bot,top+1)),ht
        lo,hi=e['wmax_bounds']
        assert 'primal' in rr[pre+'maxwt'+str(lo)] and (lo==34 or rr[pre+'maxwt'+str(lo-2)]['status']=='LP_INFEASIBLE'),ht
        assert 'primal' in rr[pre+'haswt'+str(hi)] and all(rr[pre+'haswt'+str(w)]['status']=='LP_INFEASIBLE' for w in W if w>hi),ht
    return grouped

def verify(file):
    from gate8a_fixed import verify as check_fixed
    from gate8a_fixedjoint import model
    from gate8a_control import control
    from gate8a_lattice_verify import verify_complete
    d=json.loads(Path(file).read_text(encoding='utf8'))
    assert formula_check()==d['plane_classes']
    assert json.loads(json.dumps(control()))==d['positive_controls']
    check_fixed(d['fixed']['a17_min']['gate7_spectrum_certificate'])
    for name,r in d['fixed'].items():
        lp.validate(model(name),r['joint_lp'])
    cat=d['integer_witnesses']
    verify_integral(cat)
    from gate8a_top import verify as verify_top
    from gate8a_branch import verify_one
    verify_top(d['integer_upper_endpoint'])
    for rec in d['integer_branch']:verify_one(rec)
    import gate8a_integral_verify as iv
    for run in d['integer_model_runs']:
        if run['status']=='SAT':iv.verify_record(run['witness'])
        else:assert run['status']=='UNKNOWN' and not run['pinned']
    assert verify_complete(d['cap_witness'])==d['cap_witness']['verification']
    groups=coverage(d)
    from gate8a_report import envelope
    assert d['envelope']==envelope(d['runs'],d['hull_mark'],d['integer_witnesses'],d['integer_branch'])
    byh=defaultdict(list)
    for rec in d['hull_mark']:byh[tuple(rec['genus'])].append(rec)
    inp=[(ht,list(rows.values()),byh[ht]) for ht,rows in groups.items()]
    with ProcessPoolExecutor(max_workers=6) as ex:count=sum(ex.map(checkgroup,inp))
    print(f'Exact replay passed for {count} LP decisions, {len(cat)} integral joint witnesses, {len(d["integer_branch"])} integer exclusions, two fixed spectra and four real codes.')


