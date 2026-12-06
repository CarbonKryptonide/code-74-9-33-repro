"""Package the certified sweep and render the summary from exact results."""
from collections import defaultdict, Counter
from fractions import Fraction as Q
from math import ceil,floor
from pathlib import Path
import json
from gate8a_global_joint import ROOT,FILE,records,W
from gate8a_cosets import genera
from gate8a_planes import terms
from gate8a_control import control

def runs_of(xs):
    out=[]
    for v in sorted(xs):
        if out and out[-1][1]+1==v:out[-1][1]=v
        else:out.append([v,v])
    return out
def frange(intervals):
    return ', '.join(str(a) if a==b else f'{a}–{b}' for a,b in intervals)
def envelope(data,bonus,integer,branch=()):
    grouped=defaultdict(dict);extra=defaultdict(dict)
    for r in data:grouped[tuple(r['genus'])][r['case']]=r
    for r in bonus:extra[tuple(r['genus'])][r['case']]=r
    env=[]
    for ht in sorted(genera()):
        rows=grouped[ht];ext=extra[ht]
        rec={'genus':list(ht),'base_status':rows['free']['status']}
        env.append(rec)
        if ext:rec['hull_mark_status']=ext['free']['status']
        if 'primal' not in ext.get('free',rows['free']):continue
        prefix='h1' if ext else ''
        active=[int(n[len(prefix+'exactb'):]) for n,r in rows.items() if n.startswith(prefix+'exactb') and 'primal' in r]
        rec['integer_B3_with_rational_witness']=runs_of(active)
        rejections={r['B3'] for r in branch if tuple(r['genus'])==ht}
        rec['B3_excluded_by_integer_branching']=sorted(rejections)
        rec['B3_remaining_after_integer_cuts']=runs_of(set(active)-rejections)
        for value,field,attr in [('a34','A34','A34_bounds'),('b3','B3','unconditioned_B3_bounds')]:
            rec[attr]=[ext.get(value+k,rows[value+k])['metrics'][field] for k in ('min','max')]
        upper=[int(n[len(prefix+'haswt'):]) for n,r in rows.items() if n.startswith(prefix+'haswt') and 'primal' in r]
        lower=[int(n[len(prefix+'maxwt'):]) for n,r in rows.items() if n.startswith(prefix+'maxwt') and 'primal' in r]
        rec['wmax_bounds']=[min(lower or [70]),max(upper)]
        rec['B3_with_integral_witness']=sorted({r['stratum'][3] for r in integer if r['h']==ht[0] and r['g0']==ht[1] and r['t']==ht[2]})
    return env

def package():
    src=records()
    bad=[(r['genus'],r['case'],r.get('detail')) for r in src if r['status']=='UNRESOLVED']
    if bad:raise ValueError(bad)
    def read(n):return json.loads((ROOT/n).read_text())
    hx=read('gate8a_discrete.json')
    assert len(hx)==144
    fixed={}
    for r in read('gate8a_fixed.json'):
        name=r['name']
        fixed[name]={'joint_lp':read('gate8a_fixedjoint_'+name+'.json')}
        if name=='a17_min':fixed[name]['gate7_spectrum_certificate']=r
        else:fixed[name].update(integer_status='EXACT_JOINT_INTEGER_FEASIBLE',integer_catalog_key=[7,0,-256,13,174,54],
                                 initial_direct_cp_sat=read('gate8a_fixed_mip.json'))
    integers=read('gate8a_integral_catalog.json')
    top=read('gate8a_top.json')
    integers.extend(r['witness'] for r in top if 'witness' in r)
    branch={(tuple(r['genus']),r['B3']):r for r in read('gate8a_branch.json')}
    for r in read('gate8a_splitintegrality.json'):
        branch[tuple(r['genus']),r['B3']]=r
    branch=list(branch.values())
    triples={v[0] for rows in terms().values() for v in rows}
    d=dict(format='Gate 8A exact joint enumerator, version 1',
           parameters='genus arrays [h,G0,t]; integral catalog stratum arrays [h,t,G0,B3,A34,w_max].',
           model='Nonnegative rationals for variable spectra. For each integer B3=b impose every w diagonal at k=3 as A_w*b. Pair moments for fixed spectra are exact. A formal integer witness satisfies all pair products, transform integrality and labeled Gram rows.',
           certificate_format='Sparse num/den common denominator. Positive multiplier for >= rows; equality multipliers free. Infeasibility: y*A<=0, y*b>0. Optimality: y*A<=objective and primal attains y*b. All columns nonnegative. Variables omitted from a primal are zero.',
           extrema='A34 and real B3 optimized separately before fixing B3. Minimum maximum weight is a support cap. Maximum maximum weight requires at least one unit at that top weight. Integer B3 slices test each value separately. Other than the integral catalog these are relaxations.',
           plane_classes=len(triples),positive_controls=control(),fixed=fixed,integer_witnesses=integers,
           cap_witness=read('gate8a_lattice_b3zero.json'),integer_upper_endpoint=top,integer_model_runs=read('gate8a_integer_model.json'),integer_branch=branch,hull_mark=hx,runs=src,envelope=envelope(src,hx,integers,branch))
    FILE.write_text(json.dumps(d,ensure_ascii=False,separators=(',',':'))+'\n',encoding='utf8')
    return d

def report(d):
    allenv=d['envelope']
    en=[r for r in allenv if r.get('integer_B3_with_rational_witness')]
    count=sum(sum(b-a+1 for a,b in r['integer_B3_with_rational_witness']) for r in en)
    cap=sum(any(a==0 for a,b in r['integer_B3_with_rational_witness']) for r in en)
    exclusions=sum(len(r['B3_excluded_by_integer_branching']) for r in en)
    nwit=len(d['integer_witnesses'])
    nslices=len({tuple(r['stratum'][:4]) for r in d['integer_witnesses']})
    lower=min(Q(r['A34_bounds'][0]) for r in en)
    upper=max(Q(r['A34_bounds'][1]) for r in en)
    wlo=min(r['wmax_bounds'][0] for r in en);whi=max(r['wmax_bounds'][1] for r in en)
    labels=Counter(r['status'] for r in d['runs']+d['hull_mark'])
    text=f"""# Gate 8A · Coupled plane counts, split duals and Gram cosets

**The binary [74,9,33]₂ existence problem remains open.** The anisotropic genus **(h,G₀,t)=(7,−256,0)** has integral formal witnesses both at **B₃=13**, for the fixed Gate 7 spectrum, and at **B₃=0**, for a different spectrum. The fixed **a17_min** spectrum is impossible even over the rationals. The sweep leaves **{len(en)} of 180** hull/Gram triples and **{count:,}** integer-B₃ slices with exact rational witnesses. **{cap}** of the surviving triples allow B₃=0 in the relaxation. Integer branching excludes **{exclusions}** further slices. **{nwit}** complete integer tables certify **{nslices}** distinct (h,G₀,t,B₃) tuples. The remaining {count-exclusions-nslices:,} rationally feasible slices have unresolved full integer status. The table below gives the exact ranges.

**The specified enumerator constraints are exhausted as a route to a global exclusion.** An integral table survives the exact pair products, all split signs and congruences, and the unsymmetrized Gram-coset checks simultaneously. Deciding code existence requires additional incidence information, for example whether the formal planes fit together into 3-dimensional subcodes of one message space. The integral formal witnesses attain both **B₃=0** and **B₃=84**, the global minimum and maximum of the integer enumerator model.

## The two fixed spectra

| Gate 7 spectrum | h | G₀ | t | B₃ | A₃₄ | Maximum weight | Coupled result |
|---|---:|---:|---:|---:|---:|---:|---|
| a17_min | 5 | 128 | 0 | 0 | 117 | 58 | Exact LP-infeasible, hence integer-infeasible |
| Anisotropic | 7 | −256 | 0 | 13 | 174 | 54 | Exact joint integer witness |

The a17_min certificate already works with the fixed pair totals and split-dual conditions, before the additional Gram links. Its 12 nonzero row multipliers use seven pair totals involving the unique weight-58 word and five split rows at that mark, all with inside dual weight zero and outside weights 1, 2, 3, 13 and 16. The exact contradiction gap is 13364/135359 even with unrounded rational plane bounds. The second spectrum has 75 positive weight-triple classes and 43,435 planes. Its ordinary B₃ is 13 at length 75. Gate 7's value 25 refers to the length-78 extension.

**The integral B₃=0 witness** has parent enumerator

$$1+150z^{{34}}+108z^{{36}}+186z^{{38}}+42z^{{46}}+19z^{{48}}+6z^{{50}}.$$

Its hull contains the zero word, 108 words of weight 36 and 19 of weight 48. Its three remaining cosets each contain 128 words. Its 36 positive plane classes account for all 43,435 planes. Direct integer transforms give nonnegative integral values at every split, all four required weight-34 zeroes, and the exact marked diagonal at every dual weight. Both fixed-spectrum results and the full tables are in the [joint proof data](gate8a_global_joint.json).

## Surviving envelope

The first LP has 75 surviving triples. Isolating the unique nonzero hull word when h=1 additionally eliminates (1,−32,11), (1,32,11) and (1,0,9). Conditioning each integer B₃ value b enforces the exact marked marginal at dual degree three. Across the final table the outer integer bounds are **{ceil(lower)} ≤ A₃₄ ≤ {floor(upper)}** and **{wlo} ≤ maximum weight ≤ {whi}**. The A₃₄ and maximum-weight endpoints are separate projections. The JSON keeps their exact rational bounds, primal evidence and certificates.

| h | G₀ | t | B₃ remaining after LP and certified integer cuts | A₃₄ integer outer bounds | Maximum-weight bounds | B₃ with an exhibited fully integral table |
|---:|---:|---:|---|---:|---:|---|
"""
    for r in en:
        h,gg,t=r['genus']
        a,b=map(Q,r['A34_bounds']);wl,wh=r['wmax_bounds']
        it=', '.join(map(str,r['B3_with_integral_witness'])) or '—'
        text+=f"| {h} | {gg} | {t} | {frange(r['B3_remaining_after_integer_cuts'])} | {ceil(a)}–{floor(b)} | {wl}–{wh} | {it} |\n"
    text+="""
Two integer cuts sharpen the continuous table. At (h,G₀,t,B₃)=(3,64,10,46), branching on the number of selected singular image labels gives two infeasible LPs. At (5,128,4,32), branching on the integral hull count at weight 36 and the parent counts at weights 48 and 56 gives four infeasible LPs. These three counts are themselves aggregate split-dual coefficients B₃₆(36,0), B₄₈(0,0) and B₅₆(0,0). Each leaf has an exact rational Farkas certificate. Adding these two values back gives the rational LP ranges.\n\nThe last column records explicit jointly integral witnesses. A dash leaves integer feasibility undecided. Rational witnesses can have fractional parent, plane or selected-column counts. In the upper maximum-weight test the largest allowed weight must have multiplicity at least one. Each B₃ slice is solved separately, including any gaps in the displayed ranges.

## The sharp integral B₃ endpoints

At h=7, G₀=−256 and t=0, let h_i and n_j count positive hull weights 36+4i and non-hull weights 34+4j. The coset sizes, first and second moments and the ordinary degree-three MacWilliams identity give

$$1011-12B_3=\\sum_i i(i-2)(2i-3)h_i+\\sum_j 2j(j-2)(j-3)n_j.$$

Both summands are nonnegative at every nonnegative integer index. Thus B₃≤84 for an integer table in this genus. Exact continuous upper bounds in the other genera are smaller than 84. An integer table realizes B₃=84 with A₃₄=224 and maximum weight 46; another realizes B₃=83 with A₃₄=223 and maximum weight 46. The variables and enumerators alone therefore permit both ends of the global integer interval. The catalog gives the individually certified intermediate values. [Endpoint calculation](gate8a_top.py)

## Counting identities and the relaxation

Write Q=512 and let T be an unordered triple of nonzero weights. The four coordinate multiplicities of a binary 2-space with weights i≤j≤k are 75−(i+j+k)/2, (i+j−k)/2, (i+k−j)/2, and (j+k−i)/2. Their nonnegativity is exact for that 2-space. Its active length is (i+j+k)/2, at least i+⌈i/2⌉; the three nonzero weights sum to twice that length. This covers the dimension-two Griesmer and Plotkin checks.

Each nonzero message is on 255 lines. Thus Σ_T m_w(T)P_T=255A_w. For a mark in slot s of a plane and a companion in slot u, the inside weight is a=(w_s+w_u−w_v)/2 and the outside weight is b=w_u−a, where v is the third slot. Sum all six ordered slot choices, then add A_w at each of (0,0) and (w,0). This gives the aggregate H_w with total mass 512A_w. Repeated weights retain their slot multiplicities.

**The marked diagonal is exactly A_w B_k for a code.** Multiplying the two Krawtchouk generating polynomials at the same indeterminate gives Σ_{i+j=k} K_i^(w)(a)K_j^(75−w)(b)=K_k^(75)(a+b). Write D_wu for the ordered primary histogram at total companion weight u. For positive u it is the ordered distinct pair incidence from the planes plus δ_wu A_w; D_w0=A_w. The linearized diagonal is therefore Σ_u K_k(u)D_wu/512. Exact pair counts give D_wu=A_w A_u and recover A_w B_k. Summing over all nonzero marks gives 511 B_k; including the zero mark gives 512 B_k. The variable-spectrum model keeps the linear incidence representation. It additionally imposes the exact marked diagonal at k=3 whenever B₃ is fixed. The fixed-spectrum and integer-witness checks enforce every pair product and every diagonal.

All split rows participate in feasibility. Odd inside dual weights vanish by exchanging companions, and simultaneous block complementation preserves counts because the all-ones vector is dual. This includes the (1,1) zero. The implementation either imposes a row, derives it by symmetry, or proves it nonnegative termwise after using the 255-incidence equality. Exact separation adds violated inequalities during the solve. For degrees 3–5 each dual support is a circuit, since a proper dependency would split it into two dependent sets each of size at least three. Thus the sum over nonzero marks at even inside weight i equals (2^(10−k) binom(k,i)−[i=0])B_k.

For an actual mark x, B(w,0) detects Lx=0 and B(w,1) detects Lx in the column set. Alternation puts the matching column outside the support. At **every** weight the aggregate coefficients are equated to the hull mass and selected-coset mass respectively. Gate 6 sets both masses to zero at 34. The coset variables also enforce their sizes and first moments, residue classes modulo 4 (a half/half split when G₀=0), all quotient Fourier–MacWilliams signs, the projective pair bound, and the shortened hull dual. The |G₁/G₀| bound applies only for G₀≠0. Orbit averaging represents the symmetric continuous relaxation. Integer witnesses use separate labeled cosets and Boolean image columns. At h=1 the extra single-hull-mark table is bounded by its aggregate both before and after transformation.

For integer searches, integral mixed binomial moments at orders u+v≤8 suffice for all divisibility equations because the coefficient multiplying the moment of binom(a,u)binom(b,v) in the generating polynomial contains (−2)^(u+v). The change of basis has unit diagonal after those factors are taken out. In the fixed anisotropic search, an affine lattice of the equalities and congruences followed by integer search produced the table. The verifier recomputes the full transforms without using the lattice.

## Exact replay

Run from this directory with ordinary Python:

~~~
python -B gate8a_global_joint.py --verify
~~~

The replay regenerates the constraint rows, checks Farkas multiplier signs and column sums over exact rationals, checks both sides of each reported objective bound, and reconstructs the integral tables directly from their ordered plane slots and labeled cosets. Four actual projective even binary codes of parameters [15,5,4], [11,5,2], [13,5,4] and [21,5,10] serve as controls. Literal coordinate-subset enumeration checks their dual counts against the transforms. They exercise positive, negative and zero G₀, including an anisotropic rank-two quotient.

Reproduction entry points are [joint model](gate8a_global_joint.py), [B₃ and support sweep](gate8a_envelope.py), [distinguished hull mark](gate8a_discrete.py), [integral witness verifier](gate8a_integral_verify.py) and [proof verifier](gate8a_audit.py). The full [variable-parent integer model](gate8a_integer_model.py) is available through the same driver, for example <code>python -B gate8a_global_joint.py --integer 7 -256 0 --b3 0 --seconds 30</code>. It uses exact bounded binary products for the pair counts, integer labeled coset spectra and Boolean image indicators. Z3 replayed two integer witnesses, including a selected-column t=1 case. A separate four-second unpinned h=7 search returned UNKNOWN; the constructive lattice witnesses settle feasibility of that genus. The JSON contains the witnesses and certificates themselves. Rechecking requires only Python's standard library.
"""
    (ROOT/'gate8a-summary.md').write_text(text,encoding='utf8')

if __name__=='__main__':
    d=package()
    report(d)
    print('LP records',len(d['runs'])+len(d['hull_mark']),'JSON bytes',FILE.stat().st_size)


