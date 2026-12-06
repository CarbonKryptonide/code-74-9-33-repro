"""Exact syndrome/enumerator tests for all weight-34 marks. Run with Python and OR-Tools."""
import argparse
import json
import sys
from collections import Counter
from itertools import product
from math import comb
from pathlib import Path
from time import perf_counter

ROOT = Path(__file__).resolve().parent
if sys.platform == "win32":
    sys.path.insert(0, str(ROOT / "gate7_auto_deps"))

from gate2_macwilliams import dual_enumerator, griesmer, krawtchouk_table

WEIGHTS = [0, *range(34, 71, 2)]


def sign(x, y):
    return 1 - 2 * ((x & y).bit_count() % 2)


def paired(z, rank):
    low_bits = sum(1 << i for i in range(0, rank, 2))
    return ((z & low_bits) << 1) | ((z >> 1) & low_bits)


def quadratic(z, rank, arf):
    q = sum((z >> j) & (z >> (j + 1)) & 1 for j in range(0, rank, 2))
    if arf:
        q += (z & 1) + ((z >> 1) & 1)
    return q % 2


def parent_spectrum(pairs):
    a = Counter()
    for i, j, n in pairs:
        a[i+j] += n
        a[34-i+j] += n
    return a


def marked_test(pairs):
    a = parent_spectrum(pairs)
    dual = dual_enumerator(75, 9, a)
    k1, k2 = krawtchouk_table(34), krawtchouk_table(41)
    # Evaluate all 35*42 rows directly, including both members of each pair.
    split_dual = {}
    for i, j in product(range(35), range(42)):
        val = sum((k1[i][v]+k1[i][34-v])*k2[j][b]*n for v,b,n in pairs)
        assert val >= 0 and val % 512 == 0
        split_dual[i,j] = val // 512
    assert all(split_dual[i,j] == 0 for i in range(3) for j in range(3) if 1 <= i+j <= 2)
    assert split_dual[34,1] == split_dual[0,40]
    assert split_dual[34,0] == split_dual[0,41]
    g0 = sum((-1)**(w//2)*n for w,n in a.items())
    g1 = sum((-1)**(w//2)*(75-2*w)*n for w,n in a.items())
    assert g0
    h = 2*(abs(g0).bit_length()-1)-9
    assert h in (1,3,5,7,9)
    min_points = abs(g1)//abs(g0)
    assert g1 % abs(g0) == 0
    max_points = min(2**(9-h)-1, 75-griesmer(h,36))
    return dict(parent_weights=dict(sorted(a.items())), parent_dual_B3=dual[3],
                split_pairs=pairs, single_mark_dual_rows_checked=len(split_dual),
                B_34_0=split_dual[34,0], B_34_1=split_dual[34,1],
                G0=g0,G1=g1,hull=h, image_columns_required_at_least=min_points,
                image_columns_permitted_at_most=max_points,
                character_bound_status="EXCLUDED" if min_points > max_points else "PASSES")


def syndrome_model(rank, arf, seconds, spectrum=None, gate6=True, exact_t=None):
    """Quotient by hull, degree-0/1/2 exact coset transforms."""
    from ortools.sat.python import cp_model
    model = cp_model.CpModel()
    size = 1 << rank
    h = 9-rank
    nh = 1 << h
    col = [0] + [model.new_bool_var(f"col_{j}") for j in range(1,size)]
    A = {}
    for z in range(size):
        for w in WEIGHTS:
            if w==0:
                val = int(z==0)
            elif w==34 and z==0:
                val = 0
            elif arf is not None and w//2 % 2 != quadratic(z,rank,arf):
                val = 0
            elif spectrum is not None and w not in spectrum:
                val = 0
            else:
                val = model.new_int_var(0, nh, f"a_{z}_{w}")
                if gate6 and w==34:
                    model.add(val <= nh*(1-col[z]))
            A[z,w] = val
        model.add(sum(A[z,w] for w in WEIGHTS)==nh)
        if arf is None:
            model.add(sum(A[z,w] for w in WEIGHTS if w//2%2)==nh//2)
        model.add(sum((75-2*w)*A[z,w] for w in WEIGHTS) ==
                  nh*sum(sign(z,paired(l,rank))*col[l] for l in range(size)))
    if exact_t is not None:
        model.add(sum(col) == exact_t)
    model.add(sum(col) <= 75-griesmer(h,36))
    model.add(sum(A[z,34] for z in range(size))>=1)
    if spectrum is not None:
        for w in WEIGHTS:
            model.add(sum(A[z,w] for z in range(size))==spectrum.get(w,0))
    for l in range(size):
        row = sum(sign(z,paired(l,rank))*((75-2*w)**2-75)//2*A[z,w]
                  for z in range(size) for w in WEIGHTS)
        multiplicity = model.new_int_var(0,37,f"pairs_{l}") if l else 0
        model.add(row == 512*multiplicity)
    # All higher-degree ordinary MacWilliams integrality follows from the first
    # nine binomial moments (MacWilliams polynomial in powers of 2). Low-degree
    # positivity and full-domain validity are independently reported below.
    # For quotient Fourier rows, impose modular equations using small residues.
    kron = krawtchouk_table(75)
    for l in range(size):
        for j in range(3,9):
            terms = [(sign(z,paired(l,rank)) * (comb(w,j) if w>=j else 0), A[z,w])
                     for z in range(size) for w in WEIGHTS]
            mod = 1<<(9-j)
            row = sum((c%mod)*v for c,v in terms)
            model.add(row == mod*model.new_int_var(0,512,f"bin_{l}_{j}"))
        for j in (3,4):
            model.add(sum(sign(z,paired(l,rank))*kron[j][w]*A[z,w]
                          for z in range(size) for w in WEIGHTS)>=0)

    s = cp_model.CpSolver()
    s.parameters.num_workers=1
    s.parameters.max_time_in_seconds=seconds
    t0=perf_counter()
    status=s.solve(model)
    result=dict(gram_rank=rank,hull=h,arf=arf,gate6=gate6,time_limit_seconds=seconds,
                cp_sat_status=s.status_name(status),exact_t=exact_t,branches=s.num_branches,
                wall_seconds=perf_counter()-t0)
    if status in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        av={z:{w:s.value(A[z,w]) for w in WEIGHTS if s.value(A[z,w])} for z in range(size)}
        cs=[l for l in range(size) if s.value(col[l])]
        assert sum(av[0].values())==nh and av[0][0]==1 and av[0].get(34,0)==0
        for z, cnts in av.items():
            assert sum(cnts.values())==nh
            assert not(gate6 and z in cs and 34 in cnts)
            assert sum((75-2*w)*n for w,n in cnts.items())==nh*sum(sign(z,paired(l,rank)) for l in cs)
        bad=[]
        for l,j in product(range(size),range(76)):
            n=sum(sign(z,paired(l,rank))*kron[j][w]*v for z,cnts in av.items() for w,v in cnts.items())
            if n<0 or n%512:
                bad.append([l,j,str(n)])
            if j<=4:
                assert n>=0 and n%512==0
        totals=Counter()
        for cnts in av.values(): totals.update(cnts)
        result.update(image_column_labels=cs,coset_counts=av,parent_weights=dict(sorted(totals.items())),
                      full_coset_transform_violations=bad,full_coset_transform_rows=76*size)
        if rank==2 and arf==1 and not cs:
            ex=Counter()
            for z,cnts in av.items():
                for w,n in cnts.items(): ex[w+2*int(bool(z))]+=n
            bd=dual_enumerator(78,9,ex)
            assert bd[1]==bd[2]==0 and min(w for w in ex if w)==36 and all(w%4==0 for w in ex)
            result["formal_length78_after_appending_image_line"]=dict(weights=dict(sorted(ex.items())), B3=bd[3])
    return result


MODEL = {
    "inputs": ["gate2_macwilliams_results.json (four accepted full split witnesses)", "Gate 2 projectivity, maximum weight 70, residual [41,8,17]", "Gate 6 projective parity-parent theorem"],
    "notation": "C has a 9-by-75 generator G with distinct nonzero columns. L=GG^T is alternating, H=ker L has dimension h, U=im L has even dimension r=9-h, and t counts generator columns in U. q(x)=wt(xG)/2 mod 2 has polar form L. Variables A[z,w] count codewords of weight w in the coset z of H.",
    "single_mark": "For a marked weight-34 word w=xG the sum of its support columns is Lx. Evenness makes the complement sum equal to Lx. The split dual coefficient B[34,1]=B[0,40] counts columns equal to Lx in the complement. A column equal to Lx is automatically outside the support since x.Lx=0. Likewise B[34,0]=B[0,41] detects Lx=0. Gate 2 excludes Lx=0 because the residual has an odd word. Gate 6 imposes B[34,1]=0 on every mark.",
    "character_bound": "If G0=sum(-1)^(w/2)A_w is nonzero then q vanishes on H and |G0|=2^((9+h)/2). This follows by squaring the quadratic Walsh sum and summing over its difference variable. Translation by a radical element gives vanishing away from U; on U the Walsh coefficient at Lz equals (-1)^q(z) G0 by completing the square. Thus G1=sum(-1)^(w/2)(75-2w)A_w sums those coefficients at the 75 columns and |G1/G0|<=t. Shortening the H generator by its t zeros leaves [75-t,h,>=36] since no mark belongs to H. Griesmer gives t<=75-g(h,36); also t<=2^r-1. This cuts parent spectra even before using the nonzero-column exclusion of Gate 6.",
    "new_gate6_bound": "When G0!=0, let t_minus=(t-G1/G0)/2 count image columns Lz with q(z)=1. Gate 6 forbids every weight-34 vector in the t_minus corresponding cosets, so A34<=(512-G0)/2-2^h*t_minus. In particular A34<=(512-G0)/2-2^h*max(0,-G1/G0). When h=7 and q on the two-dimensional quotient is anisotropic, t<=75-g(7,36)=1. If t=1, the selected point is Lz. The average weight over z+H is (75-1)/2=37 because z.Lz=0 and the other columns balance on H. All weights there equal 2 modulo 4, while the Gate 6 exclusion makes them >=38. Hence t=0 and G1=0. Appending the three nonzero points of U would produce a projective doubly even [78,9,36] code in this genus.",
    "quotient_integer_model": [
        "Use a standard symplectic basis on F2^r, with dot(z,Lb)=B(z,b) pairing adjacent coordinates. Boolean c[b] denotes presence of image point Lb, c[0]=0. Nonnegative integral A[z,w] has row sum 2^h, permitted weights 0,34,36,...,70, A[0,0]=1, all other zero weights vanish, A[0,34]=0, total A34>=1. Gate 6 imposes A[z,34]<=2^h(1-c[z]) for every z; the comparison run disables only that constraint.",
        "If q annihilates H, w/2 equals sum z[2i]*z[2i+1] modulo two, with z0+z1 added in the Arf-1 case. If q is nonzero on H, each coset splits equally between weights 0 and 2 mod 4.",
        "For each z impose sum_w(75-2w)A[z,w]=2^h sum_b (-1)^B(z,b)c[b]. For each b require sum_(z,w) (-1)^B(z,b) K_2(w) A[z,w] = 512 p[b]. Here p[0]=0 by projectivity and 0<=p[b]<=37 since pairs of distinct columns with a fixed nonzero sum form a matching.",
        "Also impose nonnegative degree-3 and degree-4 Fourier-Krawtchouk numerators and sum_(z,w)(-1)^B(z,b) binom(w,j) A[z,w] divisible by 2^(9-j) at j=3,...,8. Successive Krawtchouk rows are obtained from these binomial rows using K_j(w)=sum_i (-2)^i binom(w,i) binom(75-i,j-i). For every supplied feasible quotient witness, evaluate all 76*2^r transform rows with arbitrary-precision integers, including every omitted positivity condition. Division by 512 counts coordinate subsets of size j summing to Lb.",
    ],
    "projective_line_model": "For each sorted triple of nonzero weights i,j,k, count distinct unordered sets of messages {x,y,x+y} of those weights. Summing its weight-pair multiplicities recovers every A_i*A_j or binom(A_i,2). For each marked weight produce the aggregate split spectrum by summing all ordered choices of mark and companion per plane and inserting 0 and the mark. Enforce degree-1/2 projectivity rows on every marked weight and the zero Gate 2/6 syndrome counts on weight 34, plus at least one pair each of residual weights 17 and 18 per mark in aggregate. In the a17_min case retain at least the supplied one-mark witness in its aggregate. SCIP proposes plane multiplicities; CP-SAT checks all of them as fixed exact integers. Postcheck records higher split row defects. Feasibility here applies only to the stated low-degree system.",
    "anisotropic_reduction": "In this genus a target is equivalent to a projective doubly even [78,9,36] containing a line: append U minus zero in the forward direction. In reverse, puncturing three columns a,b,a+b preserves evenness and loses 0 or 2 from each word, hence d>=34; Griesmer excludes 36 and the rank stays 9. Its Gram rank becomes 2 and q equals 1 on the three nonzero quotient cosets. A d=36 word hitting that line twice residualizes to the same even length-42 parity parent. To disprove this branch for a fixed P, one sufficient test is the existence of a doubly even [78,9,36] extension of P with 36 inside columns. That test covers all puncturings of P.",
    "interpretation": "These are necessary enumerator systems. A feasible table is not a generator. Agreement on a parent spectrum couples these tests only through that spectrum; a realization of the joint code geometry remains open."
}


def verify_saved(data):
    for result in data["marked_gate2_tests"].values():
        derived=marked_test(result["split_pairs"])
        assert derived==result or json.loads(json.dumps(derived))==result
    for run in data["coset_runs"]:
        if "coset_counts" not in run: continue
        r,h,arf=run["gram_rank"],run["hull"],run["arf"]
        cs=set(run["image_column_labels"])
        assert 0 not in cs and len(cs)<=75-griesmer(h,36)
        tables={int(z):{int(w):v for w,v in row.items()} for z,row in run["coset_counts"].items()}
        assert set(tables)==set(range(1<<r))
        aggregate=Counter()
        for z,row in tables.items():
            assert sum(row.values())==1<<h and all(w in WEIGHTS and n>0 for w,n in row.items())
            assert row.get(0,0)==int(z==0) and not(z==0 and 34 in row)
            assert not(run["gate6"] and z in cs and 34 in row)
            if arf is None: assert sum(n for w,n in row.items() if w//2%2)==(1<<h)//2
            else: assert all(w//2%2==quadratic(z,r,arf) for w in row)
            assert sum((75-2*w)*n for w,n in row.items())==(1<<h)*sum(sign(z,paired(b,r)) for b in cs)
            aggregate.update(row)
        assert aggregate=={int(w):n for w,n in run["parent_weights"].items()} and aggregate[34]>0
        K=krawtchouk_table(75)
        for b,j in product(range(1<<r),range(76)):
            num=sum(sign(z,paired(b,r))*K[j][w]*n for z,row in tables.items() for w,n in row.items())
            assert num>=0 and num%512==0
            if j==2: assert (num//512 <=37 if b else num==0)
    for result in data["projective_line_runs"]:
        if "planes" not in result: continue
        a={int(w):v for w,v in result["parent_weights"].items()}
        weights=sorted(w for w in a if w)
        pairs=Counter()
        split={w:Counter({(0,0):a[w],(w,0):a[w]}) for w in weights}
        for i,j,k,n in result["planes"]:
            assert 0<i<=j<=k and n>0
            triple=(i,j,k)
            for x in range(3):
                for y in range(x):
                    pairs[triple[y],triple[x]]+=n
            for x in range(3):
                w=triple[x]
                for y in range(3):
                    if x==y: continue
                    u,v=triple[y],triple[3-x-y]
                    inside=(w+u-v)//2
                    split[w][inside,u-inside]+=n
        for i in weights:
            for j in weights:
                if i<=j: assert pairs[i,j]==(comb(a[i],2) if i==j else a[i]*a[j])
        for w,sw in split.items():
            assert sum(sw.values())==512*a[w]
            assert all(sum(v for (i,j),v in sw.items() if i+j==u)==n*a[w] for u,n in a.items())
            for i,j in ((0,1),(0,2),(2,0),*([(34,0),(34,1)] if w==34 else [])):
                assert sum(krawtchouk_table(w)[i][x]*krawtchouk_table(75-w)[j][y]*v
                           for (x,y),v in sw.items())==0
        marked=split[34]
        for b in (17,18): assert sum(n for (i,j),n in marked.items() if j==b)>=2*a[34]
        name=result["fixed_single_mark_split"]
        if name:
            for i,j,n in data["marked_gate2_tests"][name]["split_pairs"]:
                assert marked[i,j]>=n*(1+(i==17)) and marked[34-i,j]>=n*(1+(i==17))
    assert all(data["marked_gate2_tests"][n]["character_bound_status"]=="EXCLUDED"
               for n in ("a17_max","b33_or_above","b41"))
    assert data["compare_t1_anisotropic"]["with_gate6"]=="INFEASIBLE"


if __name__=="__main__":
    ap=argparse.ArgumentParser()
    ap.add_argument("--seconds",type=int,default=12)
    ap.add_argument("--verify",action="store_true")
    args=ap.parse_args()
    path=ROOT/"gate7_global_bounds.json"
    if args.verify:
        verify_saved(json.loads(path.read_text()))
        print("All saved marked, quotient and low-degree projective-line witnesses verified.")
        raise SystemExit
    from gate7_global_planes import run as plane_run
    from ortools import __version__ as version
    raw=json.loads((ROOT/"gate2_macwilliams_results.json").read_text())["bivariate"]
    marks={label:marked_test(rec["split_pairs"]) for label,rec in raw.items()}
    out=dict(model=MODEL,ortools_version=version,worker_count=1,marked_gate2_tests=marks,
             coset_runs=[],projective_line_runs=[])
    for rank,arf,spec,gate6,t in [(2,0,None,True,None),(2,1,None,True,None),(2,None,None,True,None),
                                  (4,0,"a17_min",True,None),(2,1,None,False,1),(2,1,None,True,1)]:
        case=syndrome_model(rank,arf,args.seconds,
                            parent_spectrum(raw[spec]["split_pairs"]) if spec else None,gate6,t)
        case["fixed_spectrum"]=spec
        out["coset_runs"].append(case)
    out["compare_t1_anisotropic"]={label:run["cp_sat_status"] for label,run in
                                    zip(("without_gate6","with_gate6"),out["coset_runs"][-2:])}
    for case,spec in ((out["coset_runs"][3],"a17_min"),(out["coset_runs"][1],None)):
        result=plane_run(case["parent_weights"],30,raw[spec]["split_pairs"] if spec else None)
        result["fixed_single_mark_split"]=spec
        out["projective_line_runs"].append(result)
    verify_saved(out)
    path.write_text(json.dumps(out,indent=2)+"\n",encoding="utf-8")
