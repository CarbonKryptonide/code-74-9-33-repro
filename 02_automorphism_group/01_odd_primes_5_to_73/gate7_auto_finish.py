"""Resume only unfinished odd-prime classes, and import the accepted certificates.

Native searches run under WSL. For CP-SAT, use Windows Python with the vendored
gate7_auto_deps, or Linux Python with a native OR-Tools installation.
"""
import argparse
import hashlib
import json
import subprocess
import sys
import time

from gate7_auto import ROOT, order, orbits, solve

def save(path, obj):
    tmp = path.with_suffix(".pending")
    tmp.write_text(json.dumps(obj, indent=1)+"\n")
    tmp.replace(path)

def source(name):
    path = ROOT/name
    return {"file": name, "sha256": hashlib.sha256(path.read_bytes()).hexdigest()}

def native(c, seconds=900):
    name = "gate7_auto_"+str(c)
    path = ROOT/(name+".json")
    if path.exists():
        return json.loads(path.read_text())
    start = time.monotonic()
    try:
        proc = subprocess.run(["./"+name], cwd=ROOT, text=True,
                              capture_output=True, timeout=seconds, check=True)
        words = proc.stdout.split()
        status = words[0]
        assert status in {"UNSAT", "SAT"}
        if status == "SAT":
            if c == 13:
                f,a,b,d = map(int, words[1:])
                moving = orbits(4,0,[31])
                cols = [u for u in range(32) if f>>u&1]
                for m,o in zip([a,b,d],moving):
                    cols.extend((v<<5)|u for u in range(32) if m>>u&1 for v in o)
            else:
                cols = list(map(int,words[1:]))
            from gate7_witness import verify
            verify([[(v>>i)&1 for v in cols] for i in range(9)], name)
        result = {"status": status, "seconds":time.monotonic()-start,
                  "stdout":proc.stdout.strip(), "stderr":proc.stderr.strip()}
        if c==13 and status=="UNSAT":
            result["counts"]=dict(zip(["fixed_set_classes","systematic_fixed_sets_represented","five_label_survivors","label_pairs","xor_compatible_triples_tested"],map(int,words[1:]),strict=True))
        if c==15 and status=="UNSAT":
            assert words[8]=="nodes"
            result["levels"]=[{"number_of_outside_orbits":i,"representatives":int(w.split(":")[0]),
                                "admitted_to_inside_solver":int(w.split(":")[1]),
                                "prepruned_at_generation":i==7} for i,w in enumerate(words[1:8],1)]
            result["inverse_search_nodes_at_bit_depth"]=list(map(int,words[9:]))
    except subprocess.TimeoutExpired as e:
        result={"status":"UNRESOLVED_TIMEOUT","seconds":time.monotonic()-start,"stderr":(e.stderr or b"").decode()}
    result.update(limit_seconds=seconds, source=source(name+".cpp"))
    save(path,result)
    return result

def merge():
    path=ROOT/"gate7_automorphisms.json"
    data=json.loads(path.read_text())
    seven=json.loads((ROOT/"gate7_auto_seven.json").read_text())
    moments=json.loads((ROOT/"gate7_auto_moments.json").read_text())
    assert seven["status"]=="UNSAT" and seven["irred_polys"]==[11,13]
    five=[d for d in moments if d["c"]==14]
    assert len(five)==5 and all(d["r"]==5 and d["status"]=="INFEASIBLE" for d in five)
    for rec in data["classes"]:
        p,c=rec["p"],rec.get("cycles")
        if p==7 and rec.get("blocks")==[11,13]:
            rec.update(status="UNSAT",proof="All mixed-module orbit projections and fixed character profiles exhausted.",
                       provenance=[source("gate7_auto_seven.py"),source("gate7_auto_seven.json")],counts=seven["counts"])
        if p==5 and c==14:
            rec.update(status="UNSAT",proof="For pure moving characters each of three types gives 2c+2m_i, hence m_i>=3. All five unordered integer partitions meet infeasible necessary character moments. Frobenius and scalar multiplication permute the three types as S3.",
                       projected_multiplicity_subcases=five,provenance=[source("gate7_auto_moments.py"),source("gate7_auto_moments.json")])
        if p==5 and (c==13 or c==15 and rec["f"]==1):
            name=f"gate7_auto_{c}.json"
            if (ROOT/name).exists():
                if "method" in rec and "previous_attempt" not in rec:
                    keep="method wall_seconds branches conflicts limit_seconds distinct_weight_rows boolean_orbits status".split()
                    rec["previous_attempt"]={key:rec.pop(key) for key in keep if key in rec}
                result=json.loads((ROOT/name).read_text())
                rec.update(status=result["status"],proof="single_moving_block_fixed_sets" if c==13 else "two_moving_blocks_inside_lattice",provenance=[source(name),source(f"gate7_auto_{c}.cpp")],wall_seconds=result["seconds"])
        if p==3 and c==25 and rec.get("moving_multiplicity") in (2,3,4):
            name=f"gate7_auto_three_{rec['moving_multiplicity']}.json"
            if (ROOT/name).exists():
                rec.update(json.loads((ROOT/name).read_text()),provenance=[source(name),source("gate7_auto.py")])
    for p in (41,43,47,53,59,61,67,71):
        if not any(r["p"]==p for r in data["classes"]):
            d=order(p)
            assert d>9
            data["classes"].append({"p":p,"ord2":d,"status":"UNSAT","proof":"GL_order"})
    data["structural_proofs"].update(
      prime_coverage="An automorphism of a projective rank-nine generator acts faithfully by GL(9,2) on its 75 columns. An order-p coordinate permutation has p<=75. Every odd prime from 3 through 73 is tabulated.",
      single_moving_block_fixed_sets="Let F be the 10 fixed points and A,B,C the sets of 5,4,4 fixed labels of the three moving orbit types. Pure moving words force m_i>=4 (2c+2m_i>=34); scalar multiplication cycles the three types. For any nonzero fixed character t, put f=wt_t(F), (a,b,c)=wt_t(A,B,C), s=a+b+c. All four weights f+5s, f+36+s-4a, f+34+s-4b, f+34+s-4c must be even and in [34,70]. No profile has f<3, so F spans. Enumerate F containing the standard basis by adjoining five points, identify equivalent sets by mapping every ordered basis of F to standard form. For each F exhaust all label subsets A,B,C (0 allowed, distinct within each type); XOR(F,A,B,C)=0, B/C interchangeable. Exhaustive GL-reduced finite search in gate7_auto_13.cpp.",
      two_moving_blocks_inside_lattice="Write moving points as pairs over GF(16)=F2[x]/(1+x+x^2+x^3+x^4) and take simultaneous multiplication by x of order 5. One binary fixed label separates the 15 size-five orbits into the inside n1 and outside s=15-n1. Its weight 5*n1 must be even in [34,70], so s=1,3,5,7. Augment the outside orbit subsets by one and use GL(2,16) on 51 orbits for complete equivalence reduction; last level uses character feasibility first. For outside weight d_y, inside length L=5*n1 and unknown half-weight a_y, require 34 <= d_y+2a_y, d_y+L-2a_y <=70, with both weights individually in [34,70]. Inside half-weights form W*x for the 51x51 integer incidence matrix W of half-character-weights on scalar orbits. Recursively enumerate its image modulo 2,4,...,64 within all coordinate domains: eliminate mod two using integer column operations, carry the resulting kernel generators (double pivots and keep even columns) to the next level after dividing by two. Each representative fiber has a single affine residue. Prune by sum(a_y)=64*n1 and 5*sum((L-4a_y)^2)=256*L-L^2 (exact first moment and Parseval for distinct inside columns). For each determined 51-vector expand to all 256 characters and invert Walsh; require 0/1 point multiplicities and no zero. All equivalences, congruences and bounds are integer-exact.")
    data["excluded_all_odd_primes_ge5"]=all(r["status"]=="UNSAT" for r in data["classes"] if r["p"]>=5)
    save(path,data)

if __name__=="__main__":
    ap=argparse.ArgumentParser()
    ap.add_argument("--native",type=int,choices=[13,15])
    ap.add_argument("--three",type=int,choices=[2,3,4])
    args=ap.parse_args()
    if args.native:
        print(native(args.native))
    elif args.three:
        a=args.three; path=ROOT/f"gate7_auto_three_{a}.json"
        if not path.exists():
            if sys.platform!="win32":
                sys.path[:]=[p for p in sys.path if p!=str(ROOT/"gate7_auto_deps")]
            save(path,solve(3,9-2*a,[7]*a,25,0,300))
    else:
        merge()
