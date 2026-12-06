"""Enumerate the complete normalized orientations and exact residual orbits of each seed."""
import argparse
import json
import subprocess
from collections import Counter
from functools import reduce
from operator import xor
from pathlib import Path
from time import perf_counter, sleep

from gate2_sample import orientation_problem
from gate2_scale import automorphisms
from gate4_manifest import cpu, mask

ROOT = Path(__file__).resolve().parent
DIRECTORY = ROOT / "gate6_orbits"
FIFTH = [1,2,4,8,16,32,33,34,39,41,42,44,45,49,50,52,54,56,59,61,62,63,
         64,64,95,99,100,101,102,104,107,110,111,112,115,117,119,121,122,124]


def direct_weights(cols, k):
    words = [0]
    for i in range(k):
        row = sum(((v >> i) & 1) << j for j,v in enumerate(cols))
        words += [u ^ row for u in words]
    return [u.bit_count() for u in words]


def export(seed_id, seed):
    start, start_cpu = perf_counter(), cpu()
    seed = sorted(seed)
    weights = direct_weights(seed, 7)
    assert len(seed) == 40 and all(0 < v < 128 for v in seed)
    assert min(weights[1:]) == 18 and all(w % 2 == 0 for w in weights)
    mult = Counter(seed)
    assert max(mult.values()) <= 2
    singleton = {v for v,n in mult.items() if n == 1}
    cols = [0, *seed]
    left, right, pp, parity, base, constraints = orientation_problem(cols)
    # Identical Gate 4 meet-in-the-middle constraints. Require full traversal;
    # an output buffer large enough for every normalized extension avoids
    # truncating a prolific seed at the old pilot output limit.
    cap = 2_000_000
    rows = [[len(left),len(right),parity,cap,600], *constraints]
    proc = subprocess.run(["./gate2_sample_ext"],cwd=ROOT,check=True,text=True,capture_output=True,
                          input="".join(" ".join(map(str,row))+"\n" for row in rows), timeout=620)
    *found, tail = proc.stdout.splitlines()
    marker, total, examined, limit, status = tail.split()
    assert marker == "COUNT" and status == "complete"
    assert len(found) == int(total) and int(examined) == int(limit) == 1<<len(left)
    inputs = set()
    for line in found:
        marker,l,r,p = line.split()
        l,r,p = int(l),int(r),int(p)
        assert marker == "S" and p == ((l.bit_count()+r.bit_count()+parity)&1)
        support = sum(1<<v for i,v in enumerate(left) if (l>>i)&1)
        support |= sum(1<<v for i,v in enumerate(right) if (r>>i)&1) | (p<<pp)
        assert support not in inputs
        inputs.add(support)
    free = set(left+right+[pp])
    fixed = mask(singleton - free)
    shifts = {}
    for t in range(128):
        shift = mask(v for v in singleton if (v&t).bit_count()&1)
        assert shifts.setdefault(shift & fixed,shift) == shift
    group = automorphisms(cols)
    seen, reps = set(), []
    for m in sorted(inputs):
        if m in seen:
            continue
        support = [v for v in free if (m>>v)&1]
        orbit = set()
        for g in group:
            mapped = mask(g[v] for v in support)
            orbit.add(mapped ^ shifts[mapped&fixed])
        assert orbit <= inputs and orbit.isdisjoint(seen) and min(orbit) == m
        seen.update(orbit)
        c = sorted(base+[v | (((m>>v)&1)<<7) for v in free])
        assert len(c) == len(set(c)) == 41 and 0 not in c
        assert reduce(xor,c) == 128 and 128 in c and sorted(v&127 for v in c) == cols
        assert min(direct_weights(c,8)[1:]) == 17
        reps.append(dict(orbit_key=f"{seed_id}:{m:032x}",columns=c,orbit_size=len(orbit),
                         normalized_member_masks=[f"{u:032x}" for u in sorted(orbit)]))
    hist = Counter(r["orbit_size"] for r in reps)
    assert inputs == seen and sum(k*v for k,v in hist.items()) == len(inputs)
    if seed_id == "explicit-05":
        assert seed==FIFTH and (len(inputs),len(group),len(reps)) == (1620,60,28) and hist=={60:26,30:2}
    data = dict(seed_id=seed_id,columns40=seed,status=status,
                left_assignments_completed=int(examined),left_assignments_total=int(limit),
                normalized_extensions=len(inputs),automorphism_order=len(group),exact_orbits=len(reps),
                orbit_size_histogram=dict(sorted(hist.items())),representatives=reps)
    DIRECTORY.mkdir(exist_ok=True)
    output = DIRECTORY / (seed_id+".json")
    tmp = output.with_suffix(".pending")
    tmp.write_text(json.dumps(data,separators=(",",":"))+"\n")
    tmp.replace(output)
    print(seed_id,len(inputs),len(group),len(reps),f"{perf_counter()-start:.4f} wall {cpu()-start_cpu:.4f} CPU",flush=True)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--fifth",action="store_true")
    p.add_argument("--seed")
    p.add_argument("--watch",action="store_true",help="Consume verified catalog additions until all 172 seeds are present.")
    args=p.parse_args()
    if args.fifth:
        export("explicit-05",FIFTH)
        return
    while True:
        catalog=json.loads((ROOT/"gate6_catalog.json").read_text())
        eligible=[s for s in catalog["seeds"] if s["eligible"]]
        for s in eligible:
            sid=s["seed_id"]
            if args.seed and sid!=args.seed:
                continue
            if not (DIRECTORY/(sid+".json")).exists():
                export(sid,s["columns"])
        if args.seed:
            return
        if len(catalog["seeds"])==172:
            totals=[]
            ids=[]
            for s in eligible:
                sid=s["seed_id"]
                m=json.loads((DIRECTORY/(sid+".json")).read_text())
                assert sid==m["seed_id"] and sorted(s["columns"])==m["columns40"]
                ids.append(sid)
                totals.append({k:m[k] for k in ("seed_id","normalized_extensions","exact_orbits",
                               "automorphism_order","orbit_size_histogram","status")})
            assert len(ids)==len(set(ids))
            out={"catalog_classes":172,"seed_ids":ids,"seeds":totals,
                 "normalized_extensions":sum(t["normalized_extensions"] for t in totals),
                 "exact_orbits":sum(t["exact_orbits"] for t in totals)}
            pending=ROOT/"gate6_orbits_index.pending"
            pending.write_text(json.dumps(out,indent=2)+"\n")
            pending.replace(ROOT/"gate6_orbits_index.json")
            return
        if not args.watch:
            return
        sleep(3)


if __name__=="__main__":
    main()
