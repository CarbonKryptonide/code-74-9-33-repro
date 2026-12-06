"""Reconcile Gate 6 catalog, orbit partitions and exact decisions in the workspace."""
import argparse
import hashlib
import json
from collections import Counter
from datetime import datetime, timezone
from functools import reduce
from itertools import groupby
from operator import xor
from pathlib import Path
from statistics import median

from gate2_scale import automorphisms

ROOT = Path(__file__).resolve().parent
SOLVER = "91b238690df9a7310e454ad9ada95063df572803abe8ca6c1e784fecf6134802"


def load(path):
    return json.loads((ROOT / path).read_bytes())


def digest(path):
    return hashlib.sha256((ROOT / path).read_bytes()).hexdigest()


def lines(path, partial):
    if path.exists():
        with path.open("rb") as f:
            for line in f:
                if partial and not line.endswith(b"\n"):
                    break
                yield json.loads(line)


def span(rows):
    words = [0]
    for r in rows:
        words += [r ^ w for w in words]
    return words


def check_witness(key, columns, row):
    witness = load("gate6_witness.json")
    g = row["lift"]["generator"]
    saved = key == witness["orbit_key"]
    if saved: assert g == witness["generator75"]
    assert len(g) == 9 and all(len(r) == 75 and set(r) <= {0, 1} for r in g)
    assert g[0] == [1]*34 + [0]*41
    packed = [sum(r[i] << j for j,r in enumerate(g)) for i in range(75)]
    assert 0 not in packed and len(set(packed)) == 75
    assert [v >> 1 for v in packed[34:]] == columns
    p = witness["punctured_index"] if saved else g[0].index(1)
    assert 0 <= p < 75 and g[0][p] == 1
    h = [r[:p] + r[p+1:] for r in g]
    if saved: assert h == witness["generator74"]
    for n,mat,d in [(75,g,34),(74,h,33)]:
        words = span(sum(x << j for j,x in enumerate(r)) for r in mat)
        wt = Counter(w.bit_count() for w in words[1:])
        assert len(set(words)) == 512 and min(wt) == d
        assert n != 75 or all(w % 2 == 0 for w in wt)
        if saved: assert wt == {int(k):v for k,v in witness[f"weights{n}"].items()}


def partition(s, m, deep):
    sid = s["seed_id"]
    assert sid == m["seed_id"] and m["columns40"] == sorted(s["columns"])
    assert m["status"] == "complete" and m["left_assignments_completed"] == m["left_assignments_total"]
    cols = [0] + m["columns40"]
    freq = Counter(cols)
    assert len(cols) == 41 and freq[0] == 1 and max(freq.values()) <= 2
    singleton = [u for u in freq if u and freq[u] == 1]
    if deep:
        # Order physical positions by (projected point, lift bit).
        w = span(sum(((c>>j)&1) << i for i,c in enumerate(cols)) for j in range(7))
        assert len(set(w)) == 128 and min(v.bit_count() for v in w[1:]) == 18
        assert all(v.bit_count()%2 == 0 for v in w)
        fixed, covered = 0, {0}
        for u in singleton:
            if u not in covered:
                fixed |= 1<<u
                covered |= {v ^ u for v in covered}
        adds = {sum(1<<u for u in singleton if (t&u).bit_count()%2) for t in range(128)}
        shift = {a&fixed:a for a in adds}
        assert len(shift) == len(adds)
        group = automorphisms(cols)
        assert len(group) == m["automorphism_order"]
    reps, seen, histogram = {}, set(), Counter()
    for r in m["representatives"]:
        key = r["orbit_key"]
        members = r["normalized_member_masks"]
        size = r["orbit_size"]
        assert key == f"{sid}:{members[0]}" and members == sorted(set(members))
        assert key not in reps and len(members) == size and seen.isdisjoint(members)
        c = r["columns"]
        assert len(c) == len(set(c)) == 41 and 0 < min(c) and max(c) < 256
        assert 128 in c and reduce(xor,c) == 128 and sorted(u&127 for u in c) == cols
        if deep:
            high = sum(((v>>7)&1) << i for i,v in enumerate(sorted(c,key=lambda v:(v&127,v>>7))))
            assert min((u^high).bit_count() for u in w) == 17
            cc = set(c)
            high_singles = [u for u in singleton if u|128 in cc]
            least = sum(1<<u for u in high_singles)
            assert least == int(members[0],16) and not (least & fixed)
            orbit = set()
            for g in group:
                image = sum(1<<g[u] for u in high_singles)
                orbit.add(image ^ shift[image & fixed])
            assert orbit == {int(t,16) for t in members}
        reps[key] = r
        seen.update(members)
        histogram[size] += 1
    assert len(reps) == m["exact_orbits"] and len(seen) == m["normalized_extensions"]
    assert dict(histogram) == {int(k):v for k,v in m["orbit_size_histogram"].items()}
    if sid == "explicit-05":
        assert (len(seen),len(reps),m["automorphism_order"],histogram) == (1620,28,60,{30:2,60:26})
    return reps


def ranges(ordinals):
    # Inclusive zero-based ranges in the corresponding representatives array.
    intervals = []
    for _, group in groupby(enumerate(ordinals), key=lambda t:t[1]-t[0]):
        vals = [v for i,v in group]
        intervals.append([vals[0],vals[-1]])
    return intervals


def main(partial):
    assert __debug__, "Audit requires enabled Python assertions"
    assert SOLVER == digest("gate3_walsh") == load("gate3_build.json")["binary_sha256"]
    cat = load("gate6_catalog.json")
    full_catalog = (len(cat["seeds"]) == 172 and cat.get("independent_catalog_check",{}).get("classes") == 172)
    eligible = {s["seed_id"]:s for s in cat["seeds"] if s["eligible"]}
    assert len(cat["seeds"]) == len({s["seed_id"] for s in cat["seeds"]})
    if full_catalog:
        assert len(eligible) == 172 and Counter(s["hull"] for s in eligible.values()) == {1:33,3:62,5:77}
    orbit_dir = ROOT / "gate6_orbits"
    ledger_dir = ROOT / "gate6_decisions"
    manifests = {p.stem for p in orbit_dir.glob("*.json")}
    assert manifests <= eligible.keys()
    for p in ledger_dir.glob("*.jsonl"):
        assert p.name.split(".")[0] in manifests
    index_available = (ROOT/"gate6_orbits_index.json").exists()
    if index_available:
        index = load("gate6_orbits_index.json")
        assert index["catalog_classes"] == 172 and list(eligible) == index["seed_ids"]
        assert manifests == eligible.keys()
        index_rows={v["seed_id"]:v for v in index["seeds"]}
        assert list(index_rows) == list(eligible) and len(index_rows) == len(index["seeds"])
    else:
        assert partial or (ROOT/"gate6_witness.json").exists()
    m4,d4 = load("gate4_manifest.json"),load("gate4_results.json")
    d4_sha = digest("gate4_results.json")
    assert d4["manifest_sha256"] == digest("gate4_manifest.json") and d4["solver_sha256"] == SOLVER
    rows4 = {r["orbit_key"]:r for r in m4["representatives"]}
    results4 = {r["orbit_key"]:r for r in d4["decisions"]}
    assert len(rows4) == len(results4) == 2374 and rows4.keys() == results4.keys()
    g5 = load("gate5_audit.json")
    assert (g5["completed"],g5["verdict"],g5["missing"],g5["unresolved"]) == (2890,"UNSAT",0,0)
    per_seed, witnesses, intervals = [], [], []
    for sid,s in eligible.items():
        if sid not in manifests: continue
        mp = orbit_dir / f"{sid}.json"
        raw = mp.read_bytes()
        m, mh = json.loads(raw), hashlib.sha256(raw).hexdigest()
        reps = partition(s,m,not partial)
        if index_available:
            assert index_rows[sid] == {k:m[k] for k in index_rows[sid]}
        last, attempts, cpu, unknown_cpu, session_end = {}, Counter(), 0., 0, {}
        for r in lines(ledger_dir/(sid+".jsonl"),partial):
            k = r["orbit_key"]
            assert k in reps and r["seed_id"] == sid and r["solver_sha256"] == SOLVER and r["manifest_sha256"] == mh
            assert k not in last or last[k]["status"] in ("ERROR","TIMEOUT")
            assert r["attempt"] == last.get(k,{}).get("attempt",0)+1
            assert r["status"] in ("ERROR","TIMEOUT","SAT","UNSAT")
            assert r["search_complete"] == (r["status"]=="UNSAT")
            assert r["wall_seconds"] >= 0 and r["timeout_seconds"] > 0
            if r["origin"] == "gate4":
                g=results4[k]
                assert g["status"] == "UNSAT" and g["search_complete"] and r["gate4_results_sha256"] == d4_sha
                for field in ("columns","orbit_size","normalized_member_masks"): assert reps[k][field] == rows4[k][field]
                for field in ("seed_id","solver_sha256","cpu_seconds","wall_seconds","timeout_seconds"):
                    assert g[field] == r[field]
                assert g["origin"] == r["gate4_origin"]
            else:
                assert r["origin"] == "fresh" and k not in results4
                attempts[r["status"]] += 1
                if r["cpu_seconds"] is None:
                    assert r["status"] in ("ERROR","TIMEOUT")
                    unknown_cpu += 1
                else:
                    assert r["cpu_seconds"] >= 0
                    cpu += r["cpu_seconds"]
            if r["status"] == "SAT":
                assert r["verified_sat"]
                check_witness(k,reps[k]["columns"],r)
                witnesses.append(k)
            last[k]=r
            stamp=datetime.fromisoformat(r["recorded_utc"])
            session_end[r["session"]]=max(stamp,session_end.get(r["session"],stamp))
        logs=list(lines(ledger_dir/(sid+".sessions.jsonl"),partial))
        starts={e["utc"]:e for e in logs if e["event"]=="start"}
        finishes={e["session"]:e for e in logs if e["event"]=="finish"}
        assert session_end.keys() <= starts.keys() and finishes.keys() <= starts.keys()
        active=0.
        for t,session in starts.items():
            assert session["manifest_sha256"] == mh and session["jobs"]>0
            begin=datetime.fromisoformat(t)
            stop=session_end.get(t,begin)
            if t in finishes:
                stop=datetime.fromisoformat(finishes[t]["utc"])
                active+=finishes[t]["seed_wall_seconds"]
            else:
                active+=(stop-begin).total_seconds()
            intervals.append((begin,stop))
        missing=ranges(i for i,k in enumerate(reps) if k not in last)
        failed={k:r["status"] for k,r in last.items() if r["status"] in ("ERROR","TIMEOUT")}
        fresh=[r for r in last.values() if r["origin"]=="fresh" and r["status"] in ("SAT","UNSAT")]
        times=[r["wall_seconds"] for r in fresh]
        reused=sum(r["origin"]=="gate4" for r in last.values())
        seed_report=dict(seed_id=sid,normalized_extensions=m["normalized_extensions"],orbits=len(reps),
            manifest_sha256=mh, fresh=len(fresh),reused=reused,unsat=sum(r["status"]=="UNSAT" for r in last.values()),
            sat=sum(r["status"]=="SAT" for r in last.values()),missing=len(reps)-len(last),
            missing_manifest_ordinal_ranges=missing,unresolved_attempted=failed,
            fresh_attempt_statuses=dict(attempts),fresh_cpu_seconds=cpu,attempts_without_cpu=unknown_cpu,
            fresh_median_wall_seconds=median(times) if times else None,fresh_max_wall_seconds=max(times,default=None),
            active_seed_wall_seconds=active)
        assert seed_report["fresh"]+reused+len(failed)+seed_report["missing"] == len(reps)
        per_seed.append(seed_report)

    def total(key): return sum(s[key] for s in per_seed)
    count = total("orbits")
    if index_available:
        assert count == index["exact_orbits"] <= 352798 and total("normalized_extensions") == index["normalized_extensions"]
    failed=sum(len(s["unresolved_attempted"]) for s in per_seed)
    if witnesses: assert load("gate6_witness.json")["orbit_key"] in witnesses
    all_unsat=full_catalog and index_available and not witnesses and count==total("unsat")
    if all_unsat: assert total("reused") == 2374
    result=dict(verdict="SAT" if witnesses else "UNSAT" if all_unsat else "PARTIAL", snapshot_utc=datetime.now(timezone.utc).isoformat(),
        catalog_classes=len(cat["seeds"]),eligible=len(eligible),manifest_seeds=len(manifests),
        missing_manifests=sorted(eligible.keys()-manifests), index_available=index_available, deep_orbit_replay=not partial,
        normalized_extensions=total("normalized_extensions"),orbits=count,fresh=total("fresh"),reused=total("reused"),
        unsat=total("unsat"),sat=total("sat"),missing=total("missing"),unresolved_attempted=failed,
        unresolved_generated=total("missing")+failed,complete_seeds=sum(not s["missing"] and not s["unresolved_attempted"] for s in per_seed),
        repeated_pair_branch_excluded=all_unsat, gate5_disjoint_exclusions=2890,
        cumulative_distinct_exclusions=total("unsat")+2890,fresh_cpu_seconds=total("fresh_cpu_seconds"),
        solver_sha256=SOLVER,attempts_without_cpu=total("attempts_without_cpu"),active_seed_wall_seconds=total("active_seed_wall_seconds"),
        elapsed_first_to_last_checkpoint_or_session_finish_seconds=((max(b for a,b in intervals)-min(a for a,b in intervals)).total_seconds() if intervals else 0),
        verified_witnesses=witnesses,seeds=per_seed)
    filename="gate6_snapshot.json" if partial else "gate6_audit.json"
    tmp=(ROOT/filename).with_suffix(".pending")
    tmp.write_text(json.dumps(result,indent=1)+"\n")
    tmp.replace(ROOT/filename)
    print(json.dumps({k:v for k,v in result.items() if k not in ("seeds","missing_manifests")}))
    if not partial and not witnesses: assert all_unsat, "Incomplete coverage; see gate6_audit.json"


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--partial",action="store_true",help="Read an in-progress snapshot, skipping the second automorphism/weight replay.")
    main(parser.parse_args().partial)
