"""Replay the Gate 4 partition, coverage and saved decisions, or check a lift by rows."""

import hashlib
import json
from collections import Counter
from datetime import datetime
from statistics import median
from pathlib import Path
from functools import reduce
from operator import xor

from gate2_scale import automorphisms

ROOT = Path(__file__).resolve().parent


def load(name):
    return json.loads((ROOT / name).read_text())


def sha(name):
    return hashlib.sha256((ROOT / name).read_bytes()).hexdigest()


def words(matrix):
    """Enumerate the row span by XOR of packed binary rows."""
    rows = [sum(bit << i for i, bit in enumerate(row)) for row in matrix]
    span = [0]
    for row in rows:
        span += [word ^ row for word in span]
    return span


def verify_sat(columns, lift, key):
    g = lift["generator"]
    assert len(g) == 9 and all(len(row) == 75 and set(row) <= {0, 1} for row in g)
    assert g[0] == [1] * 34 + [0] * 41
    packed = [sum(g[j + 1][i] << j for j in range(8)) for i in range(75)]
    assert packed[34:] == columns and len(set(packed[:34])) == 34
    w75 = words(g)
    weights = Counter(x.bit_count() for x in w75[1:])
    assert len(set(w75)) == 512 and min(weights) == 34 and all(w % 2 == 0 for w in weights)
    puncture = next(i for i, b in enumerate(g[0]) if b)
    h = [row[:puncture] + row[puncture + 1:] for row in g]
    w74 = words(h)
    dist = Counter(x.bit_count() for x in w74[1:])
    assert len(set(w74)) == 512 and min(dist) == 33
    data = dict(orbit_key=key, generator_75=g, weights_75=weights, checked_75=511,
                punctured_column=puncture, generator_74=h, weights_74=dist, checked_74=511)
    (ROOT / "gate4_witness.json").write_text(json.dumps(data, indent=2) + "\n")


def check_partition(manifest):
    """Replay all seed automorphisms, normalizing directly by the 128 row additions."""
    sample = load("gate2_sample.json")
    pilots = {v["id"]: v for v in sample["codes"]}
    archive = {s["id"]: s for s in load("gate2_scale.json")}
    checked = set()
    for seed, header in zip(sample["seeds"], manifest["seeds"], strict=True):
        tag = seed["id"]
        cols = seed["columns"]
        assert header["seed_id"] == tag and header["status"] == "complete"
        assert header["left_assignments_completed"] == header["left_assignments_total"]
        mult = Counter(cols)
        assert mult[0] == 1 and max(mult.values()) <= 2
        single = sorted(u for u,n in mult.items() if u and n == 1)
        fixed = 0
        span = {0}
        for u in single:
            if u not in span:
                fixed |= 1 << u
                span |= {u ^ v for v in span}
        translations = [sum(1 << u for u in single if (u & t).bit_count() % 2)
                        for t in range(128)]
        translation = {t & fixed:t for t in translations}
        assert len(translation) == len(set(translations))
        group = automorphisms(cols)
        seen = set()
        count = 0
        for r in manifest["representatives"]:
            if r["seed_id"] != tag:
                continue
            c = r["columns"]
            assert len(set(c)) == len(c) == 41 and all(0 < u < 256 for u in c)
            assert reduce(xor,c) == 128 and Counter(u % 128 for u in c) == mult
            rank_check = words([[(u >> b) & 1 for u in c] for b in range(8)])
            assert len(set(rank_check)) == 256 and min(w.bit_count() for w in rank_check[1:]) == 17
            high = [u for u in single if (128 | u) in c]
            members = set()
            for g in group:
                mapped = sum(1 << g[u] for u in high)
                members.add(mapped ^ translation[mapped & fixed])
            masks = {int(m,16) for m in r["normalized_member_masks"]}
            assert members == masks and len(masks) == r["orbit_size"] and seen.isdisjoint(masks)
            canonical = min(masks)
            assert r["orbit_key"] == f"{tag}:{canonical:032x}" and canonical == sum(1<<u for u in high)
            seen.update(masks)
            count += 1
            if r["pilot_id"]:
                pilot = pilots[r["pilot_id"]]
                pc = pilot["columns"]
                member = sum(1 << u for u in single if (u | 128) in pc)
                assert pilot["even_subcode_id"] == tag and Counter(u % 128 for u in pc) == mult
                assert len(set(pc)) == len(pc) == 41 and 128 in pc
                assert member in masks and member == int(r["pilot_member_mask"],16)
                assert pilot["id"] not in checked
                checked.add(pilot["id"])
        assert count == header["exact_orbits"] == archive[tag]["exact_classes"]
        assert len(seen) == header["normalized_extensions"] == archive[tag]["normalized_extensions"]
    assert checked == {f"R{i:02d}" for i in range(13,49)}


def main():
    manifest = load("gate4_manifest.json")
    check_partition(manifest)
    results = load("gate4_results.json")
    reps = {r["orbit_key"]:r for r in manifest["representatives"]}
    decisions = {r["orbit_key"]:r for r in results["decisions"]}
    attempts = [json.loads(x) for x in (ROOT / "gate4_attempts.jsonl").read_text().splitlines()]
    assert len(reps) == 2374 and len(decisions) == len(results["decisions"])
    assert sha("gate4_manifest.json") == results["manifest_sha256"]
    assert sha("gate3_walsh") == results["solver_sha256"] == load("gate3_build.json")["binary_sha256"]
    pilot_run = {r["id"]:r for r in load("gate3_benchmark.json")["records"]}
    last = {}
    for attempt in attempts:
        k = attempt["orbit_key"]
        assert k in reps and attempt["seed_id"] == reps[k]["seed_id"]
        assert attempt["solver_sha256"] == results["solver_sha256"]
        assert attempt["manifest_sha256"] == results["manifest_sha256"]
        assert attempt["attempt"] == (last[k]["attempt"]+1 if k in last else 1)
        if k in last:
            assert last[k]["status"] in ("TIMEOUT","ERROR")
        last[k] = attempt
    assert last == decisions
    if any(r["status"] == "SAT" for r in decisions.values()):
        for k,r in decisions.items():
            if r["status"] == "SAT":
                verify_sat(reps[k]["columns"], r["lift"], k)
        return
    assert reps.keys() == decisions.keys() and results["missing"] == results["unresolved"] == []
    for k,r in decisions.items():
        assert r["status"] == "UNSAT" and r["search_complete"] and r["cpu_seconds"] > 0
        assert r["pilot_id"] == reps[k]["pilot_id"]
        if r["origin"] == "reused":
            assert r["archive_sha256"] == sha("gate3_benchmark.json")
            assert all(r[f] == v for f,v in pilot_run[r["pilot_id"]].items())
        else:
            assert r["origin"] == "fresh" and not r["pilot_id"]
    per_seed = []
    for header in manifest["seeds"]:
        seed = header["seed_id"]
        rows = [r for r in decisions.values() if r["seed_id"]==seed]
        fresh = [r for r in attempts if r["seed_id"] == seed and r["origin"] == "fresh"]
        per_seed.append(dict(seed=seed,normalized=header["normalized_extensions"],orbits=len(rows),
            fresh=sum(r["origin"]=="fresh" for r in rows),reused=sum(r["origin"]=="reused" for r in rows),
            unresolved=0,attempt_statuses=Counter(r["status"] for r in fresh),
            solver_cpu_seconds=sum(r["cpu_seconds"] or 0 for r in fresh),
            median_decisive_fresh_wall_seconds=median(r["wall_seconds"] for r in fresh if r["search_complete"]),
            longest_decisive_fresh_wall_seconds=max(r["wall_seconds"] for r in fresh if r["search_complete"])))
    assert [sum(r[k] for r in per_seed) for k in ("normalized","orbits","fresh","reused")] == [3679,2374,2338,36]
    sessions = results["sessions"]
    audit = dict(verdict="UNSAT",seeds=per_seed,fresh_attempt_statuses=Counter(
        r["status"] for r in attempts if r["origin"]=="fresh"),missing=0,unresolved=0,
        solver_cpu_seconds=results["fresh_solver_cpu_seconds"],batch_wall_seconds=results["batch_wall_seconds"],
        batch_elapsed_including_pauses_seconds=(datetime.fromisoformat(sessions[-1]["finish"])
                                                - datetime.fromisoformat(sessions[0]["start"])).total_seconds(),
        first_session_interrupted=bool(sessions[0].get("interrupted")),
        active_time_basis=[s.get("timing_basis", "monotonic process timer") for s in sessions],
        generation=load("gate4_generation.json"),solver_sha256=results["solver_sha256"])
    (ROOT / "gate4_audit.json").write_text(json.dumps(audit,indent=2)+"\n")
    print(json.dumps(audit))


if __name__ == "__main__":
    main()
