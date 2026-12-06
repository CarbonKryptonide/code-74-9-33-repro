"""Independently replay the Gate 5 column orbits, lift evidence and family counts."""

import hashlib
import json
from collections import Counter, defaultdict
from functools import reduce
from operator import xor
from pathlib import Path

from gate1 import puncture
from gate4_audit import words

ROOT = Path(__file__).resolve().parent


def load(name):
    return json.loads((ROOT / name).read_text())


def verify_sat(columns, lift, key):
    g = lift["generator"]
    assert len(g) == 9 and all(len(r) == 75 and set(r) <= {0, 1} for r in g)
    assert g[0] == [1] * 34 + [0] * 41
    vectors = [sum(g[b+1][i] << b for b in range(8)) for i in range(75)]
    assert vectors[34:] == list(columns) and len(set(vectors[:34])) == 34
    a = words(g)
    weights75 = Counter(x.bit_count() for x in a[1:])
    assert len(set(a)) == 512 and min(weights75) == 34 and all(w % 2 == 0 for w in weights75)
    i = g[0].index(1)
    h = [r[:i] + r[i+1:] for r in g]
    b = words(h)
    weights74 = Counter(x.bit_count() for x in b[1:])
    assert len(set(b)) == 512 and min(weights74) == 33
    record = dict(orbit_key=key, generator75=g, rank75=9, weights75=weights75, messages75=511,
                  punctured_index=i, generator74=h, rank74=9, weights74=weights74, messages74=511)
    (ROOT / "gate5_witness.json").write_text(json.dumps(record, indent=2) + "\n")


def parent_profile(columns):
    """Color each point by the weights of the parent words containing that point."""
    rows = [[(v >> i) & 1 for v in columns] for i in range(8)]
    code = words(rows)
    assert len(set(code)) == 256
    weights = [c.bit_count() for c in code]
    assert min(weights[1:]) == 18 and all(w % 2 == 0 for w in weights)
    return {v:tuple(sorted(weights[m] for m in range(1,256) if (code[m] >> i) & 1))
            for i,v in enumerate(columns)}


def gl_images(source, target):
    """Enumerate all column-set isomorphisms by extending a basis of actual columns."""
    fibers = defaultdict(list)
    for v, color in target.items():
        fibers[color].append(v)
    span = [0]
    levels = []
    while len(span) < 256:
        used = set(span)
        v = min((x for x in source if x not in used), key=lambda x: (len(fibers[source[x]]), x))
        layer = [x ^ v for x in span]
        levels.append((fibers[source[v]], [source.get(x) for x in layer]))
        span += layer

    def extend(depth, image):
        if depth == 8:
            yield dict(zip(span, image, strict=True))
            return
        options, colors = levels[depth]
        for v in options:
            if v in image:
                continue
            layer = [v ^ x for x in image]
            if all(target.get(x) == c for x,c in zip(layer,colors)):
                yield from extend(depth+1, image+layer)
    yield from extend(0, [0])


def audit_orbits(manifest):
    reps = manifest["representatives"]
    by_parent = defaultdict(list)
    for r in reps:
        by_parent[r["parent_id"]].append(r)
    profiles = defaultdict(list)
    seen_parents = set()
    for parent in manifest["parents"]:
        tag, cols = parent["parent_id"], parent["columns"]
        assert tag not in seen_parents and len(set(cols)) == len(cols) == 42 and all(0 < x < 256 for x in cols)
        seen_parents.add(tag)
        color = parent_profile(cols)
        signature = tuple(sorted(color.values()))
        for prev in profiles[signature]:
            assert next(gl_images(color, prev), None) is None, "equivalent parents"
        profiles[signature].append(color)
        group = list(gl_images(color, color))
        assert {tuple(g[1<<j] for j in range(8)) for g in group} == {
            tuple(basis) for basis in parent["automorphisms_on_basis"]}
        assert len(group) == parent["automorphism_order"] > 0
        covered = set()
        for r in by_parent[tag]:
            v = r["removed_column"]
            orbit = {g[v] for g in group}
            assert covered.isdisjoint(orbit) and sorted(orbit) == sorted(r["orbit_members"])
            covered.update(orbit)
            c = r["columns"]
            assert len(c) == len(set(c)) == 41 and set(c) | {v} == set(cols) and reduce(xor,c) == v
            w = words([[(x >> j)&1 for x in c] for j in range(8)])
            assert len(set(w)) == 256 and min(s.bit_count() for s in w[1:]) == 17
        assert covered == set(cols)
    assert len(seen_parents) == 75 and seen_parents == set(by_parent)
    assert len(reps) == len({r["orbit_key"] for r in reps}) == 2890
    return {r["orbit_key"]:r for r in reps}


def expand_map(basis):
    assert len(basis) == 8
    image = [0]
    for v in basis:
        image += [u ^ v for u in image]
    assert sorted(image) == list(range(256))
    return image


def main():
    manifest = load("gate5_manifest.json")
    reps = audit_orbits(manifest)
    parents = {p["parent_id"]:p for p in manifest["parents"]}
    source = load("gate5_generation.json")
    seeds = source["seeds"]
    assert [s["seed_coordinate"] for s in seeds] == [c["representative"] for c in load("gate1-results.json")["classes"]]
    counts = Counter(e["seed_id"] for e in source["extensions"])
    assert [counts[s["seed_id"]] for s in seeds] == [5,3,11,16,5,22,4,5,2,4,2,11]
    assert len({e["extension_id"] for e in source["extensions"]}) == 90
    for s in seeds:
        assert s["status"] == "complete" and s["left_assignments_completed"] == s["left_assignments_total"]
        cols = puncture(s["seed_coordinate"])
        assert list(cols) == s["source_punctured_columns"]
        parity = reduce(xor, cols)
        pivot = parity.bit_length()-1
        lo = (1 << pivot)-1
        projected = [v ^ parity if v & (1 << pivot) else v for v in cols]
        assert sorted((v & lo) | ((v >> 1) & ~lo) for v in projected) == s["columns"]
        extensions = [e for e in source["extensions"] if e["seed_id"] == s["seed_id"]]
        assert len(extensions) == len({tuple(e["columns"]) for e in extensions}) == s["normalized_extensions"]
        for e in extensions:
            assert sorted(v & 127 for v in e["columns"]) == s["columns"]
    for e in source["extensions"]:
        g = expand_map(e["source_to_parent_basis"])
        q = reduce(xor, e["columns"])
        p = parents[e["parent_id"]]
        assert e["extension_id"] in p["sources"] and q == e["parity_column"] and q not in e["columns"]
        assert {g[u] for u in [q]+e["columns"]} == set(p["columns"])
    old = load("gate2_sample_projective_scale.json")["projective_parent_scale"]["computed_parent_classes"]
    matched = set()
    for m in source["archived_parent_matches"]:
        p = parents[m["parent_id"]]
        g = expand_map(m["source_to_parent_basis"])
        o = old[m["archive_index"]]
        assert sorted(g[u] for u in o["columns"]) == sorted(p["columns"])
        assert sorted(sorted(g[u] for u in orb) for orb in o["column_orbits"]) == sorted(p["coordinate_orbits"])
        matched.add(m["parent_id"])
    assert len(matched) == len(old) == 58
    new = set(parents) - matched
    assert len(new) == 17 and all(parents[k]["automorphism_order"] == 1 for k in new)

    archive = {r["id"]:r for r in load("gate3_benchmark.json")["records"]}
    pilots = {}
    for m in load("gate5_pilots.json")["mappings"]:
        r = reps[m["orbit_key"]]
        c = next(p["columns"] for p in load(m["source_sample"])["codes"] if p["id"] == m["pilot_id"])
        g = expand_map(m["basis_images"])
        assert g[reduce(xor,c)] == r["removed_column"] and sorted(g[u] for u in c) == sorted(r["columns"])
        assert m["orbit_key"] not in pilots
        pilots[m["orbit_key"]] = m["pilot_id"]
    assert set(pilots.values()) == {f"{p}{i:02}" for p in ("R","P") for i in range(1,13)}
    result = load("gate5_results.json")
    latest = {}
    for line in (ROOT/"gate5_attempts.jsonl").read_text().splitlines():
        event = json.loads(line)
        k = event["orbit_key"]
        assert k in reps and reps[k]["parent_id"] == event["parent_id"]
        assert event["attempt"] == latest.get(k,{}).get("attempt",0)+1
        assert k not in latest or latest[k]["status"] in ("TIMEOUT","ERROR")
        assert all(event[f] == result[f] for f in ("solver_sha256","manifest_sha256","mappings_sha256","archive_sha256"))
        latest[k] = event
    for field, file in (("solver_sha256","gate3_walsh"),("manifest_sha256","gate5_manifest.json"),
                        ("mappings_sha256","gate5_pilots.json"),("archive_sha256","gate3_benchmark.json")):
        assert hashlib.sha256((ROOT/file).read_bytes()).hexdigest() == result[field]
    assert len(latest) == len(result["decisions"])
    assert latest == {r["orbit_key"]:r for r in result["decisions"]}
    if any(r["status"] == "SAT" for r in latest.values()):
        sat = next(r for r in latest.values() if r["status"] == "SAT")
        verify_sat(reps[sat["orbit_key"]]["columns"],sat["lift"],sat["orbit_key"])
        print("SAT. Verified both constructions.")
        return
    assert latest.keys() == reps.keys() and result["missing"] == result["unresolved"] == []
    for k,e in latest.items():
        assert e["search_complete"] and e["status"] == "UNSAT"
        if k in pilots:
            assert e["origin"] == "reused" and e["pilot_id"] == pilots[k]
            assert all(e[field] == v for field,v in archive[pilots[k]].items())
        else:
            assert e["origin"] == "fresh" and e["pilot_id"] is None
    g4 = load("gate4_results.json")
    g4cols = {r["orbit_key"]:r["columns"] for r in load("gate4_manifest.json")["representatives"]}
    assert len(g4["decisions"]) == len(g4cols) == 2374 and set(g4cols) == {r["orbit_key"] for r in g4["decisions"]}
    assert all(r["status"] == "UNSAT" and r["search_complete"] for r in g4["decisions"])
    assert all(reduce(xor,c) in c for c in g4cols.values())
    assert all(reduce(xor,r["columns"]) not in r["columns"] for r in reps.values())
    data = dict(verdict="UNSAT",seed_inputs=len(seeds),normalized_extensions=sum(counts.values()),
                projective_parents=len(parents),parent_positions=42*len(parents),puncturing_orbits=len(reps),
                archived_parent_classes=len(matched),additional_parent_classes=len(new),
                archived_parent_orbits=sum(r["parent_id"] in matched for r in reps.values()),
                additional_parent_orbits=sum(r["parent_id"] in new for r in reps.values()),
                completed=len(latest),fresh=len(latest)-len(pilots),reused=len(pilots),unresolved=0,
                missing=0,gate4_disjoint_exclusions=len(g4cols),combined=len(latest)+len(g4cols),
                solver_sha256=result["solver_sha256"],fresh_solver_cpu_seconds=result["fresh_solver_cpu_seconds"],
                batch_wall_seconds=result["batch_wall_seconds"])
    (ROOT/"gate5_audit.json").write_text(json.dumps(data,indent=2)+"\n")
    print(json.dumps(data))


if __name__ == "__main__":
    main()
