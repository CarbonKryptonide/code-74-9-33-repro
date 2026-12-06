"""Export all normalized orientation orbits of the four local seeds. Run under WSL."""

import hashlib
import json
import resource
import subprocess
from collections import Counter
from functools import reduce
from operator import xor
from pathlib import Path
from time import perf_counter

from gate2_sample import BIT7, EXTENDER, MESSAGES, code_weights, orientation_problem, project_even
from gate2_scale import automorphisms

ROOT = Path(__file__).resolve().parent
EXPECTED = [(668, 168), (833, 833), (844, 39), (1334, 1334)]


def normalized_extensions(columns):
    left, right, point, parity, base, constraints = orientation_problem(columns)
    payload = [[len(left), len(right), parity, 10000, 120], *constraints]
    raw = subprocess.run([EXTENDER], cwd=ROOT, input="".join(
        " ".join(map(str, row)) + "\n" for row in payload),
        text=True, check=True, capture_output=True, timeout=130)
    *witnesses, summary = raw.stdout.splitlines()
    marker, total, examined, expected, status = summary.split()
    assert marker == "COUNT" and status == "complete"
    assert int(total) == len(witnesses) and int(examined) == int(expected) == 1 << len(left)
    normalized = {}
    for row in witnesses:
        marker, lm, rm, pm = row.split()
        l, r, p = int(lm), int(rm), int(pm)
        assert marker == "S" and p == ((l.bit_count() + r.bit_count() + parity) & 1)
        selected = frozenset([v for i, v in enumerate(left) if (l >> i) & 1] +
                             [v for i, v in enumerate(right) if (r >> i) & 1] + ([point] if p else []))
        assert selected not in normalized
        normalized[selected] = sorted(base + [
            v | (BIT7 if v in selected else 0) for v in (*left, *right, point)])
    return normalized, set(left + right + [point]), dict(
        status=status, left_assignments_completed=int(examined), left_assignments_total=int(expected),
        normalized_odd_rows_total=1 << (len(left) + len(right)))


def mask(points):
    return sum(1 << v for v in points)


def export_seed(seed, archive, pilots, expected):
    cols = sorted(seed["columns"])
    assert len(cols) == 41 and cols.count(0) == 1
    all_rows, free, stats = normalized_extensions(cols)
    singles = {v for v, n in Counter(cols).items() if v and n == 1}
    fixed = sorted(singles - free)
    shifts = {}
    for t in MESSAGES:
        shifted = frozenset(v for v in singles if (t & v).bit_count() & 1)
        key = tuple(v in shifted for v in fixed)
        assert key not in shifts or shifted == shifts[key]
        shifts[key] = shifted
    group = automorphisms(cols)
    pilot_for_orientation = {}
    for p in pilots:
        # The archive stores actual normalized representatives in these same coordinates.
        selected = frozenset(v & 127 for v in p["columns"] if v >= BIT7 and (v & 127) in singles)
        assert all_rows[selected] == sorted(p["columns"]) and selected not in pilot_for_orientation
        pilot_for_orientation[selected] = p["id"]
    seen = set()
    entries = []
    for orientation in sorted(all_rows, key=mask):
        if orientation in seen:
            continue
        orbit = set()
        for g in group:
            mapped = frozenset(g[v] for v in orientation)
            orbit.add(mapped ^ shifts[tuple(v in mapped for v in fixed)])
        assert orientation in orbit and orbit.isdisjoint(seen) and all(m in all_rows for m in orbit)
        bits = sorted(mask(m) for m in orbit)
        assert bits[0] == mask(orientation)
        seen.update(orbit)
        matches = [p for p in orbit if p in pilot_for_orientation]
        assert len(matches) <= 1
        columns = all_rows[orientation]
        assert len(set(columns)) == len(columns) == 41 and min(columns) > 0 and max(columns) < 256
        weights = code_weights(columns, 8)
        assert weights.count(0) == 1 and min(weights[1:]) == 17  # trivial kernel iff rank 8
        assert reduce(xor, columns) == BIT7 and BIT7 in columns
        projected = project_even(columns)
        assert projected.count(0) == 1 and list(projected[1:]) == cols[1:]
        entries.append(dict(seed_id=seed["id"], orbit_key=f"{seed['id']}:{bits[0]:032x}",
                            orbit_size=len(orbit), columns=columns,
                            normalized_member_masks=[f"{m:032x}" for m in bits],
                            pilot_id=pilot_for_orientation[matches[0]] if matches else None,
                            pilot_member_mask=f"{mask(matches[0]):032x}" if matches else None))
    count, classes = expected
    histogram = Counter(r["orbit_size"] for r in entries)
    assert seen == all_rows.keys() and sum(r["orbit_size"] for r in entries) == len(seen) == count
    assert sum(histogram.values()) == classes == archive["exact_classes"]
    assert count == seed["normalized_extensions"] == archive["normalized_extensions"]
    assert dict(histogram) == {int(k): v for k, v in archive["orbit_size_histogram"].items()}
    assert len(group) == archive["automorphism_order"]
    assert len(pilots) == sum(r["pilot_id"] is not None for r in entries)
    return dict(seed_id=seed["id"], seed_columns=cols, normalized_extensions=count,
                exact_orbits=classes, orbit_size_histogram=dict(sorted(histogram.items())),
                automorphism_order=len(group), matched_pilots=len(pilots), **stats), entries


def write_json(name, data):
    out = ROOT / name
    temp = out.with_suffix(".pending")
    temp.write_text(json.dumps(data, separators=(",", ":")) + "\n", encoding="utf8")
    temp.replace(out)


def cpu():
    totals = [resource.getrusage(p) for p in (resource.RUSAGE_SELF, resource.RUSAGE_CHILDREN)]
    return sum(t.ru_utime + t.ru_stime for t in totals)


def main():
    start, start_cpu = perf_counter(), cpu()
    sample = json.loads((ROOT / "gate2_sample.json").read_text())
    scale = json.loads((ROOT / "gate2_scale.json").read_text())
    seeds = sample["seeds"]
    assert [s["id"] for s in seeds] == [f"cyclic-D40-{i:02d}" for i in range(1, 5)]
    assert len(set(tuple(sorted(s["weight_enumerator"].items())) for s in seeds)) == 4
    summary, reps = [], []
    for seed, archived, expected in zip(seeds, scale, EXPECTED, strict=True):
        assert seed["id"] == archived["id"] and archived["status"] == "complete"
        pilots = [r for r in sample["codes"] if r["even_subcode_id"] == seed["id"]]
        s, members = export_seed(seed, archived, pilots, expected)
        print(s["seed_id"], s["normalized_extensions"], s["exact_orbits"], s["matched_pilots"], flush=True)
        summary.append(s)
        reps.extend(members)
    assert len({r["orbit_key"] for r in reps}) == len(reps) == 2374
    assert sorted(r["pilot_id"] for r in reps if r["pilot_id"]) == [f"R{i:02d}" for i in range(13, 49)]
    write_json("gate4_manifest.json", dict(schema=1, seeds=summary, representatives=reps,
        orientation_encoding="Hex bit v = high label on singleton v. Each orbit key uses its minimum numerical mask.",
        source="gate2_sample.json", extender_sha256=hashlib.sha256((ROOT / EXTENDER).read_bytes()).hexdigest()))
    write_json("gate4_generation.json", dict(wall_seconds=perf_counter()-start, cpu_seconds=cpu()-start_cpu,
        command="python3 -B gate4_manifest.py"))


if __name__ == "__main__":
    main()
