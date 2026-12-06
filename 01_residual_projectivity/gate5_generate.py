"""Generate the one-step Grassl parent family, its complete GL actions and puncturings (WSL)."""

import json
from collections import Counter, defaultdict
from functools import lru_cache, reduce
from operator import xor
from pathlib import Path
from time import perf_counter

from gate1 import linear_maps, puncture, refined_colors
from gate2_sample import code_weights, enumerator, project_even, signature
from gate4_manifest import normalized_extensions

ROOT = Path(__file__).resolve().parent
EXPECTED_EXTENSIONS = [5, 3, 11, 16, 5, 22, 4, 5, 2, 4, 2, 11]
colors = lru_cache(None)(refined_colors)


def write(name, value):
    path = ROOT / name
    pending = path.with_suffix(".pending")
    pending.write_text(json.dumps(value, separators=(",", ":")) + "\n", encoding="utf-8")
    pending.replace(path)


def basis_images(mapping):
    return [mapping[1 << bit] for bit in range(8)]


def matching_map(source, target):
    if source == target:
        return tuple(range(256))
    return next(linear_maps(source, target, colors(source), colors(target)), None)


def main():
    start = perf_counter()
    gate1 = json.loads((ROOT / "gate1-results.json").read_text())
    coordinates = [row["representative"] for row in gate1["classes"]]
    assert coordinates == [0, 1, 2, 3, 4, 5, 6, 8, 9, 25, 29, 41]
    seeds, extensions = [], []
    sources = defaultdict(list)
    for j, expected in zip(coordinates, EXPECTED_EXTENSIONS, strict=True):
        punctured = puncture(j)
        seed = project_even(punctured)
        sw = code_weights(seed, 7)
        assert len(seed) == 41 and 0 not in seed and min(sw[1:]) == 18 and all(w % 2 == 0 for w in sw)
        orig_weights = code_weights(punctured, 8)
        assert Counter(w for w in orig_weights if w % 2 == 0) == Counter(sw)
        rows, _, stats = normalized_extensions(seed)
        assert len(rows) == expected
        signatures = set()
        seed_id = f"grassl-D41-{j:02d}"
        for c in sorted(map(tuple, rows.values())):
            residual_weights = code_weights(c, 8)
            assert len(set(c)) == len(c) == 41 and 0 not in c and min(residual_weights[1:]) == 17
            assert project_even(c) == seed
            signatures.add(signature(residual_weights))
            q = reduce(xor, c)
            assert q and q not in c
            parent = tuple(sorted((*c, q)))
            w = code_weights(parent, 8)
            assert min(w[1:]) == 18 and all(weight % 2 == 0 for weight in w)
            ext = dict(extension_id=f"E{len(extensions)+1:03}", seed_id=seed_id,
                       seed_coordinate=j, columns=c, parity_column=q)
            extensions.append(ext)
            sources[parent].append(ext)
        seeds.append(dict(seed_id=seed_id, seed_coordinate=j, columns=seed,
                          source_punctured_columns=punctured, weight_enumerator=dict(enumerator(sw)),
                          normalized_extensions=len(rows), sampling_signatures=len(signatures), **stats))
        print(seed_id, len(rows), len(signatures), flush=True)

    assert len(extensions) == 90 and seeds[5]["sampling_signatures"] == 21
    assert seeds[2]["weight_enumerator"] == seeds[3]["weight_enumerator"]
    assert seeds[8]["weight_enumerator"] == seeds[10]["weight_enumerator"]
    buckets = defaultdict(list)
    parents = []
    for source in sorted(sources):
        w = code_weights(source, 8)
        invariant = enumerator(w)
        for p in buckets[invariant]:
            g = matching_map(source, p["columns"])
            if g is not None:
                break
        else:
            p = dict(parent_id=f"H{len(parents)+1:03}", columns=source, sources=[],
                     weight_enumerator=dict(invariant))
            buckets[invariant].append(p)
            parents.append(p)
            g = tuple(range(256))
        for ext in sources[source]:
            ext.update(parent_id=p["parent_id"], source_to_parent_basis=basis_images(g))
            p["sources"].append(ext["extension_id"])

    representatives = []
    for p in parents:
        c = p["columns"]
        group = list(linear_maps(c, c, colors(c), colors(c)))
        p["automorphisms_on_basis"] = [basis_images(g) for g in group]
        p["automorphism_order"] = len(group)
        unseen = set(c)
        orbits = []
        w = code_weights(c, 8)
        while unseen:
            v = min(unseen)
            orbit = sorted({g[v] for g in group})
            assert v == min(orbit) and set(orbit) <= unseen
            unseen.difference_update(orbit)
            orbits.append(orbit)
            residual = tuple(u for u in c if u != v)
            # Check all 255 nonzero messages on the punctured generator.
            assert min(w[y] - ((y & v).bit_count() & 1) for y in range(1,256)) == 17
            assert len(residual) == len(set(residual)) == 41 and reduce(xor, residual) == v
            representatives.append(dict(parent_id=p["parent_id"], orbit_key=f"{p['parent_id']}:{v:03}",
                                        removed_column=v, orbit_members=orbit, columns=residual))
        p["coordinate_orbits"] = orbits

    archive = json.loads((ROOT / "gate2_sample_projective_scale.json").read_text())["projective_parent_scale"]
    matched = set()
    archive_matches = []
    for i, old in enumerate(archive["computed_parent_classes"]):
        source = tuple(sorted(old["columns"]))
        for p in buckets[enumerator(code_weights(source, 8))]:
            g = matching_map(source, p["columns"])
            if g is not None:
                break
        else:
            raise ValueError(f"Cannot match archived parent {i}")
        assert p["parent_id"] not in matched and old["automorphism_order"] == p["automorphism_order"]
        assert sorted(sorted(g[v] for v in orb) for orb in old["column_orbits"]) == p["coordinate_orbits"]
        archive_matches.append(dict(archive_index=i, parent_id=p["parent_id"],
                                    source_to_parent_basis=basis_images(g)))
        matched.add(p["parent_id"])
    new = [p for p in parents if p["parent_id"] not in matched]
    assert len(matched) == 58 and len(new) == 17
    assert all(len(p["coordinate_orbits"]) == 42 and p["automorphism_order"] == 1 for p in new)
    assert len(parents) == 75 and len(representatives) == 2890
    assert len({r["orbit_key"] for r in representatives}) == 2890
    assert sum(len(r["orbit_members"]) for r in representatives) == 3150
    assert sum(len(p["coordinate_orbits"]) for p in parents if p["parent_id"] in matched) == 2176
    write("gate5_generation.json", dict(seeds=seeds, extensions=extensions, ambient_parent_sets=len(sources),
        map_encoding="Images of basis vectors 1,2,4,8,16,32,64,128 in that order.",
        archived_parent_matches=archive_matches, parents_outside_archive=[p["parent_id"] for p in new]))
    write("gate5_manifest.json", dict(parents=parents, representatives=representatives,
        coordinate_positions=3150, puncturing_orbits=2890))
    print(f"Verified {len(parents)} parents and {len(representatives)} puncturing orbits in {perf_counter()-start:.3f} s.")


if __name__ == "__main__":
    main()
