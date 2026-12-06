"""Bounded D7 augmentation for Gate 2, with exact weight checks and invariants."""

import argparse
import json
import subprocess
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor
from functools import reduce
from itertools import combinations
from operator import xor
from pathlib import Path
from time import perf_counter

from gate1 import COLUMNS, linear_maps, puncture, refined_colors


ROOT = Path(__file__).resolve().parent
MESSAGES = range(128)
BIT7 = 128
EXTENDER = "./gate2_sample_ext"
PARITY_SUPPORTS = [
    sum(1 << y for y in MESSAGES if (v & y).bit_count() & 1)
    for v in MESSAGES
]


def code_weights(columns, dimension):
    return tuple(sum((y & v).bit_count() & 1 for v in columns)
                 for y in range(1 << dimension))


def enumerator(weights):
    return tuple(sorted(Counter(weights).items()))


def signature(weights):
    minimum_messages = [y for y, b in enumerate(weights) if b == 17]
    lines = sum(weights[a ^ b] == 18 for a, b in combinations(minimum_messages, 2))
    return enumerator(weights), lines


def cyclic_d40_seeds():
    """Build length-40 seeds from length-42 cyclic-orbit unions, without a download."""
    seen = set()
    orbits = []
    for v in range(1, 127):
        if v in seen:
            continue
        orbit = []
        for _ in range(7):
            orbit.append(v)
            v = (v << 1 & 127) | (v >> 6)
        seen.update(orbit)
        orbits.append(orbit)

    # These are the orbits of the same action on the message characters.
    test_messages = [orbit[0] for orbit in orbits] + [127]
    orbit_weights = [tuple(sum((y & v).bit_count() & 1 for v in orbit)
                           for y in test_messages) for orbit in orbits]
    parents = 0
    seen_seeds = set()
    distinct = {}
    for indices in combinations(range(len(orbits)), 6):
        if min(map(sum, zip(*(orbit_weights[i] for i in indices)))) < 19:
            continue
        parents += 1
        columns = tuple(v for i in indices for v in orbits[i])
        weights = code_weights(columns, 7)
        assert min(weights[1:]) == 19
        critical = sum(1 << y for y in MESSAGES if weights[y] == 19)
        parity = reduce(xor, columns, 0)
        for u, v, w in combinations(columns, 3):
            if critical & PARITY_SUPPORTS[u] & PARITY_SUPPORTS[v] & PARITY_SUPPORTS[w]:
                continue
            added = parity ^ u ^ v ^ w
            if not added:
                continue
            seed = tuple(sorted([p for p in columns if p not in (u, v, w)] + [added]))
            if seed in seen_seeds:
                continue
            seen_seeds.add(seed)
            assert len(seed) == 40 and max(Counter(seed).values()) <= 2
            seed_weights = code_weights(seed, 7)
            assert min(seed_weights[1:]) == 18 and not any(b & 1 for b in seed_weights)
            key = enumerator(seed_weights)
            distinct.setdefault(key, {
                "columns": (0, *seed),
                "source": "cyclic-orbit [42,7,19], triple puncturing + parity, append projected zero",
                "cyclic_parent_orbit_representatives": [orbits[i][0] for i in indices],
                "punctured_columns": [u, v, w],
                "inserted_parity_column": added,
            })
    return list(distinct.values()), {
        "cyclic_parent_unions_with_distance_19": parents,
        "distinct_labelled_d40_column_multisets": len(seen_seeds),
        "distinct_d40_weight_enumerators": len(distinct),
    }


def project_even(columns):
    """Encode the column quotient by the nonzero parity vector in seven bits."""
    parity = reduce(xor, columns, 0)
    assert parity
    pivot = parity.bit_length() - 1
    low = (1 << pivot) - 1
    out = []
    for v in columns:
        if (v >> pivot) & 1:
            v ^= parity
        out.append((v & low) | ((v >> 1) & ~low))
    return tuple(sorted(out))


def orientation_problem(columns):
    counts = Counter(columns)
    assert len(columns) == 41 and counts[0] <= 1 and max(counts.values()) <= 2
    even_weights = code_weights(columns, 7)
    assert min(even_weights[1:]) == 18 and not any(b & 1 for b in even_weights)
    duplicate = sorted(v for v, count in counts.items() if count == 2)
    forced = [u | t for u in duplicate for t in (0, BIT7)] + [BIT7] * counts[0]
    # Translations of the odd row by an even row can zero a basis of the
    # singleton coordinates. The duplicates always contain both labels.
    span, fixed, free = {0}, [], []
    for v, count in sorted(counts.items()):
        if v == 0 or count != 1:
            continue
        if v in span:
            free.append(v)
        else:
            fixed.append(v)
            span |= {v ^ u for u in span}
    right_bits = min(16, (len(free) - 1) // 2)
    left_bits = len(free) - 1 - right_bits
    assert 0 <= left_bits <= 22 and 1 <= right_bits <= 16
    left, right, parity_point = free[:left_bits], free[left_bits:-1], free[-1]
    parity = 1 ^ ((len(duplicate) + counts[0]) & 1)
    baseline = len(duplicate) + counts[0]
    constraints = [
        (sum(((y & v).bit_count() & 1) << i for i, v in enumerate(left)),
         sum(((y & v).bit_count() & 1) << i for i, v in enumerate(right)),
         (y & parity_point).bit_count() & 1,
         17 - baseline - sum((y & v).bit_count() & 1 for v in fixed))
        for y in MESSAGES
    ]
    return left, right, parity_point, parity, fixed + forced, constraints


def run_seed(seed, time_limit, output_limit, *, retain_normalized=False):
    left, right, parity_point, parity, base, constraints = orientation_problem(seed["columns"])
    rows = [[len(left), len(right), parity, output_limit, time_limit], *constraints]
    started = perf_counter()
    proc = subprocess.run(
        ["wsl", "-d", "Ubuntu-22.04", "--", EXTENDER], cwd=ROOT, check=True,
        input="\n".join(" ".join(map(str, row)) for row in rows) + "\n",
        text=True, encoding="utf8", errors="replace", capture_output=True, timeout=time_limit + 6,
    )
    elapsed = perf_counter() - started
    *witnesses, count_line = proc.stdout.strip().splitlines()
    marker, total, examined, left_total, status = count_line.split()
    assert marker == "COUNT" and int(total) == len(witnesses)
    unique = {}
    normalized = []
    counts = Counter()
    for line in witnesses:
        marker, l, r, p = line.split()
        assert marker == "S"
        l, r, p = int(l), int(r), int(p)
        columns = tuple(sorted(base + [v | (BIT7 if (l >> i) & 1 else 0)
                                      for i, v in enumerate(left)]
                                    + [v | (BIT7 if (r >> i) & 1 else 0)
                                       for i, v in enumerate(right)]
                                    + [parity_point | (p << 7)]))
        assert len(columns) == len(set(columns)) == 41 and columns[0] > 0
        assert reduce(xor, columns, 0) == BIT7
        assert tuple(v & 127 for v in sorted(columns, key=lambda v: v & 127)) == seed["columns"]
        odd_weights = tuple(17 - t + ((l ^ u).bit_count() + (r ^ v).bit_count() + (p ^ q))
                            for u, v, q, t in constraints)
        assert min(odd_weights) == 17 and all(b & 1 for b in odd_weights)
        weights = seed["weights"] + odd_weights
        counts[max(weights)] += 1
        unique.setdefault(signature(weights), columns)
        if retain_normalized:
            normalized.append(columns)
    stats = {
        "wall_seconds": elapsed,
        "status": status,
        "normalized_extensions": len(witnesses),
        "invariant_distinct_extensions": len(unique),
        "left_assignments_completed": int(examined),
        "left_assignments_total": int(left_total),
        "normalized_odd_rows_total": 1 << (len(left) + len(right)),
        "bmax_distribution_over_normalized_extensions": dict(sorted(counts.items())),
    }
    if retain_normalized:
        return unique, stats, normalized
    return unique, stats


def describe(columns, source, seed_id, key=None):
    w = code_weights(columns, 8)
    assert len(columns) == len(set(columns)) == 41 and 0 not in columns
    assert min(w[1:]) == 17
    parity = reduce(xor, columns, 0)
    even_columns = project_even(columns)
    mul = Counter(even_columns)
    assert parity and mul[0] <= 1 and max(mul.values()) <= 2
    if key is not None:
        assert signature(w) == key
    enum, two_spaces = signature(w)
    return {
        "columns": columns,
        "source": source,
        "even_subcode_id": seed_id,
        "weight_enumerator": dict(enum),
        "a17": dict(enum)[17],
        "bmax": max(w),
        "two_spaces_17_17_18": two_spaces,
        "parity_extension_column": parity,
        "parity_parent_stratum": "one_repeated_pair" if parity in columns else "projective",
        "even_subcode_columns": even_columns,
        "even_subcode_weight_enumerator": dict(enumerator(code_weights(even_columns, 7))),
        "even_subcode_zero_columns": mul[0],
        "even_subcode_double_columns": sum(v == 2 for v in mul.values()),
    }


def sample(parents, seeds, extensions, target):
    unique = {}
    for j in parents:
        columns = puncture(j)
        key = signature(code_weights(columns, 8))
        seed_id = str(j)
        unique[key] = describe(columns, f"Grassl G42 puncture {j}", f"grassl-{seed_id}")
    assert len(unique) == len(parents)
    strata = []
    all_invariants = set(unique)
    for seed, (candidates, _) in zip(seeds, extensions, strict=True):
        by_bmax = defaultdict(list)
        all_invariants.update(candidates)
        for key, columns in sorted(candidates.items()):
            upper = max(w for w, _ in key[0])
            by_bmax[upper].append((key, columns))
        for upper, candidates in sorted(by_bmax.items()):
            strata.append((seed, upper, iter(candidates)))
    # Give each nonempty seed / maximum-weight stratum one draw per round.
    while len(unique) < target and strata:
        next_round = []
        for seed, upper, candidates in strata:
            item = next(candidates, None)
            if item is None:
                continue
            key, columns = item
            if key not in unique:
                source = seed.get("extension_source", seed["source"])
                unique[key] = describe(columns, source, seed["id"], key)
            next_round.append((seed, upper, candidates))
            if len(unique) == target:
                break
        strata = next_round
    codes = [{"id": f"R{i+1:02d}", **record} for i, record in enumerate(unique.values())]
    assert len({(tuple(c["weight_enumerator"].items()), c["two_spaces_17_17_18"]) for c in codes}) == len(codes)
    return codes, len(all_invariants)


def grassl_even_seeds(punctures):
    distinct = {}
    for j in punctures:
        columns = project_even(puncture(j))
        weights = code_weights(columns, 7)
        assert 0 not in columns
        distinct.setdefault(enumerator(weights), {
            "id": f"grassl-D41-{j:02d}",
            "columns": columns,
            "weights": weights,
            "source": f"normalized Grassl puncture {j} D41 odd-row extension",
        })
    return list(distinct.values())


def projective_parent_scale(extensions):
    """Count all puncturing classes of the projective parents already found."""
    parents = {tuple(sorted(COLUMNS))}
    for unique, _ in extensions:
        for columns in unique.values():
            parity = reduce(xor, columns, 0)
            assert parity not in columns
            parents.add(tuple(sorted((*columns, parity))))
    classes = defaultdict(list)
    residual_invariants = set()
    exact_count = 0
    class_records = []
    for columns in sorted(parents):
        weights = code_weights(columns, 8)
        assert len(columns) == len(set(columns)) == 42 and 0 not in columns
        assert min(weights[1:]) == 18 and not any(b & 1 for b in weights)
        for v in columns:
            residual = tuple(b - ((y & v).bit_count() & 1) for y, b in enumerate(weights))
            assert min(residual[1:]) == 17
            residual_invariants.add(signature(residual))
        parent_enum = enumerator(weights)
        colors = refined_colors(columns)
        for known, known_colors in classes[parent_enum]:
            if next(linear_maps(columns, known, colors, known_colors), None) is not None:
                break
        else:
            classes[parent_enum].append((columns, colors))
            automorphisms = list(linear_maps(columns, columns, colors, colors))
            unseen = set(columns)
            orbits = []
            while unseen:
                v = min(unseen)
                orbit = {p[v] for p in automorphisms}
                orbits.append(sorted(orbit))
                unseen -= orbit
            exact_count += len(orbits)
            class_records.append({
                "columns": columns,
                "automorphism_order": len(automorphisms),
                "weight_enumerator": dict(parent_enum),
                "column_orbits": orbits,
            })
    assert exact_count >= len(residual_invariants)
    return {
        "distinct_ambient_parent_column_sets": len(parents),
        "parent_weight_enumerators": len(classes),
        "parent_equivalence_classes": len(class_records),
        "computed_parent_classes": class_records,
        "residual_invariant_distinct_lower_bound": len(residual_invariants),
        "exact_residual_classes_of_these_parents": exact_count,
        "counting_rule": "Parity extension is canonical. Puncturings of different parents are "
                         "inequivalent; puncturings of the same parent correspond to column orbits.",
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--target", type=int, default=48)
    parser.add_argument("--seed-limit", type=int, default=8)
    parser.add_argument("--extension-seconds", type=float, default=30)
    parser.add_argument("--extensions-per-seed", type=int, default=5000)
    parser.add_argument("--jobs", type=int, default=4)
    parser.add_argument("--projective-parents", action="store_true",
                        help="use zero-free Grassl D41 projections and retain novel puncturings")
    parser.add_argument("--puncture-derived-parents", action="store_true",
                        help="count all puncturing classes of the projective parents found")
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    if args.puncture_derived_parents and not args.projective_parents:
        parser.error("--puncture-derived-parents requires --projective-parents")
    started = perf_counter()
    default_name = "gate2_sample_projective.json" if args.projective_parents else "gate2_sample.json"
    output = (args.output or ROOT / default_name).resolve()
    if output.parent != ROOT or not output.name.startswith("gate2_sample"):
        parser.error("output must be a gate2_sample* file in the workspace")
    gate1 = json.loads((ROOT / "gate1-results.json").read_text(encoding="utf-8"))
    parents = [row["representative"] for row in gate1["classes"]]
    assert all(COLUMNS[j] not in puncture(j) for j in parents)
    if args.projective_parents:
        seeds = grassl_even_seeds(parents)
        seed_counts = {"distinct_Grassl_D41_weight_enumerators": len(seeds)}
        design = "zero-free Grassl D41 extensions, retaining puncturings with novel exact invariants"
    else:
        seeds, seed_counts = cyclic_d40_seeds()
        design = (
            "Grassl puncturings plus cyclic D40+zero extension strata; deterministic round-robin "
            "over seed and bmax; not a population probability sample"
        )
    seeds = seeds[:args.seed_limit]
    if not args.projective_parents:
        for i, seed in enumerate(seeds, 1):
            seed["id"] = f"cyclic-D40-{i:02d}"
            seed["weights"] = code_weights(seed["columns"], 7)
            seed["extension_source"] = "normalized D40+zero odd-row extension"
    compiler_temp = ROOT / "gate2_sample_tmp"
    compiler_temp.mkdir(exist_ok=True)
    try:
        subprocess.run(
            ["wsl", "-d", "Ubuntu-22.04", "--", "env", f"TMPDIR=./{compiler_temp.name}", "g++",
             "-O3", "-march=native", "-std=c++20", "-Wall", "-Wextra", "gate2_sample_ext.cpp",
             "-o", "gate2_sample_ext"],
            cwd=ROOT, check=True, timeout=30,
        )
    finally:
        compiler_temp.rmdir()
    print(f"Searching {len(seeds)} distinct D7 weight-enumerator seeds.", flush=True)
    with ThreadPoolExecutor(max_workers=args.jobs) as pool:
        futures = [pool.submit(run_seed, seed, args.extension_seconds, args.extensions_per_seed)
                   for seed in seeds]
        extensions = []
        for seed, job in zip(seeds, futures, strict=True):
            unique, stats = job.result()
            extensions.append((unique, stats))
            print(seed["id"], json.dumps(stats), flush=True)
    if args.projective_parents:
        codes, lower_bound = sample(parents, seeds, extensions, args.target + len(parents))
        codes = codes[len(parents):]
        known_parent = enumerator(code_weights(COLUMNS, 8))
        for i, code in enumerate(codes, 1):
            assert code["parity_parent_stratum"] == "projective"
            code["id"] = f"P{i:02d}"
            parent_weights = code_weights((*code["columns"], code["parity_extension_column"]), 8)
            assert min(parent_weights[1:]) == 18 and not any(b & 1 for b in parent_weights)
            code["parity_parent_weight_enumerator"] = dict(enumerator(parent_weights))
            code["parity_parent_weight_enumerator_matches_grassl"] = enumerator(parent_weights) == known_parent
    else:
        codes, lower_bound = sample(parents, seeds, extensions, args.target)
    data = {
        "schema": 1,
        "distinctness_invariant": [
            "ordinary weight enumerator",
            "two-dimensional subcodes with nonzero weights 17,17,18",
        ],
        "design": design,
        "seed_generation" if args.projective_parents else "cyclic_seed_generation": seed_counts,
        "certified_inequivalent_lower_bound": lower_bound,
        "seeds": [{**{k: v for k, v in seed.items() if k not in ("weights", "extension_source")},
                   "weight_enumerator": dict(enumerator(seed["weights"])), **stats}
                  for seed, (_, stats) in zip(seeds, extensions, strict=True)],
        "codes": codes,
        "wall_seconds": perf_counter() - started,
    }
    if args.puncture_derived_parents:
        scale = projective_parent_scale(extensions)
        data["projective_parent_scale"] = scale
        data["certified_inequivalent_lower_bound"] = scale["exact_residual_classes_of_these_parents"]
        data["wall_seconds"] = perf_counter() - started
    output.write_text(json.dumps(data, indent=2) + "\n", encoding="utf-8")
    print(f"{len(codes)} representatives written; N41 >= {data['certified_inequivalent_lower_bound']}.",
          flush=True)


if __name__ == "__main__":
    main()
