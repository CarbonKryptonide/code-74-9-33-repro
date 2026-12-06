"""Exact local extension counts for the selected even-subcode seeds."""

import argparse
import json
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from time import perf_counter

from gate2_sample import MESSAGES, code_weights, orientation_problem, run_seed

ROOT = Path(__file__).resolve().parent


def automorphisms(columns):
    multiplicities = Counter(columns)
    colors = [multiplicities[v] for v in MESSAGES]
    while True:
        signatures = [(colors[v], tuple(sorted(Counter(
            (colors[u], colors[u ^ v]) for u in MESSAGES
        ).items()))) for v in MESSAGES]
        palette = {key: i for i, key in enumerate(sorted(set(signatures)))}
        if len(palette) == len(set(colors)):
            break
        colors = [palette[key] for key in signatures]
    fibers = {c: [v for v in MESSAGES if colors[v] == c] for c in set(colors)}
    span = [0]
    layers = []
    for _ in range(7):
        v = min(set(MESSAGES) - set(span), key=lambda u: (len(fibers[colors[u]]), u))
        layer = [u ^ v for u in span]
        layers.append([colors[u] for u in layer])
        span += layer

    def search(images, depth):
        if depth == 7:
            lookup = dict(zip(span, images, strict=True))
            assert Counter(lookup[v] for v in columns) == multiplicities
            yield lookup
            return
        colors_at_layer = layers[depth]
        for v in fibers[colors_at_layer[0]]:
            if v not in images:
                layer = [u ^ v for u in images]
                if all(colors[u] == c for u, c in zip(layer, colors_at_layer, strict=True)):
                    yield from search(images + layer, depth + 1)

    return list(search([0], 0))


def count_seed(seed, seconds, output_limit):
    started = perf_counter()
    columns = tuple(seed["columns"])
    seed = {**seed, "columns": columns, "weights": code_weights(columns, 7)}
    _, stats, normalized = run_seed(seed, seconds, output_limit, retain_normalized=True)
    if stats["status"] != "complete":
        return {"id": seed["id"], **stats, "exact_classes": None}
    cols = seed["columns"]
    left, right, parity_point, _, _, _ = orientation_problem(cols)
    singles = sorted(v for v, n in Counter(cols).items() if v and n == 1)
    fixed = sorted(set(singles) - set(left) - set(right) - {parity_point})
    shifts = {}
    for t in MESSAGES:
        mask = frozenset(v for v in singles if (t & v).bit_count() & 1)
        key = tuple(v in mask for v in fixed)
        if key in shifts:
            assert shifts[key] == mask
        shifts[key] = mask

    group = automorphisms(cols)
    unseen = {frozenset(v & 127 for v in row if v >= 128 and (v & 127) in singles)
              for row in normalized}
    assert len(unseen) == len(normalized)
    orbit_sizes = Counter()
    profiles = Counter()
    base_even = Counter(seed["weights"])
    baseline = 41 - len(singles)
    baseline = (baseline + (0 in cols)) // 2
    while unseen:
        representative = next(iter(unseen))
        orbit = set()
        for g in group:
            mapped = frozenset(g[v] for v in representative)
            orbit.add(mapped ^ shifts[tuple(v in mapped for v in fixed)])
        assert orbit <= unseen
        orbit_sizes[len(orbit)] += 1
        odd_weights = Counter(
            baseline + sum((v in representative) ^ bool((v & y).bit_count() & 1)
                           for v in singles)
            for y in MESSAGES
        )
        profile = base_even + odd_weights
        profiles[tuple(profile.get(w, 0) for w in range(42))] += 1
        unseen.difference_update(orbit)
    return {
        "id": seed["id"], **stats,
        "automorphism_order": len(group),
        "exact_classes": sum(orbit_sizes.values()),
        "orbit_size_histogram": dict(sorted(orbit_sizes.items())),
        "weight_profile_histogram": [[p, n] for p, n in sorted(profiles.items())],
        "total_wall_seconds": perf_counter() - started,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sample", type=Path, default=ROOT / "gate2_sample.json")
    parser.add_argument("--output", type=Path, default=ROOT / "gate2_scale.json")
    parser.add_argument("--seconds", type=float, default=15)
    parser.add_argument("--extensions", type=int, default=10000)
    parser.add_argument("--jobs", type=int, default=4)
    args = parser.parse_args()
    source, output = (path.resolve() for path in (args.sample, args.output))
    if any(path.parent != ROOT or not path.name.startswith("gate2_")
           for path in (source, output)) or source == output:
        parser.error("sample and output must be different gate2_* files in the workspace")
    seeds = json.loads(source.read_text(encoding="utf-8"))["seeds"]
    with ThreadPoolExecutor(max_workers=args.jobs) as pool:
        results = list(pool.map(lambda seed: count_seed(seed, args.seconds, args.extensions), seeds))
    output.write_text(json.dumps(results, indent=2) + "\n", encoding="utf-8")
    print([(r["id"], r["normalized_extensions"], r["exact_classes"]) for r in results])


if __name__ == "__main__":
    main()
