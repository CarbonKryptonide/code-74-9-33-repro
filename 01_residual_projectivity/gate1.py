"""Exact lift tests for the single-coordinate puncturings of Grassl's G42."""

import argparse
import json
import subprocess
import sys
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor, as_completed
from functools import reduce
from itertools import combinations
from operator import xor
from pathlib import Path
from time import perf_counter


ROWS = (
    (1,0,0,0,0,0,1,0,1,1,1,0,0,1,1,1,0,0,0,0,0,1,0,1,1,1,0,1,1,0,1,0,0,1,0,0,1,0,0,0,0,1),
    (0,1,0,0,0,0,1,0,0,0,0,0,0,1,1,0,1,0,1,1,0,0,0,1,0,1,0,0,0,1,1,0,1,1,1,1,1,0,0,1,0,1),
    (0,0,1,0,0,0,1,0,0,0,1,0,1,0,0,0,0,1,1,0,1,1,1,0,0,1,1,0,1,1,1,0,0,1,1,0,0,1,0,1,1,1),
    (0,0,0,1,0,0,1,0,0,0,1,0,1,0,1,0,0,0,1,0,0,0,1,0,1,0,0,1,1,1,0,1,1,1,0,0,1,1,1,0,0,1),
    (0,0,0,0,1,0,0,0,1,0,0,0,0,0,1,0,0,0,0,0,0,1,1,1,1,0,1,0,1,1,1,1,0,1,1,1,1,1,0,1,0,0),
    (0,0,0,0,0,1,1,0,0,1,1,0,0,0,0,1,1,1,0,0,0,0,1,1,1,1,0,0,1,1,1,1,1,0,0,1,1,0,0,1,1,0),
    (0,0,0,0,0,0,0,1,1,1,1,0,0,0,0,0,0,0,1,1,1,1,1,1,1,1,1,1,0,0,0,0,0,0,0,1,1,1,1,0,0,0),
    (0,0,0,0,0,0,0,0,0,0,0,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,0,0,0,0,0,0,0),
)
V = range(256)
COLUMNS = tuple(sum(bit << i for i, bit in enumerate(column))
                for column in zip(*ROWS, strict=True))
ODD = [tuple(v for v in V if (v & y).bit_count() % 2) for y in V]
MONOMIALS = [v for v in V if 1 <= v.bit_count() <= 2]
QUADRATIC_ROWS = [sum((y & v == v) << i for i, v in enumerate(MONOMIALS)) for y in V]


def puncture(j):
    return COLUMNS[:j] + COLUMNS[j + 1:]


def weights(columns):
    return tuple(sum((v & y).bit_count() % 2 for v in columns) for y in V)


def refined_colors(columns):
    """Isomorphism-invariant refinement on the additive group of F_2^8."""
    points = set(columns)
    colors = [0 if v == 0 else 1 if v in points else 2 for v in V]
    while True:
        signatures = [
            (colors[v], tuple(sorted(Counter((colors[u], colors[u ^ v])
                                             for u in V).items())))
            for v in V
        ]
        palette = {key: i for i, key in enumerate(sorted(set(signatures)))}
        if len(palette) == len(set(colors)):
            return colors
        colors = [palette[key] for key in signatures]


def linear_maps(source, target, source_colors, target_colors):
    """Enumerate GL(8,2) maps carrying one column set onto the other."""
    fibers = defaultdict(list)
    for v, color in enumerate(target_colors):
        fibers[color].append(v)
    if Counter(source_colors) != Counter(target_colors):
        return

    domain_span = [0]
    layers = []
    for _ in range(8):
        v = min(set(V) - set(domain_span), key=lambda u: (
            len(fibers[source_colors[u]]), u
        ))
        new_points = [u ^ v for u in domain_span]
        layers.append(tuple(source_colors[u] for u in new_points))
        domain_span.extend(new_points)

    def visit(image_span, depth):
        if depth == 8:
            mapping = dict(zip(domain_span, image_span))
            permutation = tuple(mapping[v] for v in V)
            if {permutation[v] for v in source} == set(target):
                yield permutation
            return
        layer = layers[depth]
        for v in fibers[layer[0]]:
            if v in image_span:
                continue
            images = [u ^ v for u in image_span]
            if all(target_colors[u] == c for u, c in zip(images, layer)):
                yield from visit(image_span + images, depth + 1)

    yield from visit([0], 0)


def classify():
    assert len(COLUMNS) == len(set(COLUMNS)) == 42 and 0 not in COLUMNS
    parent_weights = weights(COLUMNS)
    assert min(parent_weights[1:]) == 18
    parent_colors = refined_colors(COLUMNS)
    parent_maps = list(linear_maps(COLUMNS, COLUMNS, parent_colors, parent_colors))
    index = {v: j for j, v in enumerate(COLUMNS)}
    parent_orbits = []
    unseen = set(range(42))
    while unseen:
        j = min(unseen)
        orbit = sorted({index[g[COLUMNS[j]]] for g in parent_maps})
        parent_orbits.append(orbit)
        unseen.difference_update(orbit)

    classes = []
    colors = {}
    for orbit in parent_orbits:
        j = orbit[0]
        columns = puncture(j)
        spectrum = weights(columns)
        assert min(spectrum[1:]) == 17
        enumerator = dict(sorted(Counter(spectrum).items()))
        min_pairs = sum(spectrum[y ^ z] == 18
                        for y, z in combinations((y for y in V if spectrum[y] == 17), 2))
        for group in classes:
            if (group["weight_enumerator"] != enumerator
                    or group["two_spaces_17_17_18"] != min_pairs):
                continue
            k = group["representative"]
            for coordinate in (j, k):
                if coordinate not in colors:
                    colors[coordinate] = refined_colors(puncture(coordinate))
            witness = next(linear_maps(columns, puncture(k), colors[j], colors[k]), None)
            if witness is not None:
                group["members"].extend(orbit)
                group["members"].sort()
                group["additional_maps"][j] = [witness[1 << i] for i in range(8)]
                break
        else:
            classes.append({"representative": j, "members": orbit.copy(),
                            "weight_enumerator": enumerator, "two_spaces_17_17_18": min_pairs,
                            "additional_maps": {}})

    return {
        "parent_weight_enumerator": dict(sorted(Counter(parent_weights).items())),
        "parent_automorphism_order": len(parent_maps),
        "parent_orbits": parent_orbits,
        "parent_maps_on_basis": [[g[1 << i] for i in range(8)] for g in parent_maps],
        "classes": classes,
    }


def normalized_quadratics(b):
    """Return all possible (a-b)/2 mod 2 after normalizing by translation."""
    pivots = {}
    even_basis = []
    span = {0}
    for y in V[1:]:
        if b[y] % 2 == 0 and y not in span:
            even_basis.append(y)
            span |= {u ^ y for u in span}
    assert len(even_basis) == 7
    for y in even_basis + [y for y in V[1:] if b[y] == 17]:
        row = QUADRATIC_ROWS[y]
        while row:
            pivot = row.bit_length() - 1
            if pivot not in pivots:
                pivots[pivot] = row
                break
            row ^= pivots[pivot]
    solutions = [0]
    for i in range(len(MONOMIALS)):
        if i in pivots:
            solutions = [s | (((s & pivots[i]).bit_count() % 2) << i) for s in solutions]
        else:
            solutions += [s | (1 << i) for s in solutions]
    return even_basis, [tuple((s & row).bit_count() % 2 for row in QUADRATIC_ROWS)
                        for s in solutions]


def allowed_weights(b, q):
    low = max(0, 34 - b)
    return range(low + (b + 2 * q - low) % 4, min(34, b) + 1, 4)


def build_model(columns, b, automorphisms, spectra=None):
    from ortools.sat.python import cp_model

    model = cp_model.CpModel()
    x = [model.new_bool_var(f"x_{v}") for v in V]
    model.add(sum(x) == 34)
    if spectra is None:
        # Translation can place any selected point at zero. With modular
        # spectra the translation has already been used for normalization.
        model.add(x[0] == 1)
    elif not spectra:
        model.add_bool_or([])
    else:
        spectrum = model.new_int_var(0, len(spectra) - 1, "spectrum")
        model.add_element(spectrum, [spectral_energy(a) for a in spectra], 256 * 34)
    for permutation in automorphisms:
        first = next((v for v in V if permutation[v] != v), None)
        if first is not None:
            # Necessary first comparison for the lexicographically largest
            # indicator in the orbit under the residual code's group.
            model.add(x[first] >= x[permutation[first]])

    for y in V[1:]:
        a = sum(x[v] for v in ODD[y])
        if spectra:
            projected_weight = model.new_int_var(0, 34, f"a_{y}")
            model.add_element(spectrum, [row[y] for row in spectra], projected_weight)
            model.add(projected_weight == a)
        if b[y] == 17:
            model.add(a == 17)
        elif b[y] == 18:
            spin = model.new_bool_var(f"s_{y}")
            model.add(a == 18 - 2 * spin)
        else:
            low = max(0, 34 - b[y])
            high = min(34, b[y])
            low += (b[y] - low) % 2
            high -= (high - b[y]) % 2
            offset = model.new_int_var(0, (high - low) // 2, f"offset_{y}")
            model.add(a == low + 2 * offset)

    parity = reduce(xor, columns)
    for i in range(8):
        literals = [x[v] for v in ODD[1 << i]]
        if not parity & (1 << i):
            literals[0] = ~literals[0]
        model.add_bool_xor(literals)
    return model, x


def spectral_energy(a):
    return sum((34 - 2 * value)**2 for value in a)


def walsh_inverse(a):
    values = [34 - 2 * weight for weight in a]
    for i in range(8):
        step = 1 << i
        for block in range(0, 256, 2 * step):
            for v in range(block, block + step):
                u, w = values[v], values[v + step]
                values[v], values[v + step] = u + w, u - w
    return values


def automorphism_closure(spectra, automorphisms):
    """Preserve all residual automorphisms after imposing the modular table."""
    closure = set()
    for permutation in automorphisms:
        dual = [
            sum(((y & permutation[1 << i]).bit_count() % 2) << i for i in range(8))
            for y in V
        ]
        closure.update(tuple(a[u] for u in dual) for a in spectra)
    return sorted(closure)


def finish_model(model, x, j, limit):
    import ortools
    from ortools.sat.python import cp_model

    validation_error = model.validate()
    if validation_error:
        raise ValueError(validation_error)
    solver = cp_model.CpSolver()
    solver.parameters.num_search_workers = 1
    solver.parameters.max_time_in_seconds = max(0, limit)
    status = solver.solve(model)
    result = {
        "status": solver.status_name(status),
        "solver": f"OR-Tools CP-SAT {ortools.__version__}",
        "branches": solver.num_branches, "conflicts": solver.num_conflicts,
        "solver_wall_seconds": solver.wall_time,
    }
    if status in (cp_model.FEASIBLE, cp_model.OPTIMAL):
        result["lift"] = verify_lift(j, [v for v in V if solver.value(x[v])])
    return result


def verify_lift(j, selected):
    """Rebuild and enumerate the lifted code independently of CP-SAT."""
    assert len(selected) == len(set(selected)) == 34 and set(selected) <= set(V)
    columns = [256 | v for v in selected] + list(puncture(j))
    assert len(columns) == len(set(columns)) == 75 and 0 not in columns
    generator = [[(v >> i) & 1 for v in columns] for i in (8, *range(8))]
    row_masks = [sum(bit << k for k, bit in enumerate(row)) for row in generator]
    spectrum = Counter()
    for message in range(1, 512):
        word = reduce(xor, (row for i, row in enumerate(row_masks) if message & (1 << i)))
        weight = word.bit_count()
        assert weight >= 34 and weight % 2 == 0
        spectrum[weight] += 1
    assert sum(spectrum.values()) == 511 and min(spectrum) == 34
    return {
        "vectors": [[(v >> i) & 1 for i in range(8)] for v in selected],
        "generator": generator,
        "nonzero_weight_enumerator": dict(sorted(spectrum.items())),
        "verified_nonzero_codewords": sum(spectrum.values()),
    }


def solve(j, limit):
    started = perf_counter()
    columns = puncture(j)
    b = weights(columns)
    colors = refined_colors(columns)
    automorphisms = list(linear_maps(columns, columns, colors, colors))
    model, x = build_model(columns, b, automorphisms)
    result = {
        "representative": j,
        **finish_model(model, x, j, limit - (perf_counter() - started)),
        "instance_wall_seconds": perf_counter() - started,
        "residual_automorphism_order": len(automorphisms),
    }
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--classify", action="store_true")
    parser.add_argument("--instance", type=int, choices=range(42))
    parser.add_argument("--result", type=Path, default=Path("gate1-results.json"))
    parser.add_argument("--jobs", type=int, default=1)
    args = parser.parse_args()
    if args.instance is not None:
        print(json.dumps(solve(args.instance, 290)), flush=True)
        return

    started = perf_counter()
    result = classify()
    result["classification_wall_seconds"] = perf_counter() - started
    print(json.dumps(result), flush=True)
    if args.classify:
        return

    def run_instance(j):
        started = perf_counter()
        try:
            run = subprocess.run(
                [sys.executable, str(Path(__file__).resolve()), "--instance", str(j)],
                capture_output=True, text=True, check=True, timeout=300,
            )
            instance = json.loads(run.stdout)
        except subprocess.TimeoutExpired:
            instance = {"representative": j, "status": "TIMEOUT", "branches": None}
        instance["process_wall_seconds"] = perf_counter() - started
        return instance

    result["solves"] = []
    with ThreadPoolExecutor(max_workers=args.jobs) as pool:
        pending = [pool.submit(run_instance, group["representative"])
                   for group in result["classes"]]
        for job in as_completed(pending):
            instance = job.result()
            result["solves"].append(instance)
            result["solves"].sort(key=lambda solved: solved["representative"])
            print(json.dumps(instance), flush=True)
            args.result.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
            if "lift" in instance:
                for unfinished in pending:
                    unfinished.cancel()
                break


if __name__ == "__main__":
    main()
