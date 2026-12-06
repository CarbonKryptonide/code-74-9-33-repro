"""Exact MacWilliams constraints for the Gate 2 residual/lift study."""

from __future__ import annotations

import argparse
import json
from collections import Counter
from functools import lru_cache, reduce
from itertools import combinations
from math import comb
from operator import xor
from pathlib import Path
from time import perf_counter


MAX_PARENT_WEIGHT = 70
REFERENCE_D2_73_8 = "https://www.codetables.de/BKLC/BKLC.php?k=8&n=73&q=2"
REFERENCE_N8_34 = "https://doi.org/10.1109/18.850690"
REFERENCE_D2_41_8 = "https://www.codetables.de/BKLC/BKLC.php?k=8&n=41&q=2"
REFERENCE_D2_41_7 = "https://www.codetables.de/BKLC/BKLC.php?k=7&n=41&q=2"


def griesmer(k, d):
    return sum((d + (1 << i) - 1) // (1 << i) for i in range(k))


@lru_cache(maxsize=None)
def krawtchouk_table(n):
    """Rows indexed by degree, columns by primal weight."""
    return tuple(tuple(
        sum((-1)**h * comb(w, h) * comb(n - w, j - h)
            for h in range(max(0, j - (n - w)), min(j, w) + 1))
        for w in range(n + 1)) for j in range(n + 1))


def dual_enumerator(n, k, primal):
    dual = {}
    for j, row in enumerate(krawtchouk_table(n)):
        numerator = sum(row[w] * a for w, a in primal.items())
        value, remainder = divmod(numerator, 1 << k)
        if remainder or value < 0:
            raise ValueError(f"dual coefficient {j} is not a nonnegative integer")
        dual[j] = value
    return dual


def residual_data(columns):
    columns = tuple(columns)
    if len(columns) != 41 or len(set(columns)) != 41 or not all(0 < c < 256 for c in columns):
        raise ValueError("expected 41 distinct nonzero 8-bit columns")
    weights = tuple(sum((c & y).bit_count() & 1 for c in columns) for y in range(256))
    if min(weights[1:]) != 17:
        raise ValueError("expected a residual of dimension 8 and minimum distance 17")
    parity = reduce(xor, columns)
    assert parity
    residual = dict(sorted(Counter(weights).items()))
    even = {w: a for w, a in residual.items() if w % 2 == 0}
    residual_dual = dual_enumerator(41, 8, residual)
    even_dual = dual_enumerator(41, 7, even)
    assert residual_dual[1] == residual_dual[2] == 0
    assert sum(even.values()) == 128 and min(w for w in even if w) == 18
    even_columns = Counter(min(c, c ^ parity) for c in columns)
    assert even_columns[0] <= 1 and max(even_columns.values()) <= 2
    assert even_dual[1] == even_columns[0]
    assert even_dual[2] == sum(v == 2 for v in even_columns.values())
    return {
        "residual": residual, "even_subcode": even,
        "residual_dual": residual_dual, "even_subcode_dual": even_dual,
        "even_subcode_zero_columns": even_columns[0],
        "even_subcode_duplicate_pairs": even_dual[2],
        "a17": residual[17], "bmax": max(residual),
    }


def allowed_split_weights(b, max_parent_weight=MAX_PARENT_WEIGHT):
    """One representative a<=17 per pair (a,34-a)."""
    if b == 0:
        return (0,)
    return tuple(
        a for a in range(b & 1, 18, 2)
        if 34 <= a + b and 34 - a + b <= max_parent_weight
    )


def _add_macwilliams_row(model, terms, modulus, cap, name):
    """Impose an exact nonnegative divisible sum even when coefficients exceed int64."""
    if not terms:
        return
    # terms are (coefficient, variable, upper bound), including constant terms
    # represented by the constant variable 1.
    magnitude = sum(abs(c) * upper for c, _, upper in terms)
    if magnitude < (1 << 59):
        value = model.new_int_var(0, min(cap, magnitude // modulus), name)
        model.add(sum(c * v for c, v, _ in terms) == modulus * value)
        return

    # The first digit is zero for divisibility. Subsequent digits reproduce
    # the quotient by schoolbook arithmetic with signed carries.
    remaining = list(terms)
    previous = 0
    previous_bound = 0
    quotient_digits = []
    radix = modulus
    place = 1
    index = 0
    while remaining:
        digit_coeffs = [(c % radix, v, ub) for c, v, ub in remaining if c % radix]
        remaining = [(c // radix, v, ub) for c, v, ub in remaining if c // radix]
        # Use the exact remaining signed coefficients at the final place
        # instead of propagating their sign extension indefinitely.
        if index and sum(abs(c) * ub for c, _, ub in digit_coeffs
                         ) + previous_bound < (1 << 58):
            if all(-radix < c < radix for c, _, _ in remaining):
                combined = digit_coeffs + [(radix * c, v, ub) for c, v, ub in remaining]
                quotient_digits.append((place, sum(c * v for c, v, _ in combined) + previous))
                break
        digit = model.new_int_var(0, radix - 1, f"{name}_digit{index}") if index else 0
        carry_bound = (sum(c * ub for c, _, ub in digit_coeffs) + previous_bound) // radix + 1
        carry = model.new_int_var(-carry_bound, carry_bound, f"{name}_carry{index}")
        model.add(sum(c * v for c, v, _ in digit_coeffs) + previous == digit + radix * carry)
        if index:
            quotient_digits.append((place, digit))
            place *= radix
        previous, previous_bound = carry, carry_bound
        radix = 1 << 16
        index += 1
    # The full large rows use a bound implied by MacWilliams normalization.
    # Nonnegativity requires precisely a nonnegative most significant digit.
    model.add(quotient_digits[-1][1] >= 0)
    if cap == 0:
        for _, digit in quotient_digits:
            model.add(digit == 0)


def _univariate(model, a):
    for k, parity in ((8, None), (7, 0)):
        for j, row in enumerate(krawtchouk_table(41)):
            if k == 8:
                cap = (1 << 33) if j > 2 else (1 if j == 0 else 0)
            else:
                cap = 1 << 34
                cap = {0: 1, 1: 1, 2: 20}.get(j, cap)
            terms = [(row[w], v, upper) for w, (v, upper) in a.items()
                     if (parity is None or w % 2 == parity) and row[w]]
            _add_macwilliams_row(model, terms, 1 << k, cap, f"u{k}_{j}")
    model.add(sum(v for w, (v, _) in a.items() if w % 2) == 128)
    model.add(a[17][0] >= 1)
    model.add(a[18][0] >= 1)


def _add_split_row(model, split, i, j, n1=34, n2=41):
    first = krawtchouk_table(n1)[i]
    second = krawtchouk_table(n2)[j]
    terms = [(first[w] * second[b], v, ub) for (w, b), (v, ub) in split.items()
             if first[w] and second[b]]
    cap = 0 if i == 2 and j == 0 else comb(n1, i) * comb(n2, j)
    _add_macwilliams_row(model, terms, 256, cap, f"split_{i}_{j}")


def _bivariate(model, a, max_dual_total=None):
    split = {(0, 0): (1, 1)}
    for b, (count, ub) in a.items():
        if not b or not ub:
            continue
        weights = allowed_split_weights(b)
        for w in weights:
            split[w, b] = model.new_int_var(0, ub, f"pair_{w}_{b}"), ub
        model.add(sum(split[w, b][0] for w in weights) == count)

    for i in range(0, 17, 2):
        for j in range(42):
            if not i or (max_dual_total is not None and i + j > max_dual_total):
                continue  # i=0 follows from the residual dual.
            _add_split_row(model, split, i, j)
    return split


def _build_model(counts=None, split=False, max_dual_total=None):
    from ortools.sat.python import cp_model

    model = cp_model.CpModel()
    if counts is None:
        a = {0: (1, 1), **{w: (model.new_int_var(0, 128, f"a_{w}"), 128)
                           for w in range(17, 42)}}
    else:
        a = {w: (counts.get(w, 0), counts.get(w, 0)) for w in (0, *range(17, 42))}
    _univariate(model, a)
    pairs = _bivariate(model, a, max_dual_total) if split else None
    return model, a, pairs


def _solve(model, time_limit_seconds, workers=1):
    from ortools.sat.python import cp_model

    message = model.validate()
    if message:
        raise ValueError(message)
    solver = cp_model.CpSolver()
    solver.parameters.max_time_in_seconds = time_limit_seconds
    solver.parameters.num_workers = workers
    status = solver.solve(model)
    return solver, solver.status_name(status)


def _solve_with_cuts(model, pairs, limit, workers, n1=34, n2=41):
    """Enforce omitted split rows when a candidate violates the exact transform."""
    end = perf_counter() + limit
    branch_count = 0
    cuts = set()
    while True:
        solver, status = _solve(model, max(0, end - perf_counter()), workers=workers)
        branch_count += solver.num_branches
        if status not in ("OPTIMAL", "FEASIBLE"):
            return solver, status, branch_count, len(cuts)
        values = {(a, b): solver.value(v) for (a, b), (v, _) in pairs.items()
                  if solver.value(v)}
        violations = {(i, j) for i, j, _ in bivariate_violations(values, n1, n2)}
        if not violations:
            return solver, status, branch_count, len(cuts)
        assert not (violations & cuts)
        if perf_counter() >= end:
            return solver, "UNKNOWN", branch_count, len(cuts)
        for i, j in sorted(violations):
            _add_split_row(model, pairs, i, j, n1, n2)
        cuts.update(violations)


def prefilter(columns, time_limit_seconds=1.0, max_dual_total=None):
    """Run the exact necessary tests. UNKNOWN and missing solver both survive."""
    start = perf_counter()
    data = residual_data(columns)
    try:
        model, _, pairs = _build_model(data["residual"], split=True,
                                       max_dual_total=6 if max_dual_total is None else max_dual_total)
    except ImportError:
        return {**data, "bivariate_status": "SOLVER_UNAVAILABLE", "survives": True,
                "bivariate_dual_total_cutoff": max_dual_total,
                "prefilter_wall_seconds": perf_counter() - start}
    remaining = max(0, time_limit_seconds - (perf_counter() - start))
    if max_dual_total is None:
        _, status, branches, cuts = _solve_with_cuts(model, pairs, remaining, workers=1)
        full_validated = status in ("OPTIMAL", "FEASIBLE")
    else:
        solver, status = _solve(model, remaining)
        branches, cuts = solver.num_branches, 0
        full_validated = False
        if status in ("OPTIMAL", "FEASIBLE"):
            full_validated = not bivariate_violations({
                (a, b): solver.value(v) for (a, b), (v, _) in pairs.items() if solver.value(v)
            })
    return {**data, "bivariate_status": status, "survives": status != "INFEASIBLE",
            "bivariate_dual_total_cutoff": max_dual_total,
            "full_bivariate_witness_validated": full_validated,
            "prefilter_wall_seconds": perf_counter() - start,
            "prefilter_branches": branches, "prefilter_cuts": cuts}


def _snapshot(split, limit, max_dual_total=None):
    results = {}
    for label, target in (("a17_min", 17), ("a17_max", 17),
                          ("b33_or_above", None), ("b41", 41)):
        full = split and max_dual_total is None
        model, counts, pairs = _build_model(split=split,
                                           max_dual_total=6 if full else max_dual_total)
        if label == "a17_min":
            model.minimize(counts[target][0])
        elif label == "a17_max":
            model.maximize(counts[target][0])
        elif target is None:
            model.add(sum(counts[w][0] for w in range(33, 42)) >= 1)
        else:
            model.add(counts[target][0] >= 1)
        start = perf_counter()
        if full:
            solver, status, branches, cuts = _solve_with_cuts(model, pairs, limit, workers=4)
        else:
            solver, status = _solve(model, limit, workers=4)
            branches, cuts = solver.num_branches, 0
        r = {"status": status, "wall_seconds": perf_counter() - start,
             "branches": branches, "split_cuts_added": cuts}
        if label.startswith("a17"):
            r["objective_bound"] = solver.best_objective_bound
        if status in ("OPTIMAL", "FEASIBLE"):
            primal = {w: solver.value(v) for w, (v, _) in counts.items() if solver.value(v)}
            dual_enumerator(41, 8, primal)
            dual_enumerator(41, 7, {w: n for w, n in primal.items() if w % 2 == 0})
            r.update(a17=primal[17], bmax=max(primal), a=primal)
            if pairs:
                p = {(a, b): solver.value(v) for (a, b), (v, _) in pairs.items()
                     if solver.value(v)}
                r["split_pairs"] = [[a, b, count] for (a, b), count in p.items()]
                violations = bivariate_violations(p)
                r["violations_of_full_bivariate_system"] = violations
                if max_dual_total is None:
                    assert not violations
        results[label] = r
    return results


def bivariate_violations(pair_counts, n1=34, n2=41):
    issues = []
    for i in range(0, n1 // 2 + 1, 2):
        for j in range(n2 + 1):
            num = sum(krawtchouk_table(n1)[i][a] * krawtchouk_table(n2)[j][b] * count
                      for (a, b), count in pair_counts.items())
            if num < 0 or num % 256 or ((i, j) in ((0, 1), (0, 2), (2, 0)) and num):
                issues.append([i, j, num])
    return issues


def exterior_profiles(m, minimum_rank):
    """All length-m projective exterior weight distributions, with multiplicities in F2^8."""
    profiles = {}
    for rank in range(minimum_rank, m + 1):
        basis = tuple(1 << i for i in range(rank))
        extras = [c for c in range(1, 1 << rank) if c not in basis]
        for addition in combinations(extras, m - rank):
            columns = basis + addition
            counts = Counter(sum((c & y).bit_count() & 1 for c in columns)
                             for y in range(1 << rank))
            expanded = tuple(counts.get(b, 0) << (8 - rank) for b in range(m + 1))
            profiles.setdefault(expanded, columns)
    return profiles


def high_parent_screen(limit, max_dual_total):
    """Screen occurrence of a parent codeword of weight 68 or 70."""
    from ortools.sat.python import cp_model

    results = {}
    for w, rank_bound in ((70, 4), (68, 6)):
        m = 75 - w
        runs = []
        for profile, columns in exterior_profiles(m, rank_bound).items():
            model = cp_model.CpModel()
            pairs = {(0, 0): (1, 1)}
            for b, count in enumerate(profile):
                if count == 0:
                    continue
                weights = [a for a in range(b & 1, w // 2 + 1, 2)
                           if 34 <= a + b and w - a + b <= MAX_PARENT_WEIGHT]
                for a in weights:
                    pairs[a, b] = model.new_int_var(0, count, f"h_{a}_{b}"), count
                model.add(sum(pairs[a, b][0] for a in weights) == count - int(b == 0))
            for i in range(2, w // 2 + 1, 2):
                for j in range(m + 1):
                    if i + j > (8 if max_dual_total is None else max_dual_total):
                        continue
                    _add_split_row(model, pairs, i, j, w, m)
            start = perf_counter()
            if max_dual_total is None:
                solver, status, branches, cuts = _solve_with_cuts(model, pairs, limit, 1, w, m)
            else:
                solver, status = _solve(model, limit)
                branches, cuts = solver.num_branches, 0
            run = {"exterior_columns": columns, "exterior_profile": profile,
                   "status": status, "wall_seconds": perf_counter() - start,
                   "branches": branches, "split_cuts_added": cuts}
            if status in ("OPTIMAL", "FEASIBLE"):
                pairs_a = [(a, b, solver.value(v)) for (a, b), (v, _) in pairs.items()
                           if solver.value(v)]
                run["split_pairs"] = pairs_a
                issues = bivariate_violations({(a, b): value for a, b, value in pairs_a}, w, m)
                run["violations_of_full_bivariate_system"] = issues
                if max_dual_total is None:
                    assert not issues
            runs.append(run)
        results[w] = runs
    return results


def parent_upper_certificate():
    cert = {}
    for w in (72, 74):
        remaining = 75 - w
        needed = 256 * w - w * w
        permitted = 256 * (49 + remaining) - (w - 68)**2
        cert[w] = {"parseval_nonzero_energy": needed,
                   "maximum_permitted_energy": permitted,
                   "energy_deficit_budget": permitted - needed}
    # When w=72 each nonextreme coordinate loses at least 16 in squared
    # energy. The quadratic 1 + (a-b)/2 on the even hyperplane is nonzero at
    # the origin, zero at every saturated nonzero message, and of degree <=2.
    at_72 = cert[72]
    at_72["minimum_loss_at_a_nonextreme_coordinate"] = 16
    at_72["max_support_of_nonzero_quadratic"] = at_72["energy_deficit_budget"] // 16 + 1
    at_72["min_support_of_nonzero_quadratic"] = 1 << (7 - 2)
    assert at_72["max_support_of_nonzero_quadratic"] < at_72["min_support_of_nonzero_quadratic"]
    assert cert[74]["energy_deficit_budget"] < 0
    return cert


def a17_upper_certificate():
    k = krawtchouk_table(41)
    for w in range(42):
        numerator = 43 * (k[0][w] - k[41][w]) + 7 * (k[1][w] - k[40][w]) + k[2][w] - k[39][w]
        assert numerator == (4 * (w - 23) * (w - 25) if w % 2 else 0)
        assert numerator >= 192 * (w == 17)
    numerator, denominator = 256 * 43, 192
    return {"weight_polynomial": "1_{w odd} (w-23)(w-25)/48",
            "upper_bound_numerator": numerator, "upper_bound_denominator": denominator,
            "integer_upper_bound": numerator // denominator}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--seconds", type=float, default=4)
    parser.add_argument("--max-dual-total", type=int)
    parser.add_argument("--high-weights", action="store_true")
    parser.add_argument("--out", type=Path, default=Path("gate2_macwilliams_results.json"))
    args = parser.parse_args()
    result = {
        "griesmer_8_34": griesmer(8, 34),
        "griesmer_9_36": griesmer(9, 36),
        "known_bounds_sources": [REFERENCE_D2_73_8, REFERENCE_N8_34,
                                 REFERENCE_D2_41_8, REFERENCE_D2_41_7],
        "parent_residual_griesmer": [
            [w, 75 - w, griesmer(8, 34 - w // 2)] for w in range(34, 68, 2)
        ],
        "parent_max_weight_bound": MAX_PARENT_WEIGHT,
        "parent_upper_weight_certificate": parent_upper_certificate(),
        "a17_upper_certificate": a17_upper_certificate(),
    }
    if args.high_weights:
        result["high_weight_screen"] = high_parent_screen(args.seconds, args.max_dual_total)
        result["bivariate_dual_total_cutoff"] = args.max_dual_total
        args.out.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
        for w, runs in result["high_weight_screen"].items():
            print(w, dict(Counter(run["status"] for run in runs)))
        return
    result.update(univariate=_snapshot(False, args.seconds),
                  bivariate_dual_total_cutoff=args.max_dual_total,
                  bivariate=_snapshot(True, args.seconds, args.max_dual_total))
    args.out.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    for key in ("univariate", "bivariate"):
        print(key, {k: {f: run[f] for f in ("status", "a17", "bmax",
                                           "objective_bound", "wall_seconds") if f in run}
                    for k, run in result[key].items()})


if __name__ == "__main__":
    main()
