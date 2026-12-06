"""Time-boxed exact Walsh lift checks and Gate 1/plant regressions."""

import argparse
import json
import math
import os
import random
import subprocess
import tempfile
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from functools import reduce
from operator import xor
from pathlib import Path
from time import perf_counter

ROOT = Path(__file__).resolve().parent
SOURCE = ROOT / "gate2_walsh.cpp"
BINARY = ROOT / "gate2_walsh"
V = range(256)
MASS = 34
ENERGY_TARGET = len(V) * MASS
COUNT_FIELDS = ("quadratic_cases", "mod8", "mod16", "mod32_checks",
                "spectrum_count", "third_value_spectra")


def _launch():
    if os.name == "nt":
        wsl_directory = f"/mnt/{ROOT.drive[0].lower()}{ROOT.as_posix()[2:]}"
        return ["wsl", "-d", "Ubuntu-22.04", "--cd", wsl_directory, "--"]
    return []


def compile_verifier():
    """Compile in the workspace and return the executable launch arguments."""
    if not BINARY.exists() or BINARY.stat().st_mtime_ns < SOURCE.stat().st_mtime_ns:
        with tempfile.TemporaryDirectory(prefix="gate2_build_", dir=ROOT) as stage:
            folder = Path(stage).name
            compiled = f"{folder}/{BINARY.name}"
            subprocess.run(
                [*_launch(), "env", f"TMPDIR={folder}", "g++", "-std=c++20",
                 "-O3", "-march=native", "-Wall", "-Wextra", SOURCE.name, "-o", compiled],
                cwd=ROOT, check=True,
            )
            subprocess.run([*_launch(), "mv", "-f", compiled, BINARY.name], cwd=ROOT, check=True)
    return [*_launch(), f"./{BINARY.name}"]


def weights(columns):
    return tuple(sum((v & y).bit_count() & 1 for v in columns) for y in V)


def _even_basis(parity):
    basis = []
    span = {0}
    for y in V[1:]:
        if (y & parity).bit_count() % 2 or y in span:
            continue
        basis.append(y)
        span |= {u ^ y for u in span}
    return basis


def verify_lift(columns, counts, minimum_distance, projective=True):
    """Rebuild the generator and calculate all 511 weights directly by columns."""
    if len(counts) != 256 or sum(counts) != MASS or min(counts) < 0:
        raise ValueError("invalid lift multiplicities")
    if projective and max(counts) > 1:
        raise ValueError("lift support contains repeated points")
    support = [v for v, n in enumerate(counts) for _ in range(n)]
    lifted = [256 | v for v in support] + list(columns)
    if len(lifted) != 75 or any(v == 0 for v in lifted):
        raise ValueError("invalid length or zero column")
    distribution = Counter(
        sum((v & y).bit_count() & 1 for v in lifted) for y in range(1, 512)
    )
    if min(distribution) < minimum_distance or any(w % 2 for w in distribution):
        raise ValueError("independent 511-word check failed")
    return {
        "codewords_checked": sum(distribution.values()),
        "minimum_distance": min(distribution),
        "maximum_weight": max(distribution),
        "weight_enumerator": dict(sorted(distribution.items())),
        "lift_columns": support,
        "generator": [[(v >> bit) & 1 for v in lifted] for bit in (8, *range(8))],
        "sum_squared_multiplicities": sum(n * n for n in counts),
        "projective": len(set(lifted)) == 75,
    }


def _watchdog_timeout(start, b_max):
    return {"status": "TIMEOUT", "wall_seconds": perf_counter() - start,
            "b_max": b_max, "counts_exhaustive": False, "cpu_seconds": None,
            "energy_histogram": {}, "minimum_energy": None, "minimum_energy_gap": None,
            **dict.fromkeys(COUNT_FIELDS)}


def solve(columns, timeout=30, projective=True, command=None, *,
          minimum_distance=34, fixed_weights=None):
    """Decide a normalized lift, or report incomplete search at the time limit.

    fixed_weights and a lower minimum_distance support conditioned SAT fixtures.
    Production runs use the full projective [41,8,17] residual constraints.
    """
    start = perf_counter()
    columns = tuple(columns)
    if len(columns) != 41 or len(set(columns)) != 41 or any(v not in V[1:] for v in columns):
        raise ValueError("expected 41 distinct nonzero columns in F_2^8")
    if minimum_distance not in range(2, 35, 2):
        raise ValueError("minimum_distance must be even and in [2,34]")
    if not math.isfinite(timeout) or timeout <= 0:
        raise ValueError("timeout must be positive and finite")
    b = weights(columns)
    parity = reduce(xor, columns)
    if min(b[1:]) == 0 or (minimum_distance == 34 and min(b[1:]) != 17):
        raise ValueError("expected rank 8 and, at distance 34, exact residual distance 17")
    basis = _even_basis(parity)
    assert len(basis) == 8 - bool(parity)
    fixed_mod4 = [-1] * len(V)
    for y in basis:
        fixed_mod4[y] = b[y] % 4
    low = [0]
    high = [0]
    fixed = fixed_weights or {}
    for y in V[1:]:
        bottom = max(0, minimum_distance - b[y])
        top = min(MASS, MASS + b[y] - minimum_distance)
        bottom += (b[y] - bottom) % 2
        top -= (top - b[y]) % 2
        if y in fixed:
            value = fixed[y]
            if not bottom <= value <= top or (value - bottom) % 2:
                raise ValueError(f"fixed weight at y={y} violates the model")
            bottom = top = value
        if bottom > top:
            return {"status": "UNSAT", "b_max": max(b), "wall_seconds": perf_counter() - start,
                    "cpu_seconds": 0.0, "reason": f"empty domain at y={y}", "spectrum_count": 0,
                    "energy_histogram": {}, "minimum_energy": None, "minimum_energy_gap": None}
        low.append(bottom)
        high.append(top)
    command = command if command is not None else compile_verifier()
    remaining = timeout - (perf_counter() - start)
    if remaining <= 0:
        return _watchdog_timeout(start, max(b))
    # Give the C++ deadline a short margin to export partial counts. On
    # Windows, the WSL-side watchdog also ends a stalled descendant.
    limit = remaining - min(0.5 * remaining, max(0.25, 0.04 * remaining))
    if os.name == "nt" and command == [*_launch(), f"./{BINARY.name}"]:
        command = [*_launch(), "timeout", f"{remaining:.6f}", f"./{BINARY.name}"]
    lines = [[parity, int(projective), limit], low, high, fixed_mod4]
    payload = "\n".join(" ".join(map(str, line)) for line in lines) + "\n"
    try:
        proc = subprocess.run(command, input=payload, text=True, encoding="utf-8",
                              errors="replace", capture_output=True, cwd=ROOT, timeout=remaining)
    except subprocess.TimeoutExpired:
        return _watchdog_timeout(start, max(b))
    if proc.returncode == 124:
        return _watchdog_timeout(start, max(b))
    if proc.returncode:
        raise RuntimeError(f"Walsh program failed ({proc.returncode})\n{proc.stderr}")
    *rows, status = proc.stdout.splitlines()
    assert status in ("SAT", "UNSAT", "TIMEOUT")
    stats = {}
    histogram = {}
    witness = None
    for line in rows:
        key, *values = line.split()
        if key == "CPU":
            stats["cpu_seconds"] = float(values[0])
        elif key == "COUNTS":
            stats.update(zip(COUNT_FIELDS, map(int, values), strict=True))
        elif key == "ENERGY":
            energy, number = map(int, values)
            histogram[energy] = number
        elif key == "WITNESS":
            witness = tuple(map(int, values))
        else:
            raise RuntimeError(f"unexpected verifier output: {line}")
    assert "cpu_seconds" in stats and sum(histogram.values()) == stats["spectrum_count"]
    minimum = min(histogram, default=None)
    result = {
        "status": status, **stats, "b_max": max(b), "minimum_energy": minimum,
        "minimum_energy_gap": None if minimum is None else minimum - ENERGY_TARGET,
        "energy_histogram": histogram,
        "counts_exhaustive": status == "UNSAT",
    }
    if status == "SAT":
        assert witness is not None
        result["lift"] = verify_lift(columns, witness, minimum_distance, projective)
    result["wall_seconds"] = perf_counter() - start
    return result


def _plant(seed, projective, command, timeout):
    rng = random.Random(seed)
    odd = tuple(v for v in V if v & 1)
    even = tuple(v for v in V[1:] if not v & 1)
    for _ in range(1000):
        # The first row has residual weight 33 and the planted a_1 is 33.
        columns = rng.sample(odd, 33) + rng.sample(even, 8)
        parity = reduce(xor, columns)
        odd_points = rng.sample(odd, 33) if projective else rng.choices(odd, k=33)
        support = odd_points + [parity ^ reduce(xor, odd_points)]
        b = weights(columns)
        if min(b[1:]) == 0:
            continue
        a = weights(support)
        basis = _even_basis(parity)
        shift = next(
            t for t in V if not t & 1
            and all(((t & y).bit_count() & 1) == ((a[y] - b[y]) // 2) % 2 for y in basis)
        )
        support = [v ^ shift for v in support]
        counts = tuple(support.count(v) for v in V)
        if projective or max(counts[0], counts[parity]) > 1:
            break
    else:
        raise AssertionError("could not construct fixture")
    expected = verify_lift(columns, counts, 2, projective)
    distance = expected["minimum_distance"]
    assert distance < 34 and b[1] == 33 and max(b) >= 33
    assert all(v < 256 for v in support) and (projective or expected["sum_squared_multiplicities"] > 34)
    a = weights(support)
    assert a[1] == 33
    # Leave y=1 and additional random coordinates unpinned. In the residue class
    # of the witness, y=1 has {1,17,33} and its upper endpoint must survive.
    free = {1, *rng.sample(list(V[2:]), 63)}
    fixture = solve(columns, timeout, projective, command, minimum_distance=distance,
                    fixed_weights={y: a[y] for y in V[1:] if y not in free})
    assert fixture["status"] == "SAT" and fixture["third_value_spectra"] > 0
    assert Counter(fixture["lift"]["lift_columns"]) == Counter(support)
    return {
        "seed": seed, "projective": projective, "target_distance": distance,
        "b_min": min(b[1:]), "b_max": max(b), "b_1": b[1], "a_1": a[1],
        "fixed_nonzero_coordinates": 255 - len(free), "columns": columns,
        "x_0": counts[0], "x_parity_column": counts[parity],
        **fixture,
    }


def _plant_coincident(command, timeout):
    seed = 20261129
    rng = random.Random(seed)
    for _ in range(10000):
        points = rng.sample(range(1, 256), 40)
        last = reduce(xor, points)
        if last != 0 and last not in points:
            columns = points + [last]
            if all(sum((v >> i) & 1 for v in columns) % 4 == 0 for i in range(8)):
                break
    else:
        raise AssertionError("could not construct even, normalized fixture")
    b = weights(columns)
    assert reduce(xor, columns) == 0 and min(b[1:]) > 0
    expected = verify_lift(columns, (34, *(0 for _ in V[1:])), 2, False)
    distance = expected["minimum_distance"]
    fixture = solve(columns, timeout, False, command, minimum_distance=distance,
                    fixed_weights={y: 0 for y in V[2:]})
    assert fixture["status"] == "SAT" and fixture["lift"]["lift_columns"] == [0] * 34
    return {
        "seed": seed, "projective": False, "target_distance": distance,
        "b_min": min(b[1:]), "b_max": max(b), "b_1": b[1], "a_1": 0,
        "fixed_nonzero_coordinates": 254, "columns": columns,
        "x_0": 34, "x_parity_column": 34, "parity_column_coincident": True,
        **fixture,
    }


def validate(timeout, jobs):
    from gate1 import puncture

    command = compile_verifier()
    expected = json.loads((ROOT / "gate1-certificate.json").read_text(encoding="utf-8"))

    def replay(j):
        entry = solve(puncture(j), timeout, True, command)
        certificate = {"spectra": entry["spectrum_count"],
                       "energy_histogram": {str(k): n for k, n in entry["energy_histogram"].items()}}
        assert entry["status"] == "UNSAT" and certificate == expected[str(j)]
        return {"representative": j, **entry}

    def multiset(j):
        entry = solve(puncture(j), timeout, False, command)
        return {"representative": j, **entry}

    with ThreadPoolExecutor(max_workers=jobs) as executor:
        gate1 = list(executor.map(replay, map(int, expected)))
        gate1_multiset = list(executor.map(multiset, map(int, expected)))
        plants = list(executor.map(
            lambda i: _plant(23 + i, i < 6, command, timeout), range(12)
        ))
    plants.append(_plant_coincident(command, timeout))
    return {"gate1_identical_histograms": gate1, "gate1_multiset": gate1_multiset,
            "planted_lifts": plants}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--validate", action="store_true")
    mode.add_argument("--columns", nargs=41, type=int)
    parser.add_argument("--allow-multiplicity", action="store_true")
    parser.add_argument("--timeout", type=float, default=30)
    parser.add_argument("--jobs", type=int, default=4)
    parser.add_argument("--output", type=Path, default=ROOT / "gate2_verify-validation.json")
    args = parser.parse_args()
    output = args.output.resolve()
    if output.parent != ROOT or not output.name.startswith("gate2_"):
        parser.error("--output must be a gate2_* file in the workspace")
    if args.validate:
        result = validate(args.timeout, args.jobs)
    else:
        result = solve(args.columns, args.timeout, not args.allow_multiplicity)
    output.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    if args.validate:
        print(f"Verified {len(result['gate1_identical_histograms'])} Gate 1 histograms and "
              f"{len(result['planted_lifts'])} planted lifts.")
    else:
        print(json.dumps(result))


if __name__ == "__main__":
    main()
