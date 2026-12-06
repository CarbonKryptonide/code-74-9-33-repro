"""Serialize Walsh lift domains and run one fresh verifier process per call."""

import math
import subprocess
from functools import reduce
from operator import xor
from time import perf_counter

from gate2_verify import COUNT_FIELDS, ENERGY_TARGET, MASS, ROOT, V, _even_basis, _launch, verify_lift, weights


def make_payload(columns, timeout, projective=True, minimum_distance=34, fixed_weights=None):
    """Return the exact stdin consumed by either C++ implementation."""
    columns = tuple(columns)
    if len(columns) != 41 or len(set(columns)) != 41 or any(v not in V[1:] for v in columns):
        raise ValueError("expected 41 distinct nonzero residual columns")
    if minimum_distance not in range(2, 35, 2) or not math.isfinite(timeout) or timeout <= 0:
        raise ValueError("invalid minimum distance or timeout")
    b = weights(columns)
    if min(b[1:]) == 0 or (minimum_distance == 34 and min(b[1:]) != 17):
        raise ValueError("invalid residual dimension or minimum distance")
    parity = reduce(xor, columns)
    fixed4 = [-1] * len(V)
    for y in _even_basis(parity):
        fixed4[y] = b[y] % 4
    low, high = [0], [0]
    fixed = fixed_weights or {}
    for y in V[1:]:
        bottom = max(0, minimum_distance - b[y])
        top = min(MASS, MASS + b[y] - minimum_distance)
        bottom += (b[y] - bottom) % 2
        top -= (top - b[y]) % 2
        if y in fixed:
            value = fixed[y]
            if value < bottom or value > top or (value - bottom) % 2:
                raise ValueError(f"invalid fixture assignment at y={y}")
            bottom = top = value
        if bottom > top:
            raise ValueError(f"empty domain at y={y}")
        low.append(bottom)
        high.append(top)
    return "".join(" ".join(map(str, row)) + "\n" for row in (
        [parity, int(projective), timeout], low, high, fixed4))


def solve(columns, timeout=30, projective=True, command=None, *, minimum_distance=34, fixed_weights=None):
    """Measure subprocess wall time, excluding Python model setup and witness checks."""
    columns = tuple(columns)
    payload = make_payload(columns, timeout, projective, minimum_distance, fixed_weights)
    command = command if command is not None else [*_launch(), './gate3_walsh']
    start = perf_counter()
    try:
        run = subprocess.run(command, input=payload, cwd=ROOT, text=True, capture_output=True,
                             timeout=timeout + 2, encoding='utf-8', errors='replace')
    except subprocess.TimeoutExpired:
        return {'status': 'TIMEOUT', 'search_complete': False, 'histogram_complete': False,
                'outer_watchdog': True, 'cpu_seconds': None, 'wall_seconds': perf_counter() - start}
    elapsed = perf_counter() - start
    if run.returncode:
        raise RuntimeError(f"Walsh subprocess exited {run.returncode}: {run.stderr}")
    *rows, status = run.stdout.splitlines()
    if status not in ('SAT', 'UNSAT', 'TIMEOUT'):
        raise ValueError(f"unexpected solver status: {status}")
    histogram, stats, witness = {}, {}, None
    for row in rows:
        key, *values = row.split()
        if key == 'CPU':
            stats['cpu_seconds'] = float(values[0])
        elif key == 'COUNTS':
            stats.update(zip(COUNT_FIELDS, map(int, values), strict=True))
        elif key == 'ENERGY':
            energy, number = map(int, values)
            if energy in histogram:
                raise ValueError(f"duplicate histogram row at energy {energy}")
            histogram[energy] = number
        elif key == 'PRUNE':
            stats['pruning'] = dict((k, int(v)) for k, v in (s.split('=') for s in values))
        elif key == 'WITNESS':
            witness = tuple(map(int, values))
        else:
            raise ValueError(f"unexpected verifier output: {row}")
    if 'cpu_seconds' not in stats or sum(histogram.values()) != stats['spectrum_count']:
        raise ValueError("missing CPU timing or inconsistent spectrum count")
    if (status == 'SAT') != (witness is not None):
        raise ValueError("status/witness mismatch")
    full = '--full' in command or any(str(arg).endswith('/gate2_walsh') for arg in command)
    histogram_complete = full and status == 'UNSAT'
    minimum_recorded = min(histogram, default=None)
    result = dict(status=status, **stats, wall_seconds=elapsed,
                  search_complete=(status == 'UNSAT'), histogram_complete=histogram_complete,
                  energy_histogram=histogram, minimum_recorded_energy=minimum_recorded,
                  minimum_energy=minimum_recorded if histogram_complete else None,
                  minimum_energy_gap=(minimum_recorded - ENERGY_TARGET
                                      if histogram_complete and minimum_recorded is not None else None),
                  b_max=max(weights(columns)))
    if witness is not None:
        result['lift'] = verify_lift(columns, witness, minimum_distance, projective)
    return result
