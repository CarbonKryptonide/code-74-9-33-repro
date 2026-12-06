"""Replay one planted projective lift with a strict internal Parseval prune."""

import json
import random

from gate3_driver import ROOT, solve, weights


def main():
    saved = json.loads((ROOT / 'gate2_verify-validation.json').read_text(encoding='utf-8'))
    plant = next(p for p in saved['planted_lifts'] if p['seed'] == 25)
    support = plant['lift']['lift_columns']
    columns = plant['columns']
    values = weights(support)
    order = list(range(2, 256))
    fixed_seed = 26425
    random.Random(fixed_seed).shuffle(order)
    fixed = {y: values[y] for y in sorted(order[:144])}
    options = dict(minimum_distance=plant['target_distance'], fixed_weights=fixed)
    result = solve(columns, 3, **options)
    other = solve(columns, 3, command=['./gate3_walsh', '--full'], **options)
    for run in (result, other):
        assert run['status'] == 'SAT'
        assert run['lift']['lift_columns'] == support
        assert run['lift']['codewords_checked'] == 511
        assert run['lift']['minimum_distance'] == plant['target_distance']
        assert all(w % 2 == 0 for w in run['lift']['weight_enumerator'])
        del run['lift']['generator']
    assert result['pruning']['energy_internal_pruned'] > 0
    record = dict(seed=plant['seed'], fixed_seed=fixed_seed, target_distance=plant['target_distance'],
                  residual_columns=columns, planted_support=support, fixed_values=fixed,
                  pruned=result, full=other)
    (ROOT / 'gate3_verify_branch.json').write_text(json.dumps(record, indent=2) + '\n',
                                                  encoding='utf-8')
    print('SAT in both modes, 511 verified words per mode,', result['pruning'])


if __name__ == '__main__':
    main()
