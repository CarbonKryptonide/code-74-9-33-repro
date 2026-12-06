"""Replay the Gate 1 histogram certificate and Gate 2 planted lifts in Gate 3."""

import argparse
import hashlib
import json
from unittest.mock import patch

import gate2_verify as original
from gate1 import puncture
from gate3_driver import ROOT, _launch, solve


def compare_grassl(expected, timeout, command, full):
    results = []
    for column, certificate in expected.items():
        record = solve(puncture(int(column)), timeout, command=command)
        assert record['status'] == 'UNSAT' and record['search_complete']
        if full:
            assert record['histogram_complete']
            actual = {str(k): v for k, v in record['energy_histogram'].items()}
            assert actual == certificate['energy_histogram']
            assert record['spectrum_count'] == certificate['spectra']
        results.append(dict(column=int(column), **record))
    return results


def replay_plants(timeout, command):
    saved = json.loads((ROOT / 'gate2_verify-validation.json').read_text(encoding='utf-8'))
    records = []
    # Execute the original deterministic fixture builders and their assertions
    # against the new C++ program using the Gate 3 stdout parser. Both fixture
    # construction and the independent generator reconstruction stay unchanged.
    with patch.object(original, 'solve', solve):
        for archived in saved['planted_lifts']:
            if archived.get('parity_column_coincident'):
                result = original._plant_coincident(command, timeout)
            else:
                result = original._plant(archived['seed'], archived['projective'], command, timeout)
            assert result['columns'] == archived['columns']
            assert result['lift']['lift_columns'] == archived['lift']['lift_columns']
            lift = result['lift']
            assert sum(lift['weight_enumerator'].values()) == lift['codewords_checked'] == 511
            assert lift['minimum_distance'] == result['target_distance']
            assert all(w % 2 == 0 for w in lift['weight_enumerator'])
            assert lift['projective'] == result['projective']
            # The columns and support fully specify the generator. Avoid storing
            # a third copy of the same 9-by-75 matrix alongside the Gate 2 archive.
            del lift['generator']
            records.append(result)
    assert len(records) == 13 and sum(r['projective'] for r in records) == 6
    return records


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--timeout', type=float, default=30)
    parser.add_argument('--stage', choices=('full', 'optimized', 'all'), default='all')
    args = parser.parse_args()
    expected = json.loads((ROOT / 'gate1-certificate.json').read_text(encoding='utf-8'))
    assert len(expected) == 12
    command = [*_launch(), './gate3_walsh']
    hashes = {name: hashlib.sha256((ROOT / name).read_bytes()).hexdigest()
              for name in ('gate3_walsh.cpp', 'gate3_walsh')}
    if args.stage in ('full', 'all'):
        full = compare_grassl(expected, args.timeout, [*command, '--full'], full=True)
        path = ROOT / 'gate3_verify_histograms.json'
        path.write_text(json.dumps(dict(sha256=hashes, full_grassl=full), indent=2) + '\n', encoding='utf-8')
        print(f'{len(full)} frozen Grassl spectra counts and full histograms matched.', flush=True)
    if args.stage in ('optimized', 'all'):
        optimized = compare_grassl(expected, args.timeout, command, full=False)
        plants = replay_plants(args.timeout, command)
        path = ROOT / 'gate3_verify_regression.json'
        path.write_text(json.dumps(dict(sha256=hashes, optimized_grassl=optimized, planted_lifts=plants),
                                   indent=2) + '\n', encoding='utf-8')
        print(f'{len(optimized)} optimized Grassl verdicts matched; '
              f'{len(plants)} planted supports recovered with 511 even words each.')


if __name__ == '__main__':
    main()
