"""Run the integer Walsh certificate search independently of OR-Tools."""

import argparse
import json
import subprocess
from collections import Counter
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path
from time import perf_counter

from gate1 import (
    COLUMNS, V, allowed_weights, automorphism_closure, build_model, classify,
    finish_model, linear_maps, normalized_quadratics, puncture, refined_colors,
    spectral_energy, verify_lift, walsh_inverse, weights,
)


def run(j, command, use_cp_sat):
    start = perf_counter()
    columns = puncture(j)
    b = weights(columns)
    basis, cases = normalized_quadratics(b)
    rows = [[COLUMNS[j], len(cases)]]
    for q in cases:
        domains = [range(1)] + [allowed_weights(b[y], q[y]) for y in V[1:]]
        rows.extend([[values[0] for values in domains], [values[-1] for values in domains]])
    data = "\n".join(" ".join(map(str, row)) for row in rows) + "\n"
    try:
        proc = subprocess.run(command, input=data, text=True, encoding="utf-8",
                              errors="replace", capture_output=True,
                              timeout=298 - (perf_counter() - start))
    except subprocess.TimeoutExpired:
        return {"representative": j, "status": "TIMEOUT", "wall_seconds": perf_counter() - start}
    if proc.returncode == 124:
        return {"representative": j, "status": "TIMEOUT", "wall_seconds": perf_counter() - start}
    if proc.returncode:
        raise RuntimeError(proc.stderr)
    elapsed = perf_counter() - start
    *lines, outcome = proc.stdout.strip().splitlines()
    assert outcome == "ENUMERATED"
    spectra = [tuple(map(int, line.split()[1:])) for line in lines if line.startswith("S ")]
    result = {"representative": j, "modular_wall_seconds": elapsed,
              "normalization_basis": basis, "cases": [
                  dict(zip(("quadratic_case", "mod8", "mod16", "mod32_checks", "spectra"),
                           map(int, line.split()), strict=True))
                  for line in lines if not line.startswith("S ")
              ]}
    assert len(result["cases"]) == len(cases)
    assert sum(c["spectra"] for c in result["cases"]) == len(set(spectra)) == len(spectra)
    assert all(len(a) == 256 and a[0] == 0 for a in spectra)
    energy_histogram = Counter(spectral_energy(a) for a in spectra)
    result["certificate"] = {
        "spectra": len(spectra),
        "energy_histogram": dict(sorted(energy_histogram.items())),
    }
    if use_cp_sat:
        colors = refined_colors(columns)
        automorphisms = list(linear_maps(columns, columns, colors, colors))
        closed = automorphism_closure(spectra, automorphisms) if len(automorphisms) > 1 else spectra
        model, x = build_model(columns, b, automorphisms, closed)
        result.update(finish_model(model, x, j, 295 - (perf_counter() - start)))
        result["residual_automorphism_order"] = len(automorphisms)
        result["solver_spectra"] = len(closed)
    else:
        result["status"] = "UNSAT"
        if energy_histogram[256 * 34]:
            for row in spectra:
                if spectral_energy(row) != 256 * 34:
                    continue
                inverse = walsh_inverse(row)
                if all(value in (0, 256) for value in inverse):
                    result["status"] = "SAT"
                    result["lift"] = verify_lift(j, [v for v in V if inverse[v] == 256])
                    break
    result["wall_seconds"] = perf_counter() - start
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--jobs", type=int, default=1)
    parser.add_argument("--only", type=int, choices=range(42))
    parser.add_argument("--cp-sat", action="store_true")
    parser.add_argument("--check-certificate", type=Path)
    parser.add_argument("--result", type=Path, default=Path("gate1-walsh.json"))
    parser.add_argument("command", nargs=argparse.REMAINDER)
    args = parser.parse_args()
    command = args.command[1:] if args.command[:1] == ["--"] else args.command
    if not command:
        parser.error("supply the command to execute the compiled verifier after --")
    classification = classify()
    representatives = [args.only] if args.only is not None else [
        group["representative"] for group in classification["classes"]
    ]
    expected = {}
    if args.check_certificate:
        expected = json.loads(args.check_certificate.read_text(encoding="utf-8"))
    results = []
    with ThreadPoolExecutor(max_workers=args.jobs) as pool:
        pending = [pool.submit(run, j, command, args.cp_sat)
                   for j in representatives]
        for job in as_completed(pending):
            result = job.result()
            if expected:
                assert result["status"] in ("UNSAT", "INFEASIBLE")
                normalized = json.loads(json.dumps(result["certificate"]))
                assert normalized == expected[str(result["representative"])]
            print(json.dumps(result), flush=True)
            results.append(result)
            results.sort(key=lambda r: r["representative"])
            if args.cp_sat:
                data = {**classification, "solves": results}
            else:
                data = results
            args.result.write_text(json.dumps(data, indent=2) + "\n", encoding="utf-8")
            if "lift" in result:
                for unfinished in pending:
                    unfinished.cancel()
                break


if __name__ == "__main__":
    main()
