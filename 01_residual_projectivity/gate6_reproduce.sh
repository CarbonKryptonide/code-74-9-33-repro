#!/usr/bin/env bash
# From the Time-Boxed workspace under WSL. A fresh replay gets its own directory.
set -euo pipefail
cd -- "$(dirname -- "$0")"
if [[ ${1:-} == --resume ]]; then
    export TMPDIR="$PWD" PYTHONDONTWRITEBYTECODE=1
    python3 -B gate6_orbits.py
    python3 -B gate6_solve.py --jobs 10 --limits 90 600 3600
    python3 -B gate6_audit.py
    python3 -B gate6_report.py
    exit
fi
if [[ $# -gt 0 && ${1:-} != --pilot ]]; then
    echo 'Usage: bash gate6_reproduce.sh [--pilot|--resume]' >&2
    exit 2
fi
replay=$(mktemp -d "$PWD/gate6_replay.XXXXXXXX")
printf '%s\n' "$replay"
cp -- gate1.py gate2_sample.json gate2_sample.py gate2_scale.py gate2_sample_ext \
    gate2_verify.py gate3_driver.py gate3_walsh gate3_build.json gate4_manifest.py gate4_manifest.json \
    gate4_results.json gate4_batch.py gate4_audit.py gate5_audit.json \
    gate6_catalog.py gate6_exchange.cpp gate6_switch.cpp gate6_switch.py \
    gate6_complete_catalog.py gate6_orbits.py gate6_solve.py gate6_audit.py gate6_report.py \
    gate6_parent_check.py gate6_check_generation.py "$replay/"
cd -- "$replay"
export TMPDIR="$PWD" PYTHONDONTWRITEBYTECODE=1
g++ -O3 -march=native -std=c++20 gate6_exchange.cpp -o gate6_exchange
python3 -B gate6_catalog.py
python3 -B gate6_switch.py
python3 -B gate6_complete_catalog.py
python3 -B gate6_catalog.py
python3 -B gate6_orbits.py --fifth
python3 -B gate6_parent_check.py
python3 -B gate6_solve.py --seed explicit-05 --jobs 10
if [[ ${1:-} == --pilot ]]; then exit 0; fi
python3 -B gate6_orbits.py
python3 -B gate6_check_generation.py
python3 -B gate6_solve.py --jobs 10 --limits 90 600 3600
python3 -B gate6_audit.py
python3 -B gate6_report.py
