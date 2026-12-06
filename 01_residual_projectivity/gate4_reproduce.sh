#!/usr/bin/env bash
# Replay the family in a new workspace-local directory, preserving the original run.
set -eu
cd -- "$(dirname -- "$0")"
replay=$(mktemp -d "$PWD/gate4_replay.XXXXXXXX")
cp -- gate1.py gate2_sample.py gate2_scale.py gate2_verify.py gate2_sample.json \
    gate2_scale.json gate2_sample_ext gate3_driver.py gate3_walsh gate3_build.json \
    gate3_benchmark.json gate4_manifest.py gate4_batch.py gate4_audit.py "$replay/"
printf 'Replay directory: %s\n' "$replay"
cd -- "$replay"
python3 -B gate4_manifest.py
python3 -B gate4_batch.py --jobs 10 --limits 90 600 3600
python3 -B gate4_audit.py
