#!/usr/bin/env bash
# Run all stages with new checkpoints, keeping the recorded batch intact.
set -eu
cd -- "$(dirname -- "$0")"
replay=$(mktemp -d "$PWD/gate5_replay.XXXXXXXX")
cp -- gate1.py gate1-results.json gate2_sample.py gate2_verify.py gate2_scale.py \
    gate2_sample_ext gate2_sample.json gate2_sample_projective.json gate2_sample_projective_scale.json \
    gate3_build.json gate3_benchmark.json gate3_driver.py gate3_walsh \
    gate4_manifest.py gate4_batch.py gate4_audit.py gate4_results.json gate4_manifest.json \
    gate5_generate.py gate5_pilots.py gate5_batch.py gate5_audit.py "$replay/"
printf 'Gate 5 replay directory: %s\n' "$replay"
cd -- "$replay"
python3 -B gate5_generate.py
python3 -B gate5_pilots.py
python3 -B gate5_batch.py --jobs 10 --limits 90 600 3600
python3 -B gate5_audit.py
