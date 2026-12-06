#!/bin/sh
set -eu
cd "$(dirname "$0")"
for stage in w22 w20 w18 w16 last; do
 printf '\n=== %s ===\n' "$stage"
 node "$stage/replay.js"
done
