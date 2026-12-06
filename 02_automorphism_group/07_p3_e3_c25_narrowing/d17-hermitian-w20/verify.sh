#!/bin/sh
set -eu
root=$(CDPATH= cd -- "$(dirname "$0")" && pwd)
w=$(mktemp -d)
trap 'rm -rf "$w"' EXIT
cd "$w"
node "$root/direct-input.js" > all.in
node "$root/symmetry.js" > sym.in
c++ -O3 -std=c++17 "$root/geometry-layers.cpp" -o layers
c++ -O3 -std=c++17 "$root/labels.cpp" -o labels
./layers geom < all.in > geometry.log
cmp geometry.log "$root/geometry.expected"
cat geometry.log
./labels 1000000 < all.in > labels.log
cmp labels.log "$root/labels.expected"
awk '/^case /{n++;s+=$6;d+=$8;c+=$10} END{print "case rows",n,"geometry survivors",s,"exhausted",d,"capped",c; if(n!=737 || s!=189018 || d!=s || c)exit 1}' labels.log
tail -n 1 labels.log
