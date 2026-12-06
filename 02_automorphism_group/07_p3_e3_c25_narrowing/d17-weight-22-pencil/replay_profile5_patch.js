"use strict";
// Completeness closure for the 5th valid label profile at (c=25, e=3, d_4=17, w_max=22).
//
// In the d_4=18 branch (z <= 7), the outside-weight-(1,1,2) profile ns=[1,0,1,1,5,5,6,6]
// is excluded by a single-line contradiction on any line joining the two outside points
// where a weight-12 character vanishes (3 + 3 = 6 > 7 - 2 = 5).
// In the d_4=17 branch (z <= 8), that single-line bound tightens to 3 + 3 = 6 = 8 - 2,
// so this profile must be checked explicitly alongside the four profiles in replay.js.
//
// Symmetry check: under GL(3,2) preserving character b_0 = 4, swapping labels 2 <-> 3
// preserves ns=[1,0,1,1,5,5,6,6] identically (swapping inside labels 6 <-> 7, both count 6,
// and fixing inside labels 4, 5, both count 5). Thus the 3 placements of label 0 on the
// normalized coordinate triangle T exhaust all non-equivalent tagsets.

const assert = require("node:assert/strict");
const { generate } = require("./geometry.js");
const { solveLabels } = require("./labels.js");

const profiles = [
  { ns: [1, 0, 1, 1, 5, 5, 6, 6], tagsets: [[0, 2, 3], [2, 0, 3], [2, 3, 0]] },
];

const filter = ({ lineSizes, lines, w, tags }) => {
  const parity = x => (x ^ (x >> 1) ^ (x >> 2)) & 1;
  for (let j = 0; j < lines.length; j++) {
    const l = lines[j], z = lineSizes[j], t = l.filter(i => tags[i] >= 0).length;
    for (let b = 1; b < 4; b++) {
      const u = l.reduce((s, i) => s + (tags[i] >= 0 ? parity(b & tags[i]) : 0), 0);
      if (Math.max(0, Math.ceil((2 * z + w[b] - 16) / 4) - u) +
          Math.max(0, Math.ceil((2 * z + w[b + 4] - 16) / 4) - u) > z - t) return false;
    }
  }
  return true;
};

const generated = generate();
assert.equal(generated.nLeaves, 836895);
assert.equal(generated.reps.length, 8241);
const result = solveLabels({ ...generated, z: 8, profiles, filter, limit: 20000 });
assert.equal(result.length, 1);
assert.equal(result[0].timeouts.length, 0);
assert.equal(result[0].solutions.length, 0);
console.log("PASS profile5 [1,0,1,1,5,5,6,6]:", JSON.stringify(result[0]));
