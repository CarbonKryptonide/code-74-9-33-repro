"use strict";

const assert = require("node:assert/strict");

// Each multiplier is for an upper-bound row. Negative multipliers are
// permitted for the exact rows only. The character sum excludes message zero.
const positiveTwist = [
  ["count", -3469], ["even", -484], ["G", -960], ["J", -1005],
  [0, 1, 1010], [0, 2, -53], [0, 3, 8], [0, 21, 3],
  [1, 0, 2874], [1, 1, 173], [1, 24, 226],
  [2, 0, 940], [2, 24, 4], [3, 0, 266],
];
const fewWeightNine = [
  ["count", -39419], ["G", -25106], ["J", 645], ["N99", 47182],
  [0, 1, 11777], [0, 2, 194], [0, 3, 165], [0, 24, -3484],
  [1, 0, 28602], [1, 1, 1548],
  [2, 0, 8533], [2, 24, 350], [3, 0, 1954],
];

function choose(n, k) {
  if (k < 0 || k > n) return 0n;
  let value = 1n;
  for (let i = 1; i <= k; i++) {
    value = value * BigInt(n + 1 - i) / BigInt(i);
  }
  return value;
}

function krawtchouk(n, i, w) {
  let value = 0n;
  for (let j = 0; j <= i; j++) {
    value += BigInt(1 - 2 * (j % 2)) * choose(w, j) * choose(n - w, i - j);
  }
  return value;
}

function sign(value) {
  return BigInt(1 - 2 * (value % 2));
}

function upperBound(row, G, J) {
  const [name, indexOrMultiple, multiple] = row;
  if (typeof name === "number") {
    const i = name;
    const j = indexOrMultiple;
    // The corresponding zero-subset counts vanish by distinct, nonzero
    // columns within each block and by the nonzero sum of the fixed block.
    const exact = (i === 0 && [1, 2, 24].includes(j)) ||
      (j === 0 && [1, 2].includes(i));
    assert(exact || multiple >= 0);
    return BigInt(multiple) * choose(17, i) * choose(24, j);
  }
  const bounds = { count: 127, even: 63, G: G - 1, J: J - 1, N99: 5 };
  assert(Object.hasOwn(bounds, name));
  assert(name !== "N99" || indexOrMultiple >= 0);
  return BigInt(indexOrMultiple) * BigInt(bounds[name]);
}

function binCoefficient(row, w, s) {
  const [name, indexOrMultiple, multiple] = row;
  if (typeof name === "number") {
    return -BigInt(multiple) * krawtchouk(17, name, w) *
      krawtchouk(24, indexOrMultiple, s);
  }
  const q = (3 * w + s) / 2;
  const values = {
    count: 1n, even: BigInt(w % 2 === 0), G: sign(q),
    J: sign(q + w), N99: BigInt(w === 9 && s === 9),
  };
  return BigInt(indexOrMultiple) * values[name];
}

function verify(rows, G, J, expected) {
  const rhs = rows.reduce((sum, row) => sum + upperBound(row, G, J), 0n);
  assert.equal(rhs, BigInt(expected));
  assert(rhs < 0n);
  let bins = 0;
  let minimum = null;
  for (let w = 0; w <= 17; w++) {
    for (let s = 0; s <= 24; s++) {
      if ((w + s) % 2 || 3 * w + s < 34 || s < w) continue;
      const coefficient = rows.reduce((sum, row) => sum + binCoefficient(row, w, s), 0n);
      assert(coefficient >= 0n, `negative coefficient at (${w}, ${s})`);
      if (minimum === null || minimum > coefficient) minimum = coefficient;
      bins++;
    }
  }
  assert.equal(bins, 80);
  console.log({ G, J, rhs: String(rhs), bins, minimum: String(minimum) });
}

for (const [G, rhs] of [[-16, -5386], [-32, -6106], [-64, -7546]]) {
  verify(positiveTwist, G, -G, rhs);
}
// The J coefficient is positive, so J <= 0 gives the same upper bound as J = 0.
verify(fewWeightNine, -16, 0, -22852);
