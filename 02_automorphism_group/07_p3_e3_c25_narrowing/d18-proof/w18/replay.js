"use strict";

const assert = require("node:assert/strict");
const { runScreens } = require("./geometry-and-screens.js");
const { solveLabels } = require("./labels.js");

const { geometry, outcome } = runScreens();
const results = outcome.flatMap(({ survivors }, orbit) => {
  if (survivors.length === 0) return [];
  const cases = new Map();
  for (const { q, ns, tags } of survivors) {
    const key = ns.join(",");
    if (!cases.has(key)) cases.set(key, []);
    cases.get(key).push({ q, t: tags });
  }
  const profiles = [...cases.keys()].map(key => ({ ns: key.split(",").map(Number) }));
  const results = solveLabels({
    pts: geometry.pts, lines: geometry.lines,
    T: survivors[0].T, cases, profiles, limit: 35000,
  });
  return results.map(result => ({ orbit, ...result }));
});

assert.deepEqual(results.map(r => r.orbit), [1, 2, 6]);
assert.deepEqual(results.map(r => r.ns), Array(3).fill([0, 2, 2, 3, 4, 5, 5, 4]));
assert.deepEqual(results.map(r => r.numSystems), [28224, 2992, 4842]);
assert.deepEqual(results.map(r => r.searched), [3024, 32, 60]);
assert.deepEqual(results.map(r => r.nodesTotal), [99408, 816, 728]);
assert(results.every(r => r.timeouts.length === 0 && r.solutions.length === 0));
console.log(results);
