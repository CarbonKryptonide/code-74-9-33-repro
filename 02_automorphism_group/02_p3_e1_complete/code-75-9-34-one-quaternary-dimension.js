"use strict";

// Each triple gives the degrees in the two blocks and an integer multiplier.
const certificates = [
  {"c":17,"z":1,"mode":null,"rhs":-39540,"rows":[[0,0,-410],[0,1,-160],[0,2,23],[0,21,-1],[1,0,-509],[1,1,-29],[1,24,-17],[2,0,-182],[3,0,-48]]},
  {"c":18,"z":0,"mode":null,"rhs":-3148,"rows":[[0,0,-19183],[0,1,-4667],[0,2,294],[0,3,-11],[0,18,-64],[0,19,-419],[0,20,-944],[1,0,-12825],[1,1,-802],[2,0,-4208],[2,21,-200],[3,0,-1202]]},
  {"c":19,"z":0,"mode":null,"rhs":-2190,"rows":[[0,0,-1863],[0,1,-315],[0,2,73],[0,16,-44],[0,17,-138],[0,18,-72],[1,0,-1281],[1,1,-67],[1,17,-9],[2,0,-383],[2,18,-31],[3,0,-113]]},
  {"c":20,"z":0,"mode":null,"rhs":-27976,"rows":[[0,0,-2007],[0,1,-306],[0,2,77],[0,3,-7],[0,11,-19],[0,14,-229],[0,15,-53],[1,0,-1223],[1,1,-16],[1,14,-16],[1,15,-74],[2,0,-374],[3,0,-80]]},
  {"c":21,"z":0,"mode":null,"rhs":-4848,"rows":[[0,0,-204],[0,1,-37],[0,3,-5],[0,9,-7],[0,12,-63],[1,0,-113],[1,12,-10],[2,0,-35],[3,0,-6]]},
  {"c":17,"z":0,"mode":"pzero","rhs":-1704,"rows":[[0,0,10],[0,2,66],[0,23,-99],[1,0,-657],[1,1,-33],[2,0,-197],[3,0,-66],[17,0,-657]]},
  {"c":17,"z":0,"mode":"gauss","rhs":-18872,"rows":[[0,0,-3813],[0,1,-893],[0,2,87],[0,3,-7],[0,23,-51],[0,24,-143],[1,0,-3152],[1,1,-184],[1,24,-52],[2,0,-976],[3,0,-277],[-1,-1,1788]]}
];

function choose(n, k) {
  if (k < 0 || k > n) return 0n;
  let result = 1n;
  for (let i = 1; i <= k; i++) {
    result = result * BigInt(n + 1 - i) / BigInt(i);
  }
  return result;
}

function krawtchouk(n, degree, weight) {
  let result = 0n;
  for (let j = 0; j <= degree; j++) {
    const sign = BigInt(1 - 2 * (j % 2));
    result += sign * choose(weight, j) * choose(n - weight, degree - j);
  }
  return result;
}

function verify({ c, z, mode, rhs, rows }) {
  const f = 75 - 3 * c;
  const weightedRows = rows.map(([i, j, multiplier]) => {
    const y = BigInt(multiplier);
    if (i === -1 && j === -1) {
      if (mode !== "gauss" || y < 0n) throw Error("Invalid Gauss row");
      return {
        rhs: y,
        value: (w, s) => y * BigInt(2 * ((3 * w + s) / 2 % 2) - 1),
      };
    }
    if (i < 0 || i > c || j < 0 || j > f) throw Error("Invalid degrees");
    let exactCount;
    if (i === 0 && j === 0) exactCount = 1;
    if (i === 1 && j === 0) exactCount = z;
    if ((i === 2 && j === 0) || (i === 0 && (j === 1 || j === 2))) exactCount = 0;
    if (mode === "pzero" && i === c && j === 0) exactCount = 1;
    if (exactCount === undefined && y > 0n) throw Error("Invalid inequality sign");
    return {
      rhs: y * (128n * BigInt(exactCount ?? 0) - choose(c, i) * choose(f, j)),
      value: (w, s) => y * krawtchouk(c, i, w) * krawtchouk(f, j, s),
    };
  });

  const combinedRhs = weightedRows.reduce((sum, row) => sum + row.rhs, 0n);
  if (combinedRhs !== BigInt(rhs) || combinedRhs >= 0n) throw Error("Invalid RHS");
  let tested = 0;
  let minCoefficient = null;
  for (let w = 0; w <= c; w++) {
    for (let s = 0; s <= f; s++) {
      if ((w + s) % 2 !== 0 || 3 * w + s < 34 || 2 * c - w + s < 34) continue;
      tested++;
      const combined = weightedRows.reduce((sum, row) => sum + row.value(w, s), 0n);
      if (combined < 0n) throw Error("Negative coefficient at " + w + "," + s);
      if (minCoefficient === null || combined < minCoefficient) minCoefficient = combined;
    }
  }
  console.log({ c, zeroMovingLabel: z, additionalAssumption: mode, tested,
    minimumCoefficient: String(minCoefficient), combinedRhs: String(combinedRhs) });
}

for (const cert of certificates) {
  verify(cert);
  // For 18 through 21, admitting a zero moving label only strengthens the same inequality.
  if (cert.c >= 18) {
    const movingSingleton = cert.rows.find(([i, j]) => i === 1 && j === 0);
    if (!movingSingleton || movingSingleton[2] >= 0) throw Error("Wrong monotonicity");
    verify({ ...cert, z: 1, rhs: cert.rhs + 128 * movingSingleton[2] });
  }
}
