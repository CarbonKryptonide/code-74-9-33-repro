"""Gate 8B Step 0: Standalone Reed-Muller RM(3,9)/RM(3,7) & 3-divisibility bounds.

Independently certifies two structural refinements of Gate 8A for the
anisotropic h=7 genus (h=7, G0=-256, t=0) of a projective even [75,9,34]_2 code
(equivalently, a projective doubly-even [78,9,36]_2 code containing a 3-point line):

1. Global real-code bound B3 <= 78 (tightening Gate 8A's formal bound B3 <= 84):
   - In the doubly-even [78,9,36]_2 extension E, f(x) = (wt(x)/4) mod 2 lies in
     RM(3,9), so the indicator g(x) = 1 + f(x) of wt(x) == 0 (mod 8) lies in
     RM(3,9) with g(0) = 1.
   - By Kasami-Tokura (1970) and Ax-McEliece, every nonzero codeword of RM(3,9)
     has weight divisible by 4, and the weights below 128 are {64, 96, 112, 120}.
   - Weight 64 would force supp(g) to be a 6-dimensional linear subspace of E
     with minimum weight >= 40, contradicting the Griesmer bound g_2(6,40) = 80 > 78.
     Weight 512 is impossible since d(E) = 36 < 40 and no [78,9,40]_2 exists.
     Similarly, complementing g gives wt(f) >= 96 (wt(f) = 64 gives a 6-space
     complement with 448 words of wt 0 mod 8, impossible). Hence 96 <= wt(g) <= 416
     and wt(g) is an allowed weight of RM(3,9).
   - Restricting g to H (dim 7) and each of its 3 cosets in E gives 4 codewords
     of RM(3,7). By Ax-McEliece and Kasami-Tokura, every weight in RM(3,7) is a
     multiple of 4 lying in {0, 16, 24, 28} U {32,36,...,96} U {100,104,112,128},
     and on H itself wt(g|_H) cannot be 0 (since g(0)=1) or 128 (no [75,7,40]_2).
   - Combining these RM constraints with Gate 8A's exact moment identity
       1011 - 12*B3 = sum_i i(i-2)(2i-3) h_i + sum_j 2j(j-2)(j-3) n_j
     eliminates B3 in {79, 80, 81, 82, 83, 84} completely, leaving B3 <= 78
     (with a unique aggregate (H, N) distribution at B3 = 78).
   - Since all other 179 genera in Gate 8A have rational LP upper bound
     B3 <= 66967843/876470 < 76.41, B3 <= 78 holds globally for every real
     projective even [75,9,34]_2 code.

2. Exclusion of 18 of the 21 Gate 8A formal integer witnesses in (7,-256,0):
   - Applies the RM(3,9)/RM(3,7) criteria plus the column-multiplicity
     3-divisibility obstruction: if every nonzero codeword of full-support
     [75,7,36]_2 subcode H has weight divisible by 3 (e.g. weights in {36, 48}),
     then for every nonzero column type v of multiplicity m_v, summing weights
     over {x in F_2^7 : x.v = 1} yields 32*(75 + m_v) == 0 (mod 3) => 3 | m_v,
     giving a [25,7,12]_2 code contradicting g_2(7,12) = 26 > 25.
   - Only 3 of the 21 formal witnesses survive (at B3 in {21, 30, 37}).

Usage:
    python gate8b_rm_bounds.py            # generate gate8b_rm_bounds.json
    python gate8b_rm_bounds.py --verify   # independently verify saved JSON
"""

import argparse
import json
from collections import Counter
from fractions import Fraction
from functools import cache
from math import comb
from pathlib import Path

ROOT = Path(__file__).resolve().parent
OUT_FILE = ROOT / "gate8b_rm_bounds.json"
GATE8A_FILE = ROOT / "gate8a_global_joint.json"

# Allowed weights in RM(3, 7): d = 16, 2d = 32, divisibility 2^(ceil(7/3)-1) = 4.
# Below 2d = 32, Kasami-Tokura gives {0, 16, 24, 28}; complement symmetry gives
# {100, 104, 112, 128} above 96.
RM37_ALL = frozenset({0, 16, 24, 28} | set(range(32, 97, 4)) | {100, 104, 112, 128})
# On H, g(0) = 1 => wt >= 16, and no [75,7,40]_2 exists (g_2(7,40) = 80 > 75) => wt != 128.
RM37_H = frozenset(w for w in RM37_ALL if 16 <= w <= 112)

# Allowed weights in RM(3, 9): d = 64, 2d = 128, divisibility 2^(ceil(9/3)-1) = 4.
# Below 128, Kasami-Tokura gives {0, 64, 96, 112, 120}; 0 and 64 are excluded for g
# (g(0)=1 and wt=64 => linear [78,6,40]_2, contradicting g_2(6,40)=80 > 78).
# Likewise 512 and 448 (wt(f)=0 or 64) are excluded: wt(f)=0 => [78,9,40]_2 impossible;
# wt(f)=64 => 448 words of wt 0 mod 8 => at least one 7-coset has > 112 words of wt 0 mod 8
# or H itself has 128, wait: even simpler, 448 = 512 - 64 means f has wt 64, so supp(f) is
# an affine 6-flat (cannot contain 0 since f(0)=0), hence its parallel linear 6-subspace lies
# entirely in supp(g), giving a linear [78,6,40]_2 code — contradiction!
RM39_LOW = frozenset({96, 112, 120})
RM39_ALLOWED = frozenset(
    RM39_LOW
    | set(range(128, 385, 4))
    | {512 - w for w in RM39_LOW}
)


@cache
def K(n: int, i: int, a: int) -> int:
    return sum(
        (-1) ** r * comb(a, r) * comb(n - a, i - r)
        for r in range(max(0, i + a - n), min(a, i) + 1)
    )


def griesmer(k: int, d: int) -> int:
    return sum((d + (1 << i) - 1) >> i for i in range(k))


def verify_moment_identity() -> dict:
    """Algebraically verify 1011 - 12*B3 = sum i(i-2)(2i-3) h_i + sum 2j(j-2)(j-3) n_j."""
    # Moments of (7, -256, 0):
    #   sum h_i = 127, sum i h_i = 57
    #   sum n_j = 384, sum j n_j = 336
    #   sum i^2 h_i + sum j^2 n_j = 831
    lhs_const = 75**2 + 9 * 127 - 48 * 57 + 49 * 384 - 112 * 336
    assert (512 * 75 - lhs_const) == 64 * 831

    def fH(i: int) -> Fraction:
        return Fraction(3 * K(75, 3, 36 + 4 * i), 128) + i * (i - 2) * (2 * i - 3)

    def fN(j: int) -> Fraction:
        return Fraction(3 * K(75, 3, 34 + 4 * j), 128) + 2 * j * (j - 2) * (j - 3)

    cH = fH(0)
    aH = (fH(2) - 2 * fH(1) + cH) / 2
    bH = fH(1) - cH - aH

    cN = fN(0)
    aN = (fN(2) - 2 * fN(1) + cN) / 2
    bN = fN(1) - cN - aN

    assert aH == aN
    for i in range(10):
        assert fH(i) == aH * i * i + bH * i + cH
        assert i * (i - 2) * (2 * i - 3) >= 0
    for j in range(10):
        assert fN(j) == aN * j * j + bN * j + cN
        assert 2 * j * (j - 2) * (j - 3) >= 0

    total = (
        Fraction(3 * K(75, 3, 0), 128)
        + aH * 831
        + bH * 57
        + cH * 127
        + bN * 336
        + cN * 384
    )
    assert total == 1011
    return {
        "constant": 1011,
        "second_moment": 831,
        "griesmer_checks": {
            "g2(6,40)": griesmer(6, 40),
            "g2(7,12)": griesmer(7, 12),
            "g2(7,40)": griesmer(7, 40),
        },
    }


def enumerate_top_b3(b3_min: int = 76, b3_max: int = 84) -> dict:
    """Exhaustively enumerate all (H, N) weight counts in (7,-256,0) passing RM(3,9) & RM(3,7)."""
    n_mod8_sums = frozenset(
        a + b + c for a in RM37_ALL for b in RM37_ALL for c in RM37_ALL
    )
    results = {}
    for b3 in range(b3_max, b3_min - 1, -1):
        budget = 3 * (337 - 4 * b3)
        # Cost coefficients:
        #   H: i=0..6 -> [0, 1, 0, 9, 40, 105, 216]
        #   N: j=0..6 -> [0, 4, 0, 0, 16, 60, 144]
        assert budget < 105, "Extend loop bounds if b3 < 76"
        sols = []
        for h4 in range(budget // 40 + 1):
            for n5 in range((budget - 40 * h4) // 60 + 1):
                rem1 = budget - 40 * h4 - 60 * n5
                for n4 in range(rem1 // 16 + 1):
                    rem2 = rem1 - 16 * n4
                    for h3 in range(rem2 // 9 + 1):
                        rem3 = rem2 - 9 * h3
                        for n1 in range(rem3 // 4 + 1):
                            h1 = rem3 - 4 * n1
                            h_mod8 = 1 + h1 + h3
                            if h_mod8 not in RM37_H:
                                continue
                            num_h2 = 57 - h1 - 3 * h3 - 4 * h4
                            if num_h2 < 0 or num_h2 % 2:
                                continue
                            h2 = num_h2 // 2
                            h0 = 127 - h1 - h2 - h3 - h4
                            if h0 < 0:
                                continue
                            m2_h = h1 + 4 * h2 + 9 * h3 + 16 * h4
                            u = 336 - n1 - 4 * n4 - 5 * n5
                            v = 831 - m2_h - n1 - 16 * n4 - 25 * n5
                            if v - 2 * u < 0 or (v - 2 * u) % 3:
                                continue
                            n3 = (v - 2 * u) // 3
                            if u - 3 * n3 < 0 or (u - 3 * n3) % 2:
                                continue
                            n2 = (u - 3 * n3) // 2
                            n0 = 384 - n1 - n2 - n3 - n4 - n5
                            if n0 < 0:
                                continue
                            n_mod8 = n1 + n3 + n5
                            if n_mod8 not in n_mod8_sums:
                                continue
                            tot_mod8 = h_mod8 + n_mod8
                            if tot_mod8 not in RM39_ALLOWED:
                                continue
                            A = {0: 1}
                            for idx, val in enumerate((h0, h1, h2, h3, h4)):
                                if val:
                                    A[36 + 4 * idx] = val
                            for idx, val in enumerate((n0, n1, n2, n3, n4, n5)):
                                if val:
                                    A[34 + 4 * idx] = val
                            # Verify MacWilliams B0..B3 and nonnegativity of all B_j
                            B = [
                                sum(cnt * K(75, k, w) for w, cnt in A.items())
                                for k in range(76)
                            ]
                            if any(val < 0 or val % 512 != 0 for val in B):
                                continue
                            assert B[0] == 512 and B[1] == 0 and B[2] == 0 and B[3] == 512 * b3
                            # Verify 3-divisibility obstruction on H
                            H_dict = {0: 1, **{36 + 4 * i: v for i, v in enumerate((h0, h1, h2, h3, h4)) if v}}
                            if all(w % 3 == 0 for w in H_dict):
                                continue
                            sols.append(
                                {
                                    "H_mod8": h_mod8,
                                    "N_mod8": n_mod8,
                                    "total_mod8_in_E78": tot_mod8,
                                    "H": {str(k): v for k, v in sorted(H_dict.items())},
                                    "N": {
                                        str(34 + 4 * j): val
                                        for j, val in enumerate((n0, n1, n2, n3, n4, n5))
                                        if val
                                    },
                                }
                            )
        results[str(b3)] = {
            "budget": budget,
            "surviving_count": len(sols),
            "solutions": sols,
        }
    return results


def audit_gate8a_h7_witnesses(gate8a_data: dict) -> dict:
    """Apply RM(3,9), RM(3,7), and 3-divisibility obstructions to all 21 (7,-256,0) witnesses."""
    h7 = [
        w
        for w in gate8a_data["integer_witnesses"]
        if (w["h"], w["g0"], w["t"]) == (7, -256, 0)
    ]
    assert len(h7) == 21
    records = []
    for idx, w in enumerate(h7):
        C = [{int(k): int(v) for k, v in row.items()} for row in w["quotient"]]
        H = C[0]
        A = Counter()
        for row in C:
            for wt, cnt in row.items():
                A[wt] += cnt
        b3 = sum(cnt * K(75, 3, wt) for wt, cnt in A.items()) // 512
        h_mod8 = sum(cnt for wt, cnt in H.items() if wt % 8 == 0)
        c_mod8 = [
            sum(cnt for wt, cnt in row.items() if (wt + 2) % 8 == 0) for row in C[1:]
        ]
        tot_mod8 = h_mod8 + sum(c_mod8)
        obstructions = []
        if all(wt % 3 == 0 for wt in H):
            obstructions.append("H_weights_divisible_by_3_implies_[25,7,12]_contradicting_g2(7,12)=26")
        if h_mod8 not in RM37_H:
            obstructions.append(f"wt(g|_H)={h_mod8}_not_in_RM(3,7)")
        for ci, cm in enumerate(c_mod8, 1):
            if cm not in RM37_ALL:
                obstructions.append(f"wt(g|_C{ci})={cm}_not_in_RM(3,7)")
        if tot_mod8 not in RM39_ALLOWED:
            obstructions.append(f"wt(g)={tot_mod8}_forbidden_in_RM(3,9)_for_[78,9,36]")
        records.append(
            {
                "index": idx,
                "B3": b3,
                "A34": A[34],
                "w_max": max(A),
                "H_weights": sorted(H.keys()),
                "H_mod8": h_mod8,
                "coset_mod8": c_mod8,
                "total_mod8_in_E78": tot_mod8,
                "status": "SURVIVES_RM_AND_DIV3" if not obstructions else "EXCLUDED",
                "obstructions": obstructions,
            }
        )
    excluded = [r for r in records if r["status"] == "EXCLUDED"]
    surviving = [r for r in records if r["status"] != "EXCLUDED"]
    return {
        "total_h7_witnesses": len(records),
        "excluded_count": len(excluded),
        "surviving_count": len(surviving),
        "surviving_B3": [r["B3"] for r in surviving],
        "records": records,
    }


def check_other_genera_b3(gate8a_data: dict) -> dict:
    """Confirm all 179 other genera have rational LP upper bound strictly below 78."""
    others = []
    for e in gate8a_data["envelope"]:
        if not e.get("integer_B3_with_rational_witness"):
            continue
        g = tuple(e["genus"])
        if g == (7, -256, 0):
            continue
        hi = Fraction(e["unconditioned_B3_bounds"][1])
        others.append((hi, g))
    others.sort(reverse=True)
    top_hi, top_g = others[0]
    assert top_hi < 78
    return {
        "max_other_genus": list(top_g),
        "max_other_rational_B3": str(top_hi),
        "max_other_float_B3": round(float(top_hi), 6),
        "all_other_179_genera_below_78": True,
    }


def build() -> dict:
    gate8a_data = json.loads(GATE8A_FILE.read_text(encoding="utf-8"))
    identity = verify_moment_identity()
    top_enum = enumerate_top_b3(76, 84)
    assert all(top_enum[str(b)]["surviving_count"] == 0 for b in range(79, 85))
    assert top_enum["78"]["surviving_count"] == 1
    h7_audit = audit_gate8a_h7_witnesses(gate8a_data)
    assert h7_audit["excluded_count"] == 18 and h7_audit["surviving_B3"] == [21, 30, 37]
    other_genera = check_other_genera_b3(gate8a_data)
    return {
        "format": "gate8b_rm_bounds_v1",
        "theorem_global_B3_upper_bound": 78,
        "moment_identity": identity,
        "other_179_genera_check": other_genera,
        "anisotropic_h7_top_enumeration": top_enum,
        "gate8a_h7_witness_refinement": h7_audit,
    }


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--verify", action="store_true")
    args = ap.parse_args()
    result = build()
    if args.verify:
        saved = json.loads(OUT_FILE.read_text(encoding="utf-8"))
        assert saved == result, "Saved gate8b_rm_bounds.json differs from recomputed result!"
        print(
            f"VERIFIED gate8b_rm_bounds.json: global real-code B3 <= {result['theorem_global_B3_upper_bound']} "
            f"(B3=79..84 all 0 solutions; max other genus {result['other_179_genera_check']['max_other_rational_B3']}); "
            f"Gate 8A h=7 witnesses refined: {result['gate8a_h7_witness_refinement']['excluded_count']}/21 excluded, "
            f"surviving B3={result['gate8a_h7_witness_refinement']['surviving_B3']}."
        )
    else:
        OUT_FILE.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
        print(
            f"WROTE {OUT_FILE}: B3 <= {result['theorem_global_B3_upper_bound']}, "
            f"{result['gate8a_h7_witness_refinement']['excluded_count']}/21 Gate 8A h=7 witnesses excluded."
        )


if __name__ == "__main__":
    main()
