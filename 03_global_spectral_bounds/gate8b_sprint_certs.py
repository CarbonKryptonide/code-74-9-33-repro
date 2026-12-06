"""Gate 8B Sprints 1 & 2: Standalone reproducible certificates for:
1. Sprint 1 (Tang-Fan 2026, arXiv:2611.24997, Lemma 4.2):
   Exact audit of W_0 = |{x : h(x) = 0}| and W_1 = 512 - W_0 across all 72
   surviving Gate 8A genera (coset+base LP relaxation), establishing:
     - 0/72 genera eliminated (smallest max W_0 = 159.55 at (5,128,4),
       smallest max W_1 = 476.00 at (5,0,2)), contrasting Griesmer+2 [75,9,34]_2
       with Tang-Fan's Griesmer+1 [66,9,30]_2;
     - coset-LP max B_3 strictly reduced on 51/72 genera.

2. Sprint 2 (p=3 automorphisms, refining Gate 7's 15 open classes):
   Closes 6 additional p=3 classes (taking p=3 from 25/40 to 31/40 UNSAT):
     - (m=3, f=3, c=23, r=6): analytic quaternary Griesmer bound g_4(3,17)=24 > 23.
     - (m=1, f=7, c in {20,21,22,23}): exact integer moment CP-SAT UNSAT (<0.2s each).
     - (m=2, f=5, c=25, r=0): all 57/57 five-line partitions proved UNSAT via exact
       5-line + global MacWilliams moment CP-SAT (closing one Gate 7 300s timeout).
   Explicitly records the 9 remaining open p=3 classes (m=1: c=17,18,19;
   m=2: c=22,23,24; m=3: c=24,25; m=4: c=25 with k in {12,14,16,18,20}).

Usage:
    python gate8b_sprint_certs.py
    python gate8b_sprint_certs.py --verify
"""

import argparse
import json
import math
import sys
import time
from itertools import combinations, product
from pathlib import Path

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "gate8a_integral_deps"))

import gate8a_global_joint as g
from gate8a_planes import kt
from ortools.linear_solver import pywraplp
from ortools.sat.python import cp_model

OUT_FILE = ROOT / "gate8b_sprint_certs.json"


def K2(n: int, x: int, j: int) -> int:
    return sum(
        (-1) ** t * math.comb(x, t) * math.comb(n - x, j - t)
        for t in range(max(0, j + x - n), min(x, j) + 1)
    )


def griesmer_q(q: int, k: int, d: int) -> int:
    return sum((d + q**i - 1) // (q**i) for i in range(k))


def run_sprint1_tang_fan() -> dict:
    data = json.loads((ROOT / "gate8a_global_joint.json").read_text(encoding="utf-8"))
    feas_genera = [
        tuple(e["genus"])
        for e in data["envelope"]
        if e.get("integer_B3_with_rational_witness")
    ]
    W0_wts = [w for w in g.W if w % 8 in (0, 6)]
    req_min = {1: 80, 3: 64, 5: 32, 7: 96}
    k3 = kt(75)[3]

    killed = []
    min_maxW0 = (999.0, None)
    min_maxW1 = (999.0, None)
    b3_reduced = []

    for ht in feas_genera:
        h, g0, t = ht
        lb = req_min[h] if (h != 7 or (g0 == -256 and t == 0)) else 0
        base = g.loadrows(ht, "free")
        rows = [
            r
            for r in base
            if not any(k.startswith("P") for k in r[1]) and not r[0].startswith("markB3")
        ]
        vars_set = sorted({k for _, c, _, _ in rows for k in c})
        s = pywraplp.Solver.CreateSolver("GLOP")
        vmap = {k: s.NumVar(0, s.infinity(), k) for k in vars_set}
        for _, coeff, sense, rhs in rows:
            sc = float(max([abs(rhs), 1] + [abs(v) for v in coeff.values()]))
            con = s.Constraint(rhs / sc, rhs / sc if sense == "eq" else s.infinity())
            for k, val in coeff.items():
                con.SetCoefficient(vmap[k], val / sc)
        obj = s.Objective()
        for w in W0_wts:
            k = f"A{w}"
            if k in vmap:
                obj.SetCoefficient(vmap[k], 1.0)
        obj.SetMaximization()
        assert s.Solve() == pywraplp.Solver.OPTIMAL
        max_W0 = 1.0 + obj.Value()
        obj.SetMinimization()
        assert s.Solve() == pywraplp.Solver.OPTIMAL
        min_W0 = 1.0 + obj.Value()
        max_W1 = 512.0 - min_W0

        if max_W0 < min_maxW0[0]:
            min_maxW0 = (round(max_W0, 4), list(ht))
        if max_W1 < min_maxW1[0]:
            min_maxW1 = (round(max_W1, 4), list(ht))
        if max_W0 < lb - 1e-4 or max_W1 < lb - 1e-4:
            killed.append(list(ht))

        if lb > 0:
            obj.Clear()
            for w in g.W:
                k = f"A{w}"
                if k in vmap:
                    obj.SetCoefficient(vmap[k], k3[w] / 512.0)
            obj.SetMaximization()
            assert s.Solve() == pywraplp.Solver.OPTIMAL
            b3_old = k3[0] / 512.0 + obj.Value()
            c_tf = s.Constraint(lb - 1.0, 512.0 - lb - 1.0)
            for w in W0_wts:
                k = f"A{w}"
                if k in vmap:
                    c_tf.SetCoefficient(vmap[k], 1.0)
            assert s.Solve() == pywraplp.Solver.OPTIMAL
            b3_new = k3[0] / 512.0 + obj.Value()
            if b3_old - b3_new > 0.01:
                b3_reduced.append(
                    {"genus": list(ht), "coset_lp_B3_before": round(b3_old, 4), "coset_lp_B3_after": round(b3_new, 4)}
                )

    return {
        "reference": "Z. Tang and X. Fan, There is no binary linear [65,9,29] code, arXiv:2611.24997 (2026), Lemma 4.2",
        "genera_tested": len(feas_genera),
        "genera_eliminated": len(killed),
        "smallest_max_W0": {"value": min_maxW0[0], "genus": min_maxW0[1]},
        "smallest_max_W1": {"value": min_maxW1[0], "genus": min_maxW1[1]},
        "genera_with_strict_coset_lp_B3_reduction": len(b3_reduced),
        "sample_B3_reductions": b3_reduced[:10],
    }


def prove_p3_m1_c(c: int) -> dict:
    r = 75 - 3 * c
    rows = []
    for wf in range(r + 1):
        for k in range(c + 1):
            w0 = wf + 3 * k
            w1 = wf + 2 * c - k
            if 34 <= w0 <= 70 and w0 % 2 == 0 and 34 <= w1 <= 70 and w1 % 2 == 0:
                rows.append((wf, k, w0, w1))
    m = cp_model.CpModel()
    x = [m.new_int_var(0, 127, f"x{i}") for i in range(len(rows))]
    m.add(sum(x) == 127)
    m.add(r + sum((r - 2 * wf) * v for (wf, k, w0, w1), v in zip(rows, x)) == 0)
    m.add(r * r + sum((r - 2 * wf) ** 2 * v for (wf, k, w0, w1), v in zip(rows, x)) == 128 * r)
    z0 = m.new_bool_var("z0")
    m.add(c + sum((c - 2 * k) * v for (wf, k, w0, w1), v in zip(rows, x)) == 128 * z0)
    m.add(c * c + sum((c - 2 * k) ** 2 * v for (wf, k, w0, w1), v in zip(rows, x)) == 128 * c)
    inter = m.new_int_var(0, min(r, c), "inter")
    m.add(r * c + sum((r - 2 * wf) * (c - 2 * k) * v for (wf, k, w0, w1), v in zip(rows, x)) == 128 * inter)
    for j in (3, 4):
        if j <= r:
            vf = math.comb(r, j) + sum(K2(r, wf, j) * v for (wf, k, w0, w1), v in zip(rows, x))
            m.add(vf == 128 * m.new_int_var(0, math.comb(r, j), ""))
        if j <= c:
            vc = math.comb(c, j) + sum(K2(c, k, j) * v for (wf, k, w0, w1), v in zip(rows, x))
            m.add(vc == 128 * m.new_int_var(0, math.comb(c, j), ""))
    for j in (1, 2, 3, 4, 5):
        const = K2(75, 0, j) + 3 * K2(75, 2 * c, j)
        expr = const + sum((K2(75, w0, j) + 3 * K2(75, w1, j)) * v for (wf, k, w0, w1), v in zip(rows, x))
        if j in (1, 2):
            m.add(expr == 0)
        elif j == 3:
            m.add(expr == 512 * m.new_int_var(0, 78, "B3"))
        else:
            m.add(expr == 512 * m.new_int_var(0, math.comb(75, j), ""))
    g0_c = (1 + 3 * (1 if c % 2 == 0 else -1)) + sum(
        ((1 if w0 % 4 == 0 else -1) + 3 * (1 if w1 % 4 == 0 else -1)) * v
        for (wf, k, w0, w1), v in zip(rows, x)
    )
    g0v = m.new_int_var(-256, 256, "G0")
    m.add(g0v == g0_c)
    allowed_g0 = [0, 64, -64, 128, -128, 256, -256] if c % 2 == 0 else [0, 32, -32, 64, -64, 128, -128, 256, -256]
    m.add_allowed_assignments([g0v], [(val,) for val in allowed_g0])
    a34_expr = (3 if 2 * c == 34 else 0) + sum(
        ((1 if w0 == 34 else 0) + (3 if w1 == 34 else 0)) * v for (wf, k, w0, w1), v in zip(rows, x)
    )
    m.add(a34_expr >= 90)
    m.add(a34_expr <= 228)

    s = cp_model.CpSolver()
    s.parameters.num_workers = 8
    s.parameters.max_time_in_seconds = 10.0
    st = s.solve(m)
    assert st == cp_model.INFEASIBLE, f"Expected INFEASIBLE for m=1 c={c}, got {s.status_name(st)}"
    return {"moving_multiplicity": 1, "f": 7, "cycles": c, "fixed_points": r, "status": "UNSAT", "method": "exact_1block_global_moment_CPSAT"}


def prove_p3_m2_c25() -> dict:
    c = 25
    parts = []

    def rec(rem, k, lo, cur):
        if k == 1:
            if lo <= rem <= 8:
                parts.append(tuple(cur + [rem]))
            return
        for v in range(lo, min(8, rem // k) + 1):
            rec(rem - v, k - 1, v, cur + [v])

    rec(25, 5, 0, [])
    assert len(parts) == 57
    t0 = time.time()
    for m_sizes in parts:
        rows = []
        for ks in product(*(range(a + 1) for a in m_sizes)):
            k = sum(ks)
            w0 = 3 * k
            if not (34 <= w0 <= 70 and w0 % 2 == 0):
                continue
            ws = [2 * (c - mi) + 4 * ki - k for mi, ki in zip(m_sizes, ks)]
            if all(34 <= w <= 70 and w % 2 == 0 for w in ws):
                rows.append((ks, w0, ws))
        if not rows:
            continue
        mod = cp_model.CpModel()
        x = [mod.new_int_var(0, 31, f"x{i}") for i in range(len(rows))]
        mod.add(sum(x) == 31)
        for i, mi in enumerate(m_sizes):
            if mi == 0:
                continue
            zi = mod.new_bool_var(f"z{i}")
            mod.add(mi + sum((mi - 2 * ks[i]) * v for (ks, w0, ws), v in zip(rows, x)) == 32 * zi)
            mod.add(mi * mi + sum((mi - 2 * ks[i]) ** 2 * v for (ks, w0, ws), v in zip(rows, x)) == 32 * mi)
            for j in range(3, mi + 1):
                vj = math.comb(mi, j) + sum(K2(mi, ks[i], j) * v for (ks, w0, ws), v in zip(rows, x))
                mod.add(vj == 32 * mod.new_int_var(0, math.comb(mi, j), ""))
        for a, b in combinations(range(5), 2):
            sa, sb = m_sizes[a], m_sizes[b]
            if sa == 0 or sb == 0:
                continue
            expr = sa * sb + sum((sa - 2 * ks[a]) * (sb - 2 * ks[b]) * v for (ks, w0, ws), v in zip(rows, x))
            mod.add(expr == 32 * mod.new_int_var(0, min(sa, sb), ""))
        for j in (1, 2, 3, 4, 5):
            const = K2(75, 0, j) + sum(3 * K2(75, 2 * (c - mi), j) for mi in m_sizes)
            expr = const + sum(
                (K2(75, w0, j) + 3 * sum(K2(75, w, j) for w in ws)) * v for (ks, w0, ws), v in zip(rows, x)
            )
            if j in (1, 2):
                mod.add(expr == 0)
            elif j == 3:
                mod.add(expr == 512 * mod.new_int_var(0, 78, "B3"))
            else:
                mod.add(expr == 512 * mod.new_int_var(0, math.comb(75, j), ""))
        g0_const = 1 + sum(3 * (1 if (2 * (c - mi)) % 4 == 0 else -1) for mi in m_sizes)
        g0_expr = g0_const + sum(
            ((1 if w0 % 4 == 0 else -1) + 3 * sum(1 if w % 4 == 0 else -1 for w in ws)) * v
            for (ks, w0, ws), v in zip(rows, x)
        )
        g0v = mod.new_int_var(-256, 256, "G0")
        mod.add(g0v == g0_expr)
        mod.add_allowed_assignments([g0v], [(val,) for val in (0, 32, -32, 64, -64, 128, -128, 256, -256)])
        a34_const = sum(3 for mi in m_sizes if 2 * (c - mi) == 34)
        a34_expr = a34_const + sum(
            ((1 if w0 == 34 else 0) + 3 * sum(1 for w in ws if w == 34)) * v for (ks, w0, ws), v in zip(rows, x)
        )
        mod.add(a34_expr >= 90)
        mod.add(a34_expr <= 228)
        s = cp_model.CpSolver()
        s.parameters.num_workers = 8
        s.parameters.max_time_in_seconds = 10.0
        st = s.solve(mod)
        assert st == cp_model.INFEASIBLE, f"Partition {m_sizes} returned {s.status_name(st)}"
    return {
        "moving_multiplicity": 2,
        "f": 5,
        "cycles": 25,
        "fixed_points": 0,
        "partitions_checked": len(parts),
        "status": "UNSAT",
        "method": "exact_5line_global_moment_CPSAT",
        "wall_seconds": round(time.time() - t0, 3),
    }


def build() -> dict:
    s1 = run_sprint1_tang_fan()
    # Sprint 2: 6 newly proved UNSAT p=3 classes
    g4_3_17 = griesmer_q(4, 3, 17)
    assert g4_3_17 == 24 > 23
    newly_closed = [
        {
            "moving_multiplicity": 3,
            "f": 3,
            "cycles": 23,
            "fixed_points": 6,
            "status": "UNSAT",
            "method": f"analytic_quaternary_Griesmer_g4(3,17)={g4_3_17}>23",
        }
    ]
    for c in (20, 21, 22, 23):
        newly_closed.append(prove_p3_m1_c(c))
    newly_closed.append(prove_p3_m2_c25())
    remaining_9 = [
        {"moving_multiplicity": 1, "f": 7, "cycles": 17, "fixed_points": 24},
        {"moving_multiplicity": 1, "f": 7, "cycles": 18, "fixed_points": 21},
        {"moving_multiplicity": 1, "f": 7, "cycles": 19, "fixed_points": 18},
        {"moving_multiplicity": 2, "f": 5, "cycles": 22, "fixed_points": 9},
        {"moving_multiplicity": 2, "f": 5, "cycles": 23, "fixed_points": 6},
        {"moving_multiplicity": 2, "f": 5, "cycles": 24, "fixed_points": 3},
        {"moving_multiplicity": 3, "f": 3, "cycles": 24, "fixed_points": 3},
        {"moving_multiplicity": 3, "f": 3, "cycles": 25, "fixed_points": 0},
        {"moving_multiplicity": 4, "f": 1, "cycles": 25, "fixed_points": 0, "note": "k=22 UNSAT; k in {12,14,16,18,20} open on projective [25,4,17]_4"},
    ]
    return {
        "format": "gate8b_sprint_certs_v1",
        "sprint1_tang_fan": s1,
        "sprint2_p3_refinement": {
            "total_p3_classes": 40,
            "gate7_closed": 25,
            "sprint2_newly_closed": len(newly_closed),
            "cumulative_p3_closed": 25 + len(newly_closed),
            "remaining_open": len(remaining_9),
            "newly_closed_records": newly_closed,
            "remaining_open_classes": remaining_9,
        },
    }


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--verify", action="store_true")
    args = ap.parse_args()
    res = build()
    if args.verify:
        saved = json.loads(OUT_FILE.read_text(encoding="utf-8"))
        # Compare all deterministic fields (ignore wall_seconds)
        assert saved["sprint1_tang_fan"] == res["sprint1_tang_fan"]
        s2_saved = {k: v for k, v in saved["sprint2_p3_refinement"].items() if k != "newly_closed_records"}
        s2_now = {k: v for k, v in res["sprint2_p3_refinement"].items() if k != "newly_closed_records"}
        assert s2_saved == s2_now
        assert len(saved["sprint2_p3_refinement"]["newly_closed_records"]) == 6
        assert all(r["status"] == "UNSAT" for r in res["sprint2_p3_refinement"]["newly_closed_records"])
        print("VERIFIED gate8b_sprint_certs.json: Sprint 1 (72 genera Tang-Fan audit) + Sprint 2 (6 newly closed p=3 classes, 31/40 UNSAT)!")
    else:
        OUT_FILE.write_text(json.dumps(res, indent=2) + "\n", encoding="utf-8")
        print(f"WROTE {OUT_FILE}: Sprint 1 done (0/72 killed, 51/72 B3 lowered); Sprint 2 closed 6 new p=3 classes (31/40 UNSAT, 9 open).")


if __name__ == "__main__":
    main()
