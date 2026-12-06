"""Gate 8B Step 1a: Exact bottom-up classification of all full-support doubly-even
[75, 7, 36]_2 codes with max column multiplicity <= 4.

Residual chain (100% mathematically complete):
  k=3: [6,3,3]_2 and [7,3,3]_2 (full-support, max_mult <= 4)
  k=4: [11,4,5]_2 (wt 5 from [6,3,3]; g2(4,6)=12>11)
       [12,4,5]_2 (wt 5 from [7,3,3], plus wt 6 from [6,3,3]; g2(4,7)=15>12)
  k=5: [21,5,9]_2 (wt 9 from [12,4,5], plus wt 10 from [11,4,5]; g2(5,11)=23>21)
  k=6: even [39,6,18]_2 (wt 18 from [21,5,9]; g2(6,20)=41>39)
  k=7: doubly-even [75,7,36]_2 (wt 36 from even [39,6,18]; g2(7,40)=81>75)

Lossless translation symmetry breaking at every lift:
  Since sum(m) = w_top > 0, shifting an argmax of m to v=0 forces m[0] >= m[v]
  for all v in 1..2^(k-1)-1, eliminating the 2^(k-1) translation copies cleanly.

Usage:
    python gate8b_classify75.py --to-k6     # classify up to even [39,6,18]_2
    python gate8b_classify75.py --to-k7     # lift even [39,6,18]_2 -> doubly-even [75,7,36]_2 + census
"""

import argparse
import json
import sys
import time
from collections import Counter
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT / "gate8a_integral_deps"))
from ortools.sat.python import cp_model

RM37_H = frozenset({16, 24, 28} | set(range(32, 97, 4)) | {100, 104, 112})


class CodeK:
    __slots__ = ("k", "n", "counts", "weights", "profile", "colors", "fibers", "sig")

    def __init__(self, k: int, counts):
        self.k = k
        N = 1 << k
        self.counts = tuple(counts)
        self.n = sum(counts)
        f = list(counts)
        step = 1
        while step < N:
            for i in range(0, N, step * 2):
                for j in range(i, i + step):
                    a, b = f[j], f[j + step]
                    f[j] = a + b
                    f[j + step] = a - b
            step *= 2
        self.weights = tuple((self.n - f[y]) // 2 for y in range(N))
        w_cnt = Counter(self.weights[1:])
        self.profile = tuple(sorted(w_cnt.items()))
        cols = [[1 if v == 0 else 0, counts[v]] for v in range(N)]
        for w in sorted(w_cnt):
            g = [1 if self.weights[y] == w else 0 for y in range(N)]
            step = 1
            while step < N:
                for i in range(0, N, step * 2):
                    for j in range(i, i + step):
                        a, b = g[j], g[j + step]
                        g[j] = a + b
                        g[j + step] = a - b
                step *= 2
            for v in range(N):
                cols[v].append(g[v])
        self.colors = tuple(tuple(c) for c in cols)
        fib = {}
        for v in range(N):
            fib.setdefault(self.colors[v], []).append(v)
        self.fibers = fib
        self.sig = (self.profile, tuple(sorted((key, len(vs)) for key, vs in fib.items())))


def equivalent(a: CodeK, b: CodeK) -> bool:
    if a.sig != b.sig:
        return False
    k = a.k
    N = 1 << k
    domain = [0] * N
    image = [0] * N
    used = [False] * N
    used[0] = True
    options = []
    for d in range(k):
        best_v, best_sz = -1, N + 1
        for key, vs in a.fibers.items():
            if len(vs) >= best_sz:
                continue
            for u in vs:
                if not used[u]:
                    best_v = u
                    best_sz = len(vs)
                    break
        options.append(b.fibers[a.colors[best_v]])
        span = 1 << d
        for i in range(span):
            nv = domain[i] ^ best_v
            domain[i + span] = nv
            used[nv] = True

    def rec(depth: int) -> bool:
        if depth == k:
            return True
        span = 1 << depth
        for v in options[depth]:
            if v in image[:span]:
                continue
            ok = True
            for i in range(span):
                iv = image[i] ^ v
                image[i + span] = iv
                if a.colors[domain[i + span]] != b.colors[iv]:
                    ok = False
                    break
            if ok and rec(depth + 1):
                return True
        return False

    return rec(0)


class Catalog:
    def __init__(self, k: int):
        self.k = k
        self.by_sig = {}
        self.codes: list[CodeK] = []

    def add_code(self, ck: CodeK) -> bool:
        bucket = self.by_sig.setdefault(ck.sig, [])
        for other in bucket:
            if equivalent(ck, other):
                return False
        bucket.append(ck)
        self.codes.append(ck)
        return True

    def add(self, counts) -> bool:
        return self.add_code(CodeK(self.k, counts))


def _lift_one_worker(args):
    idx, R_counts, k_new, w_top, d_new, div_mod, max_mult, time_limit = args
    k_old = k_new - 1
    N_old = 1 << k_old
    R = CodeK(k_old, R_counts)
    cp = cp_model.CpModel()
    mv = [cp.new_int_var(0, max_mult, f"m{v}") for v in range(N_old)]
    cp.add(sum(mv) == w_top)
    for v in range(1, N_old):
        cp.add(mv[0] >= mv[v])
    for x in range(1, N_old):
        wo = R.weights[x]
        lo = max(0, d_new - wo)
        hi = min(w_top, w_top + wo - d_new)
        if lo > hi:
            return idx, [], 0, "PRE_INFEAS", 0.0
        expr = sum(mv[v] for v in range(N_old) if (x & v).bit_count() & 1)
        if div_mod == 1:
            if lo == hi:
                cp.add(expr == lo)
            else:
                cp.add(expr >= lo)
                cp.add(expr <= hi)
        else:
            allowed = [
                val
                for val in range(lo, hi + 1)
                if (val + wo) % div_mod == 0 and (w_top - val + wo) % div_mod == 0
            ]
            if not allowed:
                return idx, [], 0, "PRE_INFEAS", 0.0
            if len(allowed) == 1:
                cp.add(expr == allowed[0])
            else:
                rem = allowed[0] % div_mod
                q = cp.new_int_var(allowed[0] // div_mod, allowed[-1] // div_mod, "")
                cp.add(expr == div_mod * q + rem)

    raw_sols = []

    class CB(cp_model.CpSolverSolutionCallback):
        def on_solution_callback(self):
            raw_sols.append([self.value(v) for v in mv])

    s = cp_model.CpSolver()
    s.parameters.num_workers = 1
    s.parameters.enumerate_all_solutions = True
    if time_limit:
        s.parameters.max_time_in_seconds = time_limit
    t0 = time.time()
    st = s.solve(cp, CB())
    dt = time.time() - t0
    st_name = s.status_name(st)
    # Local deduplication inside worker
    local_cat = Catalog(k_new)
    base = list(R_counts)
    for sol in raw_sols:
        local_cat.add(base + sol)
    return idx, [list(ck.counts) for ck in local_cat.codes], len(raw_sols), st_name, dt


def parallel_lift(res_counts_list, k_new, w_top, d_new, div_mod, max_mult=4, workers=20, time_limit=None, label=""):
    tasks = [
        (i, rc, k_new, w_top, d_new, div_mod, max_mult, time_limit)
        for i, rc in enumerate(res_counts_list)
    ]
    cat = Catalog(k_new)
    total_raw = 0
    timeouts = []
    t0 = time.time()
    with ProcessPoolExecutor(max_workers=workers) as ex:
        futs = [ex.submit(_lift_one_worker, t) for t in tasks]
        done = 0
        for fut in as_completed(futs):
            idx, local_codes, nraw, st_name, dt = fut.result()
            done += 1
            total_raw += nraw
            if st_name not in ("OPTIMAL", "INFEASIBLE", "PRE_INFEAS"):
                timeouts.append((idx, st_name, nraw, dt))
            for c in local_codes:
                cat.add(c)
            if done % max(1, len(tasks) // 10) == 0 or done == len(tasks) or dt > 5.0:
                print(
                    f"  [{label}] {done}/{len(tasks)} done (last idx={idx} st={st_name} raw={nraw} dt={dt:.2f}s) -> unique={len(cat.codes)} (wall={time.time()-t0:.1f}s)",
                    flush=True,
                )
    return cat, total_raw, timeouts


def enum_k3(n: int, d: int, max_mult: int = 4) -> Catalog:
    cp = cp_model.CpModel()
    mv = [cp.new_int_var(0, max_mult, f"m{v}") for v in range(8)]
    cp.add(mv[0] == 0)
    cp.add(sum(mv) == n)
    cp.add(mv[1] >= 1)
    cp.add(mv[2] >= 1)
    cp.add(mv[4] >= 1)
    for x in range(1, 8):
        cp.add(sum(mv[v] for v in range(8) if (x & v).bit_count() & 1) >= d)
    cat = Catalog(3)

    class CB(cp_model.CpSolverSolutionCallback):
        def on_solution_callback(self):
            cat.add([self.value(v) for v in mv])

    s = cp_model.CpSolver()
    s.parameters.enumerate_all_solutions = True
    st = s.solve(cp, CB())
    assert st == cp_model.OPTIMAL
    return cat


def check_h7_obstructions(ck: CodeK) -> list[str]:
    """Check RM(3,7), 3-divisibility, and our universal Parseval-on-cosets bound on every codeword."""
    obs = []
    # 1. 3-divisibility of all weights in H
    if all(w % 3 == 0 for w, _ in ck.profile):
        obs.append("all_weights_div3")
    # 2. RM(3,7): count of weights == 0 (mod 8) including 0
    h_mod8 = 1 + sum(cnt for w, cnt in ck.profile if w % 8 == 0)
    if h_mod8 not in RM37_H:
        obs.append(f"RM37_H_mod8={h_mod8}")
    # 3. Universal Parseval-on-cosets inequality across all 127 nonzero codewords h in H:
    #    sum_3_cosets(LHS) <= sum_3_cosets(RHS), where score = {1:3, 2:4, 3:3, 4:0}
    score = (0, 3, 4, 3, 0)
    worst_gap = -999
    worst_w = 0
    counts = ck.counts
    for y in range(1, 128):
        lhs = 0
        rhs = 147
        for v in range(1, 128):
            m = counts[v]
            if not m:
                continue
            if (y & v).bit_count() & 1:
                lhs += score[m]
            else:
                rhs += score[m]
        if lhs > rhs:
            gap = lhs - rhs
            if gap > worst_gap:
                worst_gap = gap
                worst_w = ck.weights[y]
    if worst_gap > 0:
        obs.append(f"Parseval_fail_w={worst_w}_gap=+{worst_gap}")
    return obs


def _lift_griesmer73_worker(args):
    """Lift one doubly-even [73,6,36]_2 Griesmer code H6 to all doubly-even [75,7,36]_2
    codes obtained by adding two copies of (1,0,0,0,0,0,0)^T and choosing a top row r in {0,1}^73."""
    idx, H6_counts, time_limit = args
    H6 = CodeK(6, H6_counts)
    # Build explicit 73 columns (v in 1..63 with multiplicity H6_counts[v])
    cols = []
    for v in range(1, 64):
        for _ in range(H6_counts[v]):
            cols.append(v)
    assert len(cols) == 73
    # Find 6 pivot column indices of cols over GF(2) to fix r[piv]=0 (kills 2^6=64 translation copies!)
    piv_idx = []
    basis = []
    for j, v in enumerate(cols):
        x = v
        for b in basis:
            if (x ^ b) < x:
                x ^= b
        if x:
            basis.append(x)
            piv_idx.append(j)
            if len(basis) == 6:
                break
    assert len(piv_idx) == 6
    piv_set = set(piv_idx)

    # Note: for repeated column types (m=2), order their two r-bits r[j1] <= r[j2] to avoid 2x duplicate!
    cp = cp_model.CpModel()
    # Work directly with m1[v] in 0..H6_counts[v] (count of top-bit=1 at point v)!
    # Wait: fixing r[piv]=0 means for each pivot point v_p (all 6 are distinct!), m1[v_p] <= H6_counts[v_p] - 1!
    # Wait: if we work with m1[v], adding a linear row x to top row flips bit on {v: x.v=1}, so
    # it maps m1[v] -> H6_counts[v] - m1[v] on {v: x.v=1}. Fixing ONE copy at each of 6 independent points v_p to 0
    # means m1[v_p] <= H6_counts[v_p] - 1 (exact 1/64 representative if H6_counts[v_p]==1, or pick 6 independent points with count>=1
    # and just fix individual bits r[j] for j in piv_idx!).
    # Better: use individual bits r[0..72] with r[j]==0 for j in piv_idx, and for mult-2 pairs (j1,j2) with neither pivot, r[j1]<=r[j2]!
    rv = [cp.new_bool_var(f"r{j}") for j in range(73)]
    for j in piv_idx:
        cp.add(rv[j] == 0)
    # Symmetry on mult-2 pairs
    by_v = {}
    for j, v in enumerate(cols):
        by_v.setdefault(v, []).append(j)
    for v, js in by_v.items():
        if len(js) == 2 and js[0] not in piv_set and js[1] not in piv_set:
            cp.add(rv[js[0]] <= rv[js[1]])

    # For every y in 0..63 (64 codewords of H6):
    # w(r + h_y) + 2 >= 36  => w(r + h_y) >= 34 AND w(r + h_y) == 2 (mod 4)!
    for y in range(64):
        wh = H6.weights[y]
        # w(r + h_y) = wh + sum_{j: y.v=0} r[j] - sum_{j: y.v=1} r[j]
        expr = wh + sum(-rv[j] if ((y & cols[j]).bit_count() & 1) else rv[j] for j in range(73))
        q = cp.new_int_var(8, 18, "")  # 4*8+2 = 34 .. 4*18+2 = 74
        cp.add(expr == 4 * q + 2)

    raw_sols = []

    class CB(cp_model.CpSolverSolutionCallback):
        def on_solution_callback(self):
            c7 = [0] * 128
            c7[64] = 2  # two copies of (1,0,0,0,0,0,0)^T
            for j, v in enumerate(cols):
                c7[v + (64 if self.value(rv[j]) else 0)] += 1
            raw_sols.append(c7)

    s = cp_model.CpSolver()
    s.parameters.num_workers = 1
    s.parameters.enumerate_all_solutions = True
    if time_limit:
        s.parameters.max_time_in_seconds = time_limit
    t0 = time.time()
    st = s.solve(cp, CB())
    dt = time.time() - t0
    st_name = s.status_name(st)
    local_cat = Catalog(7)
    for c7 in raw_sols:
        local_cat.add(c7)
    return idx, [list(ck.counts) for ck in local_cat.codes], len(raw_sols), st_name, dt


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--workers", type=int, default=20)
    ap.add_argument("--limit", type=float, default=120.0)
    args = ap.parse_args()

    k7_path = ROOT / "gate8b_de75_7_36.json"
    t_all = time.time()

    # =========================================================================
    # CASE 1: ALL non-projective (max_mult=2) doubly-even [75,7,36]_2
    #   Shortening at any mult-2 column yields a doubly-even [73,6,36]_2 Griesmer
    #   code with max_mult <= 2 (since g2(5,36)=71 => 73-m >= 71 => m <= 2).
    #   Note: max_mult >= 3 is impossible in [75,7,36]_2 since g2(6,36)=73 > 72!
    # =========================================================================
    print("=== CASE 1: ALL NON-PROJECTIVE (max_mult=2) VIA [73,6,36]_2 GRIESMER ===", flush=True)
    c3_10 = enum_k3(10, 5, max_mult=2)
    c4_19, _, to = parallel_lift([list(c.counts) for c in c3_10.codes], 4, 9, 9, 1, max_mult=2, workers=4, label="g4_19")
    assert not to
    c5_37, _, to = parallel_lift([list(c.counts) for c in c4_19.codes], 5, 18, 18, 2, max_mult=2, workers=8, label="g5_37")
    assert not to
    c6_73, _, to = parallel_lift([list(c.counts) for c in c5_37.codes], 6, 36, 36, 4, max_mult=2, workers=min(args.workers, max(1, len(c5_37.codes))), label="g6_73")
    assert not to
    print(
        f"  Griesmer chain complete: [10,3,5]={len(c3_10.codes)} -> [19,4,9]={len(c4_19.codes)} -> [37,5,18]={len(c5_37.codes)} -> [73,6,36]={len(c6_73.codes)} ({time.time()-t_all:.1f}s)",
        flush=True,
    )

    # =========================================================================
    # CASE 2: ALL projective (max_mult=1) doubly-even [75,7,36]_2
    #   Residual of a wt-36 word is a projective even [39,6,18]_2 code!
    # =========================================================================
    print("\n=== CASE 2: ALL PROJECTIVE (max_mult=1) VIA PROJECTIVE EVEN [39,6,18]_2 ===", flush=True)
    t2 = time.time()
    p3_6, p3_7 = enum_k3(6, 3, max_mult=1), enum_k3(7, 3, max_mult=1)
    p4_11, _, to = parallel_lift([list(c.counts) for c in p3_6.codes], 4, 5, 5, 1, max_mult=1, workers=4, label="p4_11")
    assert not to
    p4_12a, _, to = parallel_lift([list(c.counts) for c in p3_7.codes], 4, 5, 5, 1, max_mult=1, workers=4, label="p4_12a")
    assert not to
    p4_12b, _, to = parallel_lift([list(c.counts) for c in p3_6.codes], 4, 6, 6, 1, max_mult=1, workers=4, label="p4_12b")
    assert not to
    p4_12 = Catalog(4)
    for ck in p4_12a.codes + p4_12b.codes:
        p4_12.add_code(ck)
    p5_a, _, to = parallel_lift([list(c.counts) for c in p4_12.codes], 5, 9, 9, 1, max_mult=1, workers=min(args.workers, max(1, len(p4_12.codes))), label="p5_21a")
    assert not to
    p5_b, _, to = parallel_lift([list(c.counts) for c in p4_11.codes], 5, 10, 10, 1, max_mult=1, workers=4, label="p5_21b")
    assert not to
    p5 = Catalog(5)
    for ck in p5_a.codes + p5_b.codes:
        p5.add_code(ck)
    print(f"  Projective chain: [11,4,5]={len(p4_11.codes)}, [12,4,5]={len(p4_12.codes)}, [21,5,9]={len(p5.codes)} ({time.time()-t2:.1f}s)", flush=True)
    p6, raw_p6, to_p6 = parallel_lift([list(c.counts) for c in p5.codes], 6, 18, 18, 2, max_mult=1, workers=args.workers, time_limit=args.limit, label="p6_even39")
    print(f"  Projective even [39,6,18]_2: {len(p6.codes)} (raw={raw_p6}, timeouts={len(to_p6)}, {time.time()-t2:.1f}s)", flush=True)

    # Lift Case 2: projective even [39,6,18]_2 -> ALL projective doubly-even [75,7,36]_2
    p7, raw_p7, to_p7 = parallel_lift([list(c.counts) for c in p6.codes], 7, 36, 36, 4, max_mult=1, workers=args.workers, time_limit=args.limit, label="p7_proj75")
    print(f"  CASE 2 COMPLETE: projective doubly-even [75,7,36]_2 = {len(p7.codes)} (raw={raw_p7}, timeouts={len(to_p7)})", flush=True)

    # Lift Case 1: Griesmer [73,6,36]_2 -> ALL non-projective (max_mult=2) doubly-even [75,7,36]_2
    print(f"\nLifting {len(c6_73.codes)} Griesmer [73,6,36]_2 codes -> non-projective [75,7,36]_2...", flush=True)
    np7 = Catalog(7)
    to_np7 = []
    raw_np7 = 0
    tasks = [(i, list(c.counts), args.limit) for i, c in enumerate(c6_73.codes)]
    with ProcessPoolExecutor(max_workers=min(args.workers, max(1, len(tasks)))) as ex:
        futs = [ex.submit(_lift_griesmer73_worker, t) for t in tasks]
        for done, fut in enumerate(as_completed(futs), 1):
            idx, local_codes, nraw, st_name, dt = fut.result()
            raw_np7 += nraw
            if st_name not in ("OPTIMAL", "INFEASIBLE"):
                to_np7.append((idx, st_name, nraw, dt))
            for c in local_codes:
                np7.add(c)
            print(f"  [np7_75] {done}/{len(tasks)} done (idx={idx} st={st_name} raw={nraw} dt={dt:.2f}s) -> unique={len(np7.codes)}", flush=True)
    print(f"  CASE 1 COMPLETE: non-projective doubly-even [75,7,36]_2 = {len(np7.codes)} (raw={raw_np7}, timeouts={len(to_np7)})", flush=True)

    # Merge Case 1 + Case 2 into complete catalog of ALL full-support doubly-even [75,7,36]_2!
    c7 = Catalog(7)
    for ck in p7.codes + np7.codes:
        c7.add_code(ck)
    print(f"\nTOTAL FULL-SUPPORT DOUBLY-EVEN [75,7,36]_2 = {len(c7.codes)} (proj={len(p7.codes)}, non-proj={len(np7.codes)})", flush=True)

    # Cross-check Kurz M1 & M2!
    kurz = json.loads((ROOT / "gate8b_kurz_seeds.json").read_text(encoding="utf-8"))
    kurz_found = {}
    for name in ("M1", "M2"):
        rows = kurz[name]["rows"]
        cnt = [0] * 128
        for col in range(75):
            v = 0
            for r in range(7):
                if rows[r][col] == "1":
                    v |= 1 << r
            cnt[v] += 1
        ck_k = CodeK(7, cnt)
        match_id = next((i for i, ck in enumerate(c7.codes) if equivalent(ck, ck_k)), None)
        kurz_found[name] = match_id
        print(f"  Sanity check Kurz {name}: matched catalog id = {match_id}", flush=True)

    records = []
    surviving = []
    wmax_all, wmax_surv = Counter(), Counter()
    mm_all, mm_surv = Counter(), Counter()
    obs_counts = Counter()
    for i, ck in enumerate(c7.codes):
        obs = check_h7_obstructions(ck)
        wm = max(w for w, _ in ck.profile)
        mm = max(ck.counts)
        wmax_all[wm] += 1
        mm_all[mm] += 1
        for o in obs:
            obs_counts[o.split("_")[0] if o.startswith("Parseval") else o.split("=")[0]] += 1
        rec = {
            "id": i,
            "max_mult": mm,
            "w_max": wm,
            "weights": {str(w): c for w, c in ck.profile},
            "obstructions": obs,
            "counts": list(ck.counts),
        }
        records.append(rec)
        if not obs:
            surviving.append(rec)
            wmax_surv[wm] += 1
            mm_surv[mm] += 1

    summary = {
        "format": "gate8b_de75_7_36_v2",
        "max_mult_proof": "g2(6,36)=73 => max_mult <= 2 for every full-support [75,7,36]_2 code",
        "griesmer_73_6_36_count": len(c6_73.codes),
        "proj_even_39_6_18_count": len(p6.codes),
        "timeouts": {"p6": to_p6, "p7": to_p7, "np7": to_np7},
        "total_de75_7_36": len(records),
        "projective_count": len(p7.codes),
        "non_projective_count": len(np7.codes),
        "kurz_sanity_check_ids": kurz_found,
        "all_w_max_dist": {str(k): v for k, v in sorted(wmax_all.items())},
        "all_max_mult_dist": {str(k): v for k, v in sorted(mm_all.items())},
        "obstruction_hit_counts": dict(obs_counts),
        "surviving_count": len(surviving),
        "surviving_w_max_dist": {str(k): v for k, v in sorted(wmax_surv.items())},
        "surviving_max_mult_dist": {str(k): v for k, v in sorted(mm_surv.items())},
        "codes": records,
    }
    k7_path.write_text(json.dumps(summary, indent=1) + "\n", encoding="utf-8")
    print("\n=== COMPLETE CENSUS SUMMARY ===", flush=True)
    for k, v in summary.items():
        if k != "codes":
            print(f"  {k}: {v}", flush=True)


if __name__ == "__main__":
    main()
