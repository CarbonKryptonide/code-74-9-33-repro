"""Gate 8B Stage A: Exact UNSAT proofs for both published Kurz [75,7,36]_2 seeds (M1 & M2).

1. Kurz M2 (36^76 40^50 64^1, max_mult=2, |Aut|=96):
   Proved UNSAT with ZERO search via our universal Parseval-on-cosets inequality:
     For any nonzero h in H of weight w and any coset r in {r1, r2, r1+r2}:
       sum_{u in in(h)} F_r(u)^2 <= 49 + sum_{u in out(h)} F_{r,out}(u)^2.
     Summing over all 3 cosets of a projective [75,9,34]_2 extension C gives
       w <= 62 + (c2_in - c2_out)/3 + (c3_in - c3_out) + 2*(c4_in - c4_out).
     For Kurz M2 at h_64 (w=64, c2_in=3, c2_out=0, c3=c4=0):
       sum_3_cosets(LHS) = 186 > 180 = sum_3_cosets(RHS)  (bound w <= 63 < 64).
     (Equivalently, every single coset forces k(r)=0 disagreement on all 3 mult-2 pairs,
     which is impossible simultaneously for r1, r2, and r1+r2.)

2. Kurz M1 (36^75 40^51 60^1, projective max_mult=1, |Aut|=1440):
   Proved UNSAT already at 1-row extension ([75,7,36]_2 -> [77,8,36]_2 with repeated pair)
   across ALL 150/150 good even outside cosets of Res(M1, h_60) (zero Aut assumptions),
   using our exact 4x16 V2_perp-coset Walsh-slack C++ engine (gate8b_m1_walsh.cpp),
   validated by an embedded synthetic positive control.

Usage:
    python gate8b_kurz_m1_m2.py          # compile (via WSL g++), run & save gate8b_kurz_m1_m2.json
    python gate8b_kurz_m1_m2.py --verify # re-verify M2 analytically + replay M1 via WSL binary
"""

import argparse
import json
import random
import subprocess
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parent
SEEDS_FILE = ROOT / "gate8b_kurz_seeds.json"
OUT_FILE = ROOT / "gate8b_kurz_m1_m2.json"


def prove_m2_parseval(M2: list[str]) -> dict:
    row_ints = [int(r, 2) for r in M2]
    cws = [0] * 128
    for mask in range(128):
        v = 0
        for i in range(7):
            if (mask >> i) & 1:
                v ^= row_ints[i]
        cws[mask] = v
    h64 = max(cws, key=lambda x: x.bit_count())
    assert h64.bit_count() == 64
    cols = [tuple(int(M2[r][c]) for r in range(7)) for c in range(75)]
    in_cols = Counter(cols[j] for j in range(75) if ((h64 >> (74 - j)) & 1))
    out_cols = Counter(cols[j] for j in range(75) if not ((h64 >> (74 - j)) & 1))
    score = {1: 3, 2: 4, 3: 3, 4: 0}
    lhs_3 = sum(score[m] for m in in_cols.values())
    rhs_3 = 3 * 49 + sum(score[m] for m in out_cols.values())
    assert lhs_3 == 186 and rhs_3 == 180 and lhs_3 > rhs_3
    return {
        "status": "PROVED_UNSAT_ANALYTIC_PARSEVAL",
        "w_max": 64,
        "in_mult_dist": {str(k): v for k, v in sorted(Counter(in_cols.values()).items())},
        "out_mult_dist": {str(k): v for k, v in sorted(Counter(out_cols.values()).items())},
        "sum_3_cosets_LHS": lhs_3,
        "sum_3_cosets_RHS": rhs_3,
        "closed_form_w_upper_bound": 63,
    }


def build_m1_input(M1: list[str]) -> tuple[str, dict]:
    row_ints = [int(r, 2) for r in M1]
    cws = [0] * 128
    for mask in range(128):
        v = 0
        for i in range(7):
            if (mask >> i) & 1:
                v ^= row_ints[i]
        cws[mask] = v
    h_max = max(cws, key=lambda x: x.bit_count())
    assert h_max.bit_count() == 60
    m_max = cws.index(h_max)
    out_idx = [j for j in range(75) if not ((h_max >> (74 - j)) & 1)]
    in_idx = [j for j in range(75) if ((h_max >> (74 - j)) & 1)]

    basis_masks = [m_max]
    for i in range(7):
        b = 1 << i
        t = basis_masks + [b]
        r = 0
        for bit in range(7):
            f = next((k for k in range(r, len(t)) if (t[k] >> bit) & 1), None)
            if f is None:
                continue
            t[r], t[f] = t[f], t[r]
            for k in range(len(t)):
                if k != r and ((t[k] >> bit) & 1):
                    t[k] ^= t[r]
            r += 1
        if r == len(t):
            basis_masks.append(b)
    basis_cws = [cws[m] for m in basis_masks]

    in_pts = set()
    for j in in_idx:
        u = 0
        for i in range(1, 7):
            if (basis_cws[i] >> (74 - j)) & 1:
                u |= 1 << (i - 1)
        in_pts.add(u)
    missing_Q = sorted(set(range(64)) - in_pts)
    assert len(missing_Q) == 4
    q0 = missing_Q[0]
    V2 = sorted(q ^ q0 for q in missing_Q)
    assert len({a ^ b for a in V2 for b in V2}) == 4
    V2_perp = [ell for ell in range(64) if all(((ell & v).bit_count() & 1) == 0 for v in V2)]
    assert len(V2_perp) == 16

    creps = []
    cov = set()
    for ell in range(64):
        if ell not in cov:
            creps.append(ell)
            for v in V2_perp:
                cov.add(ell ^ v)
    ureps = [q0]
    ucov = set(missing_Q)
    for u in range(64):
        if u not in ucov:
            ureps.append(u)
            for v in V2:
                ucov.add(u ^ v)
    assert len(creps) == 4 and len(ureps) == 16

    out_cws = []
    for ell in range(64):
        v = 0
        for i in range(6):
            if (ell >> i) & 1:
                v ^= basis_cws[i + 1]
        out_cws.append(sum(((v >> (74 - j)) & 1) << k for k, j in enumerate(out_idx)))

    seen = set()
    all_good = []
    for x in range(1 << 15):
        if x.bit_count() % 2 or x in seen:
            continue
        coset = [x ^ c for c in out_cws]
        seen.update(coset)
        if min(y.bit_count() for y in coset) >= 4:
            wo = [(x ^ out_cws[ell]).bit_count() for ell in range(64)]
            mb = [(w - 4) // 2 for w in wo]
            assert sum(m * m for m in mb) == 256
            all_good.append(mb)
    assert len(all_good) == 150

    # Synthetic positive control on the exact same missing flat Q
    rng = random.Random(7)
    P = sorted(in_pts)
    while True:
        F = {u: (1 if rng.getrandbits(1) else -1) for u in P}
        if sum(F.values()) % 4 != 0:
            F[P[0]] *= -1
        ghat = []
        ok4 = True
        for ell in range(64):
            s = sum(F[u] * (-1 if ((ell & u).bit_count() & 1) else 1) for u in P)
            if s % 4 != 0:
                ok4 = False
                break
            ghat.append(s // 4)
        if not ok4:
            continue
        zeros = [ell for ell in range(64) if ghat[ell] == 0]
        if len(zeros) >= 4:
            mb_pos = [abs(x) for x in ghat]
            for z in zeros[:4]:
                mb_pos[z] = 2
            assert sum(m * m for m in mb_pos) == 256
            break

    lines = [
        " ".join(map(str, V2)),
        " ".join(map(str, V2_perp)),
        " ".join(map(str, creps)),
        " ".join(map(str, ureps)),
        str(1 + len(all_good)),
        "-1",
        " ".join(map(str, mb_pos)),
    ]
    for idx, mb in enumerate(all_good):
        lines.append(str(idx))
        lines.append(" ".join(map(str, mb)))
    meta = {
        "missing_Q_flat": missing_Q,
        "V2": V2,
        "good_even_outside_cosets": len(all_good),
    }
    return "\n".join(lines) + "\n", meta


def _to_wsl_path(p: Path) -> str:
    s = str(p.resolve()).replace("\\", "/")
    if len(s) >= 2 and s[1] == ":":
        return f"/mnt/{s[0].lower()}/{s[2:].lstrip('/')}"
    return s


def prove_m1_walsh(M1: list[str]) -> dict:
    import os
    import shutil
    import tempfile

    stdin_text, meta = build_m1_input(M1)
    cpp_src = ROOT / "gate8b_m1_walsh.cpp"
    if os.name == "nt":
        wsl_cpp = _to_wsl_path(cpp_src)
        wsl_bin = "/tmp/code74_gate8b_m1_walsh"
        compile_cmd = [
            "wsl.exe", "-d", "Ubuntu-22.04", "--", "bash", "-lc",
            f"g++ -O3 -march=native '{wsl_cpp}' -o '{wsl_bin}'"
        ]
        subprocess.run(compile_cmd, check=True, stderr=subprocess.DEVNULL)
        run_cmd = ["wsl.exe", "-d", "Ubuntu-22.04", "--", wsl_bin]
        proc = subprocess.run(
            run_cmd, input=stdin_text.encode("utf-8"),
            stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, check=True
        )
    else:
        cxx = shutil.which("g++") or shutil.which("c++")
        if not cxx:
            raise RuntimeError("C++ compiler (g++ or c++) not found on PATH")
        with tempfile.TemporaryDirectory() as td:
            bin_path = Path(td) / "gate8b_m1_walsh"
            subprocess.run(
                [cxx, "-O3", "-march=native", str(cpp_src), "-o", str(bin_path)],
                check=True,
            )
            proc = subprocess.run(
                [str(bin_path)], input=stdin_text.encode("utf-8"),
                stdout=subprocess.PIPE, check=True,
            )
    stdout_text = proc.stdout.decode("utf-8")
    pos_hits = None
    real_zero = 0
    real_nonzero = 0
    total_sec = None
    for ln in stdout_text.splitlines():
        parts = ln.split()
        if not parts:
            continue
        if parts[0] == "CASE":
            cid = int(parts[1])
            hits = int(parts[8])
            if cid == -1:
                pos_hits = hits
            elif hits == 0:
                real_zero += 1
            else:
                real_nonzero += 1
        elif parts[0] == "TOTAL_SEC":
            total_sec = float(parts[1])
    assert pos_hits is not None and pos_hits >= 1, f"Positive control failed: {pos_hits}"
    assert real_zero == 150 and real_nonzero == 0
    return {
        "status": "PROVED_1ROW_UNSAT_ALL_150_COSETS",
        **meta,
        "positive_control_hits": pos_hits,
        "all_150_cosets_zero_hits": real_zero,
        "wall_seconds_single_core": round(total_sec, 4) if total_sec is not None else None,
    }


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--verify", action="store_true")
    args = ap.parse_args()
    seeds = json.loads(SEEDS_FILE.read_text(encoding="utf-8"))
    res = {
        "format": "gate8b_kurz_m1_m2_v1",
        "source": seeds["source"],
        "Kurz_M2": prove_m2_parseval(seeds["M2"]["rows"]),
        "Kurz_M1": prove_m1_walsh(seeds["M1"]["rows"]),
    }
    if args.verify:
        saved = json.loads(OUT_FILE.read_text(encoding="utf-8"))
        assert saved["Kurz_M2"] == res["Kurz_M2"]
        assert saved["Kurz_M1"]["status"] == res["Kurz_M1"]["status"]
        assert saved["Kurz_M1"]["all_150_cosets_zero_hits"] == 150
        assert saved["Kurz_M1"]["positive_control_hits"] >= 1
        print("VERIFIED gate8b_kurz_m1_m2.json: M2 analytic Parseval UNSAT (186>180) + M1 all 150/150 cosets 1-row UNSAT!")
    else:
        OUT_FILE.write_text(json.dumps(res, indent=2) + "\n", encoding="utf-8")
        print(f"WROTE {OUT_FILE}: M2={res['Kurz_M2']['status']}, M1={res['Kurz_M1']['status']} ({res['Kurz_M1']['wall_seconds_single_core']}s)")


if __name__ == "__main__":
    main()
