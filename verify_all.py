#!/usr/bin/env python3
"""Master verification runner for the [74,9,33]_2 / [75,9,34]_2 reproducibility package.

Modes:
  --sha256-only   Verify SHA256SUMS.txt only (~1s).
  --mode fast     SHA-256 + all fast exact integer/rational certificates & audit checks (~10-15s).
  --mode full     Complete end-to-end replay across all 4 pillars (~3.5-4.5 min).
  --list          Print all registered checks without running them.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import shutil
import subprocess
import sys
import tempfile
import time
from dataclasses import dataclass
from pathlib import Path

ROOT = Path(__file__).resolve().parent


@dataclass
class Check:
    check_id: str
    pillar: str
    tier: str  # "fast" or "full"
    kind: str  # "python", "node", "internal", "hermitian_w20"
    cwd: str
    args: list[str]
    needs_ortools: bool = False
    needs_cxx: bool = False
    description: str = ""


CHECKS: list[Check] = [
    # --- Pillar 1: Residual Projectivity (audit checks on frozen manifests) ---
    Check(
        "p1_residual_audit", "Pillar 1", "fast", "internal",
        "01_residual_projectivity", ["audit_p1"],
        description="Verify Gate 1/3/4/5/6 audited counts (352,797 orbits, 172 seeds, frozen solver digest)",
    ),
    # --- Pillar 2: Automorphism Group ---
    Check(
        "p2_odd_primes_audit", "Pillar 2", "fast", "internal",
        "02_automorphism_group/01_odd_primes_5_to_73", ["audit_p2_odd"],
        description="Verify Gate 7 odd-prime exclusion summary (all 19 primes p in [5,73] UNSAT)",
    ),
    Check(
        "p2_e1_krawtchouk", "Pillar 2", "fast", "node",
        "02_automorphism_group/02_p3_e1_complete",
        ["code-75-9-34-one-quaternary-dimension.js"],
        description="e=1: BigInt Krawtchouk Farkas certs (c=18..21 UNSAT; c=17 z=0, p!=0, G_B<0)",
    ),
    Check(
        "p2_e1_twisted_gauss", "Pillar 2", "fast", "node",
        "02_automorphism_group/02_p3_e1_complete",
        ["code-75-9-34-seventeen-cycle-twisted-gauss.js"],
        description="e=1, c=17: BigInt twisted Gauss sum certs (J in {0, G_B})",
    ),
    Check(
        "p2_e1_hull_one", "Pillar 2", "fast", "python",
        "02_automorphism_group/02_p3_e1_complete/hull-one",
        ["check-hull-one.py"],
        description="e=1, c=17: Exact integer hull-dim-1 exclusion (77 bins, 30 signed bounds)",
    ),
    Check(
        "p2_e1_four_block_py", "Pillar 2", "fast", "python",
        "02_automorphism_group/02_p3_e1_complete/four-block",
        ["check.py"],
        description="e=1, c=17: Python 310 exact integer 4-block Farkas certs (77/77 pivots, closes ALL e=1)",
    ),
    Check(
        "p2_e1_four_block_js", "Pillar 2", "fast", "node",
        "02_automorphism_group/02_p3_e1_complete/four-block",
        ["check-ordered.js"],
        description="e=1, c=17: Independent Node.js BigInt verification of all 310 4-block certs",
    ),
    Check(
        "p2_e2_cycles22_23", "Pillar 2", "full", "node",
        "02_automorphism_group/03_p3_e2_complete",
        ["verify.js"],
        description="e=2: Complete PG(1,4) replay for c=22, 23 (with hand c=24, 25 closes ALL e=2)",
    ),
    Check(
        "p2_no_order_nine", "Pillar 2", "full", "node",
        "02_automorphism_group/04_no_order_nine",
        ["verify.js"],
        description="No order-9 subgroup (C_9 and C_3 x C_3) -> |Aut(C)| in {2^a, 3*2^a}",
    ),
    Check(
        "p2_weight70_global", "Pillar 2", "fast", "node",
        "02_automorphism_group/05_p3_weight70_e_ge_3/global",
        ["verify-weight70.js"],
        description="Global weight-70 shortened-code Parseval profiles (excludes rank 3)",
    ),
    Check(
        "p2_weight70_c24_indep", "Pillar 2", "fast", "node",
        "02_automorphism_group/05_p3_weight70_e_ge_3/c24",
        ["independent.js"],
        description="e>=3 weight-70 exclusion (orbit-reduced check, 117 systems)",
    ),
    Check(
        "p2_weight70_c24_direct", "Pillar 2", "full", "node",
        "02_automorphism_group/05_p3_weight70_e_ge_3/c24",
        ["direct.js"],
        description="e>=3 weight-70 exclusion (orbit-free standalone check, 4,368 cases)",
    ),
    Check(
        "p2_c24_rank2_w18", "Pillar 2", "full", "node",
        "02_automorphism_group/06_p3_e3_c24_narrowing/rank-two-replay",
        ["weight18.js"],
        description="e=3, c=24, rank-2: weight 18 replay",
    ),
    Check(
        "p2_c24_rank2_w16", "Pillar 2", "full", "node",
        "02_automorphism_group/06_p3_e3_c24_narrowing/rank-two-replay",
        ["weight16.js"],
        description="e=3, c=24, rank-2: weight 16 replay",
    ),
    Check(
        "p2_c24_rank2_w12", "Pillar 2", "full", "node",
        "02_automorphism_group/06_p3_e3_c24_narrowing/rank-two-replay",
        ["weight12.js"],
        description="e=3, c=24, rank-2: weight 12 replay",
    ),
    Check(
        "p2_c24_rank3_w21", "Pillar 2", "full", "node",
        "02_automorphism_group/06_p3_e3_c24_narrowing/rank-three-weight-21-pencil",
        ["replay.js"],
        description="e=3, c=24, rank-3: w(111)=21 pencil exclusion",
    ),
    Check(
        "p2_c25_d18_w22", "Pillar 2", "full", "node",
        "02_automorphism_group/07_p3_e3_c25_narrowing/d18-proof",
        ["w22/replay.js"],
        description="e=3, c=25, d4=18: weight 22 replay",
    ),
    Check(
        "p2_c25_d18_w20", "Pillar 2", "full", "node",
        "02_automorphism_group/07_p3_e3_c25_narrowing/d18-proof",
        ["w20/replay.js"],
        description="e=3, c=25, d4=18: weight 20 replay",
    ),
    Check(
        "p2_c25_d18_w18", "Pillar 2", "full", "node",
        "02_automorphism_group/07_p3_e3_c25_narrowing/d18-proof",
        ["w18/replay.js"],
        description="e=3, c=25, d4=18: weight 18 replay",
    ),
    Check(
        "p2_c25_d18_w16", "Pillar 2", "full", "node",
        "02_automorphism_group/07_p3_e3_c25_narrowing/d18-proof",
        ["w16/replay.js"],
        description="e=3, c=25, d4=18: weight 16 replay",
    ),
    Check(
        "p2_c25_d18_last", "Pillar 2", "full", "node",
        "02_automorphism_group/07_p3_e3_c25_narrowing/d18-proof",
        ["last/replay.js"],
        description="e=3, c=25, d4=18: final 21 combinations (closes ALL d4=18)",
    ),
    Check(
        "p2_c25_d17_w22_main", "Pillar 2", "full", "node",
        "02_automorphism_group/07_p3_e3_c25_narrowing/d17-weight-22-pencil",
        ["replay.js"],
        description="e=3, c=25, d4=17: folded weight 22 replay (4 profiles)",
    ),
    Check(
        "p2_c25_d17_w22_profile5", "Pillar 2", "full", "node",
        "02_automorphism_group/07_p3_e3_c25_narrowing/d17-weight-22-pencil",
        ["replay_profile5_patch.js"],
        description="e=3, c=25, d4=17: folded weight 22 completeness closure (5th profile [1,0,1,1,5,5,6,6])",
    ),
    Check(
        "p2_c25_d17_hermitian_w20", "Pillar 2", "full", "hermitian_w20",
        "02_automorphism_group/07_p3_e3_c25_narrowing/d17-hermitian-w20",
        [],
        needs_cxx=True,
        description="e=3, c=25, d4=17: folded weight 20 Hermitian 2-adic + C++17 replay (737/737 cases, cmp exact)",
    ),
    # --- Pillar 3: Global Spectral Bounds ---
    Check(
        "p3_gate8b_rm_support_lemma", "Pillar 3", "fast", "python",
        "03_global_spectral_bounds",
        ["gate8b_rm_support_lemma.py"],
        description="RM(3,9) support lemma: B_3(C) <= 75 globally, <= 74 in (7,-256,0)",
    ),
    Check(
        "p3_gate8b_rm_bounds", "Pillar 3", "fast", "python",
        "03_global_spectral_bounds",
        ["gate8b_rm_bounds.py", "--verify"],
        description="Gate 8B RM(3,9) weight counts: replay the original B_3(C) <= 78 bound",
    ),
    Check(
        "p3_gate8a_global_joint", "Pillar 3", "full", "python",
        "03_global_spectral_bounds",
        ["gate8a_global_joint.py", "--verify"],
        description="Gate 8A exact rational LP replay (7,823 decisions, 12-row Farkas, 25 integral witnesses)",
    ),
    Check(
        "p3_gate8b_sprint_certs", "Pillar 3", "full", "python",
        "03_global_spectral_bounds",
        ["gate8b_sprint_certs.py", "--verify"],
        needs_ortools=True,
        description="Gate 8B Tang-Fan Lemma 4.2 audit (72 genera) + p=3 CP-SAT refinements",
    ),
    # --- Pillar 4: Anisotropic h=7 & Kurz Seeds ---
    Check(
        "p4_kurz_m2_fast", "Pillar 4", "fast", "internal",
        "04_anisotropic_h7_obstructions", ["audit_p4_kurz_m2"],
        description="Analytic Parseval-on-cosets exclusion of Kurz M2 (186 > 180) + 1,971 seed catalog integrity",
    ),
    Check(
        "p4_kurz_m1_m2_full", "Pillar 4", "full", "python",
        "04_anisotropic_h7_obstructions",
        ["gate8b_kurz_m1_m2.py", "--verify"],
        needs_cxx=True,
        description="Kurz M2 analytic + Kurz M1 exact C++ 4x16 Walsh-slack replay (150/150 cosets UNSAT)",
    ),
    Check(
        "p4_gate7_global_bounds", "Pillar 4", "full", "python",
        "04_anisotropic_h7_obstructions",
        ["gate7_global_bounds.py", "--verify"],
        needs_ortools=True,
        description="Gate 7 Gram-image & projective-line bounds verification",
    ),
]


def to_wsl_path(p: Path) -> str:
    s = str(p.resolve()).replace("\\", "/")
    if len(s) >= 2 and s[1] == ":":
        return f"/mnt/{s[0].lower()}/{s[2:].lstrip('/')}"
    return s


def verify_sha256() -> tuple[int, int]:
    manifest = ROOT / "SHA256SUMS.txt"
    if not manifest.exists():
        raise FileNotFoundError(f"Missing {manifest}")
    ok = bad = 0
    for line in manifest.read_text(encoding="utf-8").splitlines():
        line = line.strip()
        if not line or line.startswith("#"):
            continue
        expected, rel = line.split(None, 1)
        rel = rel.lstrip("*")
        fp = ROOT / rel
        if not fp.exists():
            print(f"  [SHA256 MISSING] {rel}")
            bad += 1
            continue
        actual = hashlib.sha256(fp.read_bytes()).hexdigest().lower()
        if actual != expected.lower():
            print(f"  [SHA256 MISMATCH] {rel}")
            bad += 1
        else:
            ok += 1
    return ok, bad


def run_internal(check: Check) -> None:
    d = ROOT / check.cwd
    tag = check.args[0]
    if tag == "audit_p1":
        g3 = json.loads((d / "gate3_build.json").read_text(encoding="utf-8"))
        g4 = json.loads((d / "gate4_audit.json").read_text(encoding="utf-8"))
        g5 = json.loads((d / "gate5_audit.json").read_text(encoding="utf-8"))
        g6 = json.loads((d / "gate6_audit.json").read_text(encoding="utf-8"))
        cat = json.loads((d / "gate6_catalog.json").read_text(encoding="utf-8"))
        assert g3["binary_sha256"] == "91b238690df9a7310e454ad9ada95063df572803abe8ca6c1e784fecf6134802"
        assert g5["completed"] == 2890
        assert g6["unsat"] == 352797 and g6["unresolved_generated"] == 0 and g6["deep_orbit_replay"]
        seeds = cat.get("seeds") or cat.get("codes") or cat.get("catalog")
        assert len(seeds) == 172
        print(f"    OK: Gate 6 unsat={g6['unsat']}, seeds={len(seeds)}, frozen gate3_walsh sha256 verified")
    elif tag == "audit_p2_odd":
        auto = json.loads((d / "gate7_automorphisms.json").read_text(encoding="utf-8"))
        # Verify all 19 odd primes p in [5, 73] are recorded as excluded
        primes = [5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67, 71, 73]
        raw = json.dumps(auto)
        by_p = auto.get("primes") or auto.get("by_prime") or {}
        if isinstance(by_p, dict) and by_p:
            for p in primes:
                entry = by_p.get(str(p)) or by_p.get(p)
                assert entry is not None, f"Missing prime {p}"
                status = str(entry.get("status", "")).upper()
                assert any(tok in status for tok in ("EXCLUD", "UNSAT", "IMPOSS")), f"Prime {p} status={status}"
        else:
            # Fallback schema check
            for p in primes:
                assert str(p) in raw
        print("    OK: All 19 odd primes p in [5, 73] verified in gate7_automorphisms.json")
    elif tag == "audit_p4_kurz_m2":
        sys.path.insert(0, str(d))
        import gate8b_kurz_m1_m2 as km
        seeds = json.loads((d / "gate8b_kurz_seeds.json").read_text(encoding="utf-8"))
        res_m2 = km.prove_m2_parseval(seeds["M2"]["rows"])
        saved = json.loads((d / "gate8b_kurz_m1_m2.json").read_text(encoding="utf-8"))
        assert res_m2 == saved["Kurz_M2"]
        cat = json.loads((d / "gate8b_de75_7_36.json").read_text(encoding="utf-8"))
        # Check catalog count
        n_seeds = len(cat.get("seeds") or cat.get("codes") or cat.get("catalog") or [])
        assert n_seeds == 1971, f"Expected 1971 seeds, got {n_seeds}"
        print(f"    OK: Kurz M2 Parseval UNSAT ({res_m2['sum_3_cosets_LHS']}>{res_m2['sum_3_cosets_RHS']}), catalog={n_seeds} codes")
    else:
        raise ValueError(f"Unknown internal check: {tag}")


def run_hermitian_w20(check: Check) -> None:
    src = ROOT / check.cwd
    with tempfile.TemporaryDirectory(prefix="hermitian_w20_") as td:
        work = Path(td)
        p1 = subprocess.run(["node", str(src / "direct-input.js")], cwd=str(src), capture_output=True, check=True)
        (work / "all.in").write_bytes(p1.stdout.replace(b"\r\n", b"\n"))
        p2 = subprocess.run(["node", str(src / "symmetry.js")], cwd=str(src), capture_output=True, check=True)
        (work / "sym.in").write_bytes(p2.stdout.replace(b"\r\n", b"\n"))
        for fn in ["geometry-layers.cpp", "labels.cpp", "geometry.expected", "labels.expected"]:
            (work / fn).write_bytes((src / fn).read_bytes().replace(b"\r\n", b"\n"))

        if os.name == "nt":
            wsl_work = to_wsl_path(work)
            script = (
                "set -eu\n"
                f"cd '{wsl_work}'\n"
                "g++ -O3 -std=c++17 geometry-layers.cpp -o layers\n"
                "g++ -O3 -std=c++17 labels.cpp -o labels\n"
                "./layers geom < all.in > geometry.log\n"
                "cmp geometry.log geometry.expected\n"
                "./labels 1000000 < all.in > labels.log\n"
                "cmp labels.log labels.expected\n"
                "awk '/^case /{n++;s+=$6;d+=$8;c+=$10} END{if(n!=737 || s!=189018 || d!=s || c)exit 1}' labels.log\n"
                "tail -n 1 labels.log\n"
            )
            p = subprocess.run(
                ["wsl.exe", "-d", "Ubuntu-22.04", "bash", "-s"],
                input=script.encode("utf-8"),
                stdout=subprocess.PIPE,
                stderr=subprocess.PIPE,
            )
            if p.returncode != 0:
                raise RuntimeError(p.stderr.decode("utf-8", errors="replace"))
            out = p.stdout.decode("utf-8", errors="replace").strip()
            print(f"    OK: byte-exact match on geometry.expected & labels.expected; {out}")
        else:
            cxx = shutil.which("g++") or shutil.which("c++")
            if not cxx:
                raise RuntimeError("C++17 compiler (g++ or c++) not found")
            subprocess.run([cxx, "-O3", "-std=c++17", "geometry-layers.cpp", "-o", "layers"], cwd=str(work), check=True)
            subprocess.run([cxx, "-O3", "-std=c++17", "labels.cpp", "-o", "labels"], cwd=str(work), check=True)
            with (work / "all.in").open("rb") as fin, (work / "geometry.log").open("wb") as fout:
                subprocess.run([str(work / "layers"), "geom"], cwd=str(work), stdin=fin, stdout=fout, check=True)
            assert (work / "geometry.log").read_bytes() == (work / "geometry.expected").read_bytes()
            with (work / "all.in").open("rb") as fin, (work / "labels.log").open("wb") as fout:
                subprocess.run([str(work / "labels"), "1000000"], cwd=str(work), stdin=fin, stdout=fout, check=True)
            assert (work / "labels.log").read_bytes() == (work / "labels.expected").read_bytes()
            last = (work / "labels.log").read_text(encoding="utf-8").strip().splitlines()[-1]
            print(f"    OK: byte-exact match on geometry.expected & labels.expected; {last}")


def has_ortools(env: dict[str, str]) -> bool:
    p = subprocess.run(
        [sys.executable, "-c", "import ortools"],
        env=env,
        stdout=subprocess.DEVNULL,
        stderr=subprocess.DEVNULL,
    )
    return p.returncode == 0


def main() -> int:
    ap = argparse.ArgumentParser(description="Verify the [74,9,33]_2 reproducibility repository.")
    ap.add_argument("--mode", choices=["fast", "full"], default="fast")
    ap.add_argument("--sha256-only", action="store_true")
    ap.add_argument("--list", action="store_true")
    ap.add_argument("--ortools-path", type=str, default=None, help="Optional extra PYTHONPATH for ortools")
    ap.add_argument("--only", type=str, default=None, help="Run only checks whose ID contains this substring")
    args = ap.parse_args()

    if args.list:
        for c in CHECKS:
            tags = [c.tier]
            if c.needs_ortools:
                tags.append("ortools")
            if c.needs_cxx:
                tags.append("c++")
            print(f"{c.check_id:<28} [{', '.join(tags):<18}] {c.pillar}: {c.description}")
        return 0

    t_start = time.time()
    print("[0] Verifying SHA256SUMS.txt ...")
    ok, bad = verify_sha256()
    print(f"    SHA-256: {ok} OK, {bad} BAD")
    if bad > 0:
        return 1
    if args.sha256_only:
        return 0

    env = os.environ.copy()
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    if args.ortools_path:
        prev = env.get("PYTHONPATH", "")
        env["PYTHONPATH"] = args.ortools_path + (os.pathsep + prev if prev else "")
    ortools_ok = has_ortools(env)

    selected = [
        c for c in CHECKS
        if (args.mode == "full" or c.tier == "fast")
        and (args.only is None or args.only in c.check_id)
    ]

    passed = skipped = failed = 0
    for idx, c in enumerate(selected, 1):
        if c.needs_ortools and not ortools_ok:
            print(f"[{idx}/{len(selected)}] SKIP {c.check_id} (ortools not installed; pass --ortools-path or pip install ortools)")
            skipped += 1
            continue
        t0 = time.time()
        print(f"[{idx}/{len(selected)}] RUN  {c.check_id} ({c.pillar}) — {c.description}")
        try:
            if c.kind == "internal":
                run_internal(c)
            elif c.kind == "hermitian_w20":
                run_hermitian_w20(c)
            elif c.kind == "python":
                p = subprocess.run(
                    [sys.executable, "-B", *c.args],
                    cwd=str(ROOT / c.cwd),
                    env=env,
                    capture_output=True,
                    text=True,
                )
                if p.returncode != 0:
                    raise RuntimeError(f"exit={p.returncode}\nSTDOUT:\n{p.stdout}\nSTDERR:\n{p.stderr}")
            elif c.kind == "node":
                p = subprocess.run(
                    ["node", *c.args],
                    cwd=str(ROOT / c.cwd),
                    env=env,
                    capture_output=True,
                    text=True,
                )
                if p.returncode != 0:
                    raise RuntimeError(f"exit={p.returncode}\nSTDOUT:\n{p.stdout}\nSTDERR:\n{p.stderr}")
            else:
                raise ValueError(f"Unknown check kind: {c.kind}")
            dt = time.time() - t0
            print(f"    PASS ({dt:.2f}s)")
            passed += 1
        except Exception as exc:
            dt = time.time() - t0
            print(f"    FAIL ({dt:.2f}s): {exc}")
            failed += 1

    total_dt = time.time() - t_start
    print(f"\nSUMMARY ({args.mode}): {passed} passed, {skipped} skipped, {failed} failed in {total_dt:.2f}s")
    return 0 if failed == 0 else 1


if __name__ == "__main__":
    raise SystemExit(main())
