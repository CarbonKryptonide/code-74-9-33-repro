# Theorem-to-Certificate Verification Map

This table maps every structural theorem in the manuscript to its exact proof document, verification script, arithmetic model, dependencies, and measured local runtime (Windows 11 + Node.js v26.13.1 + Python 3.13 + WSL Ubuntu-22.04 `g++ 11.4.0`).

| Claim / Theorem | Location | Verification Command | Arithmetic / Method | Dependencies | Measured Time |
|---|---|---|---|---|---|
| **Pillar 1 — Residual projectivity** ($d^\perp \ge 3$ for every wt-34 residual; 352,797 orbits) | `01_residual_projectivity/` | Audit digest check in `verify_all.py`; full replay via `bash gate6_reproduce.sh` | Exact integer Walsh-slack C++20 (`gate3_walsh.cpp`) | `g++ -std=c++20`, Python 3 | Audit <0.1s (full sweep archived) |
| **Elementary $w_{\max}(C) \le 70$** (no weight 72 or 74) | `02_automorphism_group/00_elementary_wmax70/no-weight-72.md` | Hand proof (10 lines) | Second moment + quadratic form zeros | None | Hand |
| **Odd primes $p \in [5,73]$ excluded** | `02_automorphism_group/01_odd_primes_5_to_73/` | Audit `gate7_automorphisms.json`; replay `gate7_auto_finish.py` | Exact CP-SAT + C++ | Python 3 + `ortools` | Audit <0.1s |
| **$p=3, e=1$: $c \in \lbrace 18,19,20,21\rbrace$ excluded**; $c=17 \Rightarrow z=0, p\ne 0, G_B<0$ | `02_automorphism_group/02_p3_e1_complete/` | `node code-75-9-34-one-quaternary-dimension.js` | Exact `BigInt` Krawtchouk Farkas | Node.js | 0.12s |
| **$p=3, e=1, c=17$: twisted Gauss $J \in \lbrace 0, G_B\rbrace$** | `02_automorphism_group/02_p3_e1_complete/` | `node code-75-9-34-seventeen-cycle-twisted-gauss.js` | Exact `BigInt` Farkas | Node.js | 0.09s |
| **$p=3, e=1, c=17$: hull dim 1 excluded** | `02_automorphism_group/02_p3_e1_complete/hull-one/` | `python3 check-hull-one.py` | Exact integer 30 signed bounds + Farkas | Python 3 stdlib | 0.22s |
| **$p=3, e=1, c=17$: hull dim 3 & 5 excluded** (closes ALL $e=1$) | `02_automorphism_group/02_p3_e1_complete/four-block/` | `python3 check.py` **and** `node check-ordered.js` | Exact integer 310 layered 4-block Farkas certs (77/77 pivots) | Python 3 stdlib + Node.js | 1.73s + 0.41s |
| **$p=3, e=2$: all cycles excluded** ($c=22,23$ exact search; $c=24,25$ hand) | `02_automorphism_group/03_p3_e2_complete/` | `node verify.js` | Exact integer bitset DFS in $PG(1,4)$ | Node.js | 41.9s |
| **No order-9 subgroup ($C_9, C_3\times C_3$)** $\Rightarrow \lvert \mathrm{Aut}(C) \rvert \in \lbrace 2^a, 3\cdot 2^a\rbrace$ | `02_automorphism_group/04_no_order_nine/` | `node verify.js` | Exact orbit DFS + $PG(2,4)$ hyperoval hand proof | Node.js | 13.9s |
| **$e \ge 3 \implies$ no weight-70 word** ($\Rightarrow 3 \mid \lvert \mathrm{Aut}(C) \rvert \Rightarrow w_{\max} \le 68$) | `02_automorphism_group/05_p3_weight70_e_ge_3/` | `node global/verify-weight70.js`, `node c24/direct.js`, `node c24/independent.js` | Exact Parseval + orbit-free 4,368-case DFS | Node.js | 0.28s + 6.8s + 0.65s |
| **$p=3, e=3, c=24$: fixed-projection rank 2 excluded** | `02_automorphism_group/06_p3_e3_c24_narrowing/rank-two-replay/` | `node weight18.js`, `node weight16.js`, `node weight12.js` | Exact $PG(2,4)$ arc + label DFS | Node.js | 23.2s |
| **$p=3, e=3, c=24$, rank 3: $w(111)=21$ excluded** | `02_automorphism_group/06_p3_e3_c24_narrowing/rank-three-weight-21-pencil/` | `node replay.js` | Exact 5-line pencil + label DFS | Node.js | 9.8s |
| **$p=3, e=3, c=25$: quaternary distance $d_4=18$ excluded** | `02_automorphism_group/07_p3_e3_c25_narrowing/d18-proof/` | `node {w22,w20,w18,w16,last}/replay.js` | Exact $PG(2,4)$ DFS + $n_2(8,36)=77$ | Node.js | 28.9s |
| **$p=3, e=3, c=25, d_4=17$: folded weight 22 excluded (all 5 profiles)** | `02_automorphism_group/07_p3_e3_c25_narrowing/d17-weight-22-pencil/` | `node replay.js` **and** `node replay_profile5_patch.js` | Exact 5-line pencil + label DFS (all 5 profiles) | Node.js | 19.7s + 14.3s |
| **$p=3, e=3, c=25, d_4=17$: folded weight 20 excluded (all 12 profiles / 737 cases)** | `02_automorphism_group/07_p3_e3_c25_narrowing/d17-hermitian-w20/` | `sh verify.sh` (or via `verify_all.py`) | 2-adic Hermitian bit-layer reconstruction + C++17 exact DFS | Node.js + C++17 | 21.0s |
| **Pillar 3 — Gate 8A exact rational LP envelope (7,823 decisions, 25 integral witnesses)** | `03_global_spectral_bounds/` | `python3 gate8a_global_joint.py --verify` | Exact `fractions.Fraction` rational arithmetic | Python 3 stdlib | ~18s |
| **Pillar 3 — Gate 8B original $\mathrm{RM}(3,9)$ bound $B_3(C) \le 78$** | `03_global_spectral_bounds/` | `python3 gate8b_rm_bounds.py --verify` | Exact integer $RM(3,9)/RM(3,7)$ enumeration | Python 3 stdlib | <2s |
| **Pillar 3 — Reed–Muller support bound $B_3(C)\le75$, and $\le74$ in $(7,-256,0)$** | `03_global_spectral_bounds/` | `python3 gate8b_rm_support_lemma.py` | Exact endpoint enumeration and quadratic-form check | Python 3 stdlib | ~4s |
| **Pillar 3 — Gate 8B Tang–Fan audit & $p=3$ CP-SAT refinements** | `03_global_spectral_bounds/` | `python3 gate8b_sprint_certs.py --verify` | Exact CP-SAT + GLOP LP | Python 3 + `ortools` | ~12s |
| **Pillar 4 — Gram/projective bounds & $h=7$ equivalence** | `04_anisotropic_h7_obstructions/` | `python3 gate7_global_bounds.py --verify` | Exact MacWilliams + CP-SAT | Python 3 + `ortools` | ~3s |
| **Pillar 4 — Kurz M2 analytic UNSAT + Kurz M1 150/150 cosets 1-row UNSAT** | `04_anisotropic_h7_obstructions/` | `python3 gate8b_kurz_m1_m2.py --verify` | Analytic Parseval + C++ exact $4\times 16$ Walsh-slack | Python 3 + C++ (`g++` / WSL) | ~14s |

---

## Exact Status of Remaining Open Cases

- **Code existence**: $[74,9,33]_2$ remains open.
- **Surviving hull/Gram genera**: 72 of 180 (with $B_3(C) \le 75$, $90 \le A_{34} \le 228$, $44 \le w_{\max} \le 70$).
- **Surviving $p=3$ automorphism classes**: **3 of 40**:
  1. `(e=3, b=3, c=24, f=3)`: fixed-projection rank 3, $w(111) \in \lbrace 11,13,15,17,19\rbrace$, no wt-70 word.
  2. `(e=3, b=3, c=25, f=0)`: $d_4 = 17$, all nonzero folded fixed weights $\in \lbrace 12,14,16,18\rbrace$.
  3. `(e=4, b=1, c=25, f=0)`: projective $[25,4,17]_4$ complement, unique nonzero fixed word weight $k \in \lbrace 12,14,16,20\rbrace$. The plane bound and projective-frame proof for $k=18$ are in `02_automorphism_group/README.md`.
- **2-group automorphisms** ($p = 2$) remain open.
