# Structural Obstructions, Automorphism Restrictions, and Exact Spectral Bounds for Binary Linear $[74,9,33]_2$ Codes

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24887560.svg)](https://doi.org/10.5281/zenodo.24887560)
[![Release v1.0.0](https://zenodo.org/badge/DOI/10.5281/zenodo.24887561.svg)](https://doi.org/10.5281/zenodo.24887561)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)

Reproducibility package and computer-assisted proof archive accompanying our manuscript on the open existence problem for binary linear $[74,9,33]_2$ codes (equivalently, even projective binary linear $[75,9,34]_2$ codes).

- **Zenodo Concept DOI (all versions)**: [`10.5281/zenodo.24887560`](https://doi.org/10.5281/zenodo.24887560)
- **Zenodo Version `v1.0.0` DOI**: [`10.5281/zenodo.24887561`](https://doi.org/10.5281/zenodo.24887561)

> **Scope note**: The existence of a binary $[74,9,33]_2$ code remains open. Every theorem below is an unconditional necessary structural obstruction proved for any hypothetical even projective $[75,9,34]_2$ code $C$, backed by exact arithmetic certificates and exhaustive finite replays (zero floating-point feasibility decisions, zero unresolved timeouts).

---

## Summary of Main Results

| Pillar | Directory | Key Theorem / Verified Result |
|---|---|---|
| **1. Residual Projectivity** | `01_residual_projectivity/` | Every weight-34 residual of $C$ has dual distance $d^\perp \ge 3$ (its $[42,8,18]_2$ extension is projective). All **352,797** single-repeated-pair $[41,8,17]_2$ residual orbits from all **172** even $[40,7,18]_2$ seeds are excluded (cumulative distinct exclusions: **358,777**). |
| **2. Automorphism Group** | `02_automorphism_group/` | **Main Theorem**: $\lvert \mathrm{Aut}(C) \rvert \in \lbrace 2^a, 3\cdot 2^a\rbrace$ (all 19 odd primes $p \in [5,73]$ excluded; both $C_9$ and $C_3 \times C_3$ excluded). Every nontrivial order-3 automorphism has **at most 3 fixed points** ($f \in \lbrace 0,3\rbrace$, $c \in \lbrace 24,25\rbrace$, $e \in \lbrace 3,4\rbrace$; **37/40** classes closed) and forces **$w_{\max}(C) \le 68$** (unconditionally $w_{\max}(C) \le 70$ via a 10-line elementary proof). Only 3 tightly narrowed $p=3$ classes remain open. |
| **3. Global Spectral Bounds** | `03_global_spectral_bounds/` | Exact rational LP envelope over all **180** $(h,G_0,t)$ hull/Gram genera (**7,823** exact rational decisions, **72** surviving genera, $90 \le A_{34} \le 228$, $44 \le w_{\max} \le 70$), 12-row exact Farkas exclusion of `a17_min`, **25** complete integral formal witnesses ($B_3 = 0 \dots 84$), Reed–Muller $\mathrm{RM}(3,9)$ weight and support restrictions giving **$B_3(C) \le 75$** (at most $74$ in $(7,-256,0)$) (eliminating 18/21 formal witnesses in $(7,-256,0)$), and Tang–Fan (`arXiv:2611.24997`) audit across all 72 genera. |
| **4. Anisotropic $h=7$ & Kurz Seeds** | `04_anisotropic_h7_obstructions/` | Structural equivalence $h=7$ anisotropic $\iff$ projective doubly-even $[78,9,36]_2$ containing a 3-point line; universal Parseval-on-cosets bound ($m_v \le 2$) excluding **Kurz M2** analytically with zero search ($186 > 180$); exact $4\times 16$ $V_2^\perp$-coset Walsh-slack exclusion of **Kurz M1** across all **150/150** outside cosets (~13s); lower-bound catalog of **1,971** inequivalent real $[75,7,36]_2$ codes and 28-core SA intractability scan. |

See [VERIFICATION_MAP.md](VERIFICATION_MAP.md) for the exact theorem-to-script mapping, dependencies, and runtime table.

---

## Requirements

- **Core exact certificates & replays** (no external Python packages needed):
  - Python 3.10+ (standard library only)
  - Node.js 20+ (standard library only)
  - C++17/C++20 compiler (`g++` or `clang++`; on Windows, WSL `Ubuntu-22.04` with `g++` is auto-detected)
- **Optional CP-SAT / LP verification modules** (`gate8b_sprint_certs.py`, `gate7_global_bounds.py`, `gate7_auto*.py`):
  - `pip install -r requirements.txt` (`ortools>=9.10`)

---

## Quick Start: Verification

Run from the repository root:

```bash
# 1. Verify SHA-256 checksums of all tracked files (~1s)
python3 verify_all.py --sha256-only

# 2. Fast verification: SHA-256 + all exact integer/rational Farkas & RM certificates (~10s)
python3 verify_all.py --mode fast

# 3. Full verification: ALL pillars including Node.js exhaustive replays, C++17 hermitian-w20,
#    Kurz M1/M2 C++ Walsh replay, Gate 8A exact rational LP replay, and (if ortools installed)
#    Gate 7 global bounds & Gate 8B Sprint certificates (~3.5–4.5 minutes)
python3 verify_all.py --mode full
```

On Windows with OR-Tools located in a custom directory, pass `--ortools-path <dir>` (or set `PYTHONPATH`):

```powershell
python verify_all.py --mode full --ortools-path "E:\codex_project\Time-Boxed\gate8a_integral_deps"
```

List all registered verification checks without running them:

```bash
python3 verify_all.py --list
```

---

## Archival Note on Gate 6 Raw Decision Logs

This repository contains all source code, exact certificates, manifests, and audited digests (<35 MB total). The raw 374 MB per-orbit decision logs for the 352,797 Gate 6 orbits (`gate6_decisions/` and `gate6_orbits/`) are archived separately in the Zenodo data supplement; every orbit count and digest is audited in `01_residual_projectivity/gate6_audit.json` and reproducible via `01_residual_projectivity/gate6_reproduce.sh`.

---

## Provenance & Integrity

- Every tracked file is covered by `SHA256SUMS.txt`.
- Independent double-checks are included for critical certificates (e.g., `02_automorphism_group/02_p3_e1_complete/four-block/` ships both Python `check.py` and independent Node.js BigInt `check-ordered.js`; `02_automorphism_group/05_p3_weight70_e_ge_3/c24/` ships both orbit-free `direct.js` and orbit-reduced `independent.js`; `02_automorphism_group/07_p3_e3_c25_narrowing/d17-weight-22-pencil/replay_profile5_patch.js` explicitly closes the 5th outside-weight-(1,1,2) profile at $d_4=17$).
- Sub-packages that include internal `SHA256SUMS` manifests retain their original files unmodified so every sub-package checksum remains independently verifiable.

---

## Citation

If you use this reproducibility archive or its exact certificates, please cite:

```bibtex
@software{carbonkryptonide_2026_code74_9_33,
  author       = {Carbonkryptonide},
  title        = {{Structural Obstructions, Automorphism Restrictions, and Exact Spectral Bounds for Binary Linear [74,9,33]\_2 Codes: Reproducibility Archive}},
  version      = {v1.0.0},
  publisher    = {Zenodo},
  year         = {2026},
  month        = dec,
  doi          = {10.5281/zenodo.24887561},
  url          = {https://doi.org/10.5281/zenodo.24887561}
}
```

The Concept DOI [`10.5281/zenodo.24887560`](https://doi.org/10.5281/zenodo.24887560) always resolves to the latest archival version.
