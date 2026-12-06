# Gate 7 · Projective parity-parent landscape, direct structural attacks, and time-boxed lift batch

**The existence of a binary [74,9,33]₂ (equivalently, projective even [75,9,34]₂) code remains open, with four major new structural exclusions and a decisive scale calibration:**

1. **All odd prime-order automorphisms $p \ge 5$ are completely excluded.** Any projective even $[75,9,34]_2$ code has automorphism group order dividing $2^a 3^b$ (all primes $p \in \{5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67, 71, 73\}$ are proved UNSAT).
2. **The CodeTables $[74,8,34]_2$ and $[76,9,34]_2$ neighborhoods are excluded.** The known $[76,9,34]_2$ yields zero even $[74,8,34]_2$ shortenings; the known $[74,8,34]_2$ is isolated under 2/3-column equal-XOR exchanges and admits no odd-row lift to $[75,9,34]_2$ (exact maximum odd distance 31).
3. **New global Gram-image and $[78,9,36]_2$ reduction theorem.** Combining Gate 2 and Gate 6 proves $|G_1/G_0| \le t = |P \cap \operatorname{im}(G G^T)| \le \min(2^{9-h}-1,\, 75 - g(h,36))$, killing 3 of the 4 surviving Gate 2 split witnesses, and proves that in the anisotropic $h = 7$ genus ($t = 0$) existence is equivalent to puncturing a projective doubly-even $[78,9,36]_2$ code along a 3-point line.
4. **Cumulative verified residual exclusions reach 358,777.** Gate 7 independently verified **7,684** new projective even $[42,8,18]_2$ parents (total lower bound **7,759**, one-hop scale estimate **$16{,}917 \pm 2{,}313$**, proving naive parent-by-parent exhaustion infeasible) and completely decided **77** high-priority new parents (**3,090** distinct UNSAT orbits, including the $|\operatorname{Aut}| = 36$ parent `N02123`), with **5** low-$B_3$/high-symmetry parents (`52` orbits) explicitly recorded as timeout outliers.

| Quantity | Count |
|---|---:|
| Verified new inequivalent projective $[42,8,18]_2$ parents (strictly disjoint from Gate 5's 75) | 7,684 |
| Total verified projective $[42,8,18]_2$ parents (Gates 5 + 7 lower bound) | 7,759 |
| Exact GL(8,2) collision tests across all 7,759 parents | 9 (all non-isomorphic) |
| Gate 7 completely decided Tier-1 parents (all UNSAT) | 77 |
| Gate 7 distinct new UNSAT projective-parent residual orbits | 3,090 |
| Explicitly recorded timeout outlier parents (orbits) | 5 (52) |
| Missing orbits across all 82 started parents | 0 |
| Cumulative distinct UNSAT residuals (Gates 5 + 6 + 7) | 358,777 |
| Total frozen `./gate3_walsh` native CPU-hours (complete / outlier) | 38.58 (27.90 / 10.68) |

---

## 1. Direct structural attacks on projective even $[75,9,34]_2$

### 1a. Prime-order automorphism classification (`gate7_automorphisms.json`)
- **All odd primes $p \ge 5$ (19 primes from $p = 5$ through $p = 73$) are 100% excluded (UNSAT).**
  - Primes $p \in \{11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67, 71, 73\}$ are excluded by $\operatorname{ord}_p(2)$, length, and moving-character average bounds.
  - Prime $p = 7$: all 12 module/cycle classes UNSAT, including `moving_multiplicity = 2, blocks = [11, 13]` decided in 0.77 s (`gate7_auto_seven.json`) and `[11, 11]` proved via `seven_isotypic_lines`.
  - Prime $p = 5$: all 8 classes UNSAT, closing the final two subcases `c = 13, r = 10` (`gate7_auto_13.json`, 11.45 s) and `c = 15, f = 1, r = 0` (`gate7_auto_15.json`, 3.26 s), plus all five moment profiles of `c = 14, r = 5` (`gate7_auto_moments.json`, $< 0.07$ s each).
- **Prime $p = 3$**: 25 classes proved UNSAT by moving-character average and fixed-cycle Griesmer bounds; the 3 full-cycle (`c = 25, r = 0`) subcases (`moving_multiplicity ∈ {2, 3, 4}`) timed out at 300 s each in CP-SAT (`gate7_auto_three_{2,3,4}.json`, recorded as `UNRESOLVED_TIMEOUT`); 12 partial-cycle subcases remain `UNTESTED`.

### 1b. Length-74 shortening and lifting probe (`gate7_len74_probe.json`)
- **CodeTables $[76,9,34]_2$**: across all $\binom{76}{2} = 2{,}850$ coordinate pairs, every pair lies in at least 9 weight-34 supports (range 9–35), yielding **0** even $[74,8,34]_2$ descendants.
- **CodeTables $[74,8,34]_2$ (Jaffe)**: full C++ enumeration of disjoint equal-XOR 2- and 3-column exchanges (`gate7_len74_exchange`) found **0** valid moves (isolated shell). Exact odd-row lifting using the 6 weight-52 words' local-join constraints checked all **73,728** surviving odd projective assignments in `4.82 s` and certified **UNSAT** (exact maximum achievable odd distance is **31**, two below the required 33).

### 1c. Global Gram-image & MacWilliams bounds (`gate7_global_bounds.md`, `gate7_global_bounds.json`)
- Verified independently via `python3 -B gate7_global_bounds.py --verify`.
- For $L = G G^T$ with kernel $H$ ($\dim H = h$) and image $U = \operatorname{im}(L)$, the quadratic character sums $G_0 = \sum_j (-1)^{j/2} A_j$ and $G_1 = \sum_j (-1)^{j/2}(75-2j) A_j$ satisfy $|G_1/G_0| \le t = |P \cap U| \le \min(2^{9-h}-1,\, 75 - g(h,36))$. This immediately excludes three of the four Gate 2 split witnesses (`a17_max`, `b33_or_above`, `b41`); only `a17_min` ($h = 5, t = 0, B_3 = 0$) survives.
- Imposing the Gate 6 theorem ($L x \notin P$ for every weight-34 message $x$) proves $t = 0$ in the anisotropic $h = 7$ genus, establishing an exact equivalence with puncturing a projective doubly-even $[78,9,36]_2$ code along a 3-point line $\{a, b, a+b\}$.

---

## 2. Projective even $[42,8,18]_2$ landscape and scale calibration (`gate7_landscape.json`, `gate7_parents.json`)

Starting from Gate 5's 75 projective $[42,8,18]_2$ parents (which all had $h \in \{0, 2\}$ and $d^\perp = 3, B_3 \in [8, 21]$), combined 2/3-column equal-XOR exchanges, stratified shortening-extension hops through $[41,7,18]_2$ seeds, and symmetry-group orbit searches (`gate7_explore.*`, `gate7_explore_sym.*`) produced **7,684** strictly new inequivalent projective $[42,8,18]_2$ parents (total verified lower bound **7,759**):

- **Hull dimensions discovered**: $h = 0$: `1,718`; $h = 2$: `4,190`; **$h = 4$: `1,488`**; **$h = 6$: `288`** (breaking well beyond Gate 5's $h \in \{0, 2\}$ band).
- **Dual weight $B_3$ range**: `3` to `23` (`B_3 = 3`: 2; `B_3 = 4`: 7; `B_3 = 5`: 39; `B_3 = 6`: 229; `B_3 = 7`: 526). **Zero $d^\perp \ge 4$ (42-cap, $B_3 = 0$) parents were found**, and `gate7_affine_cap` exhaustively ruled out three order-7 symmetric affine 42-cap actions (`gate7_affine_cap.out`).
- **High-symmetry ($|\operatorname{Aut}(P)| \ge 8$) parents discovered (6 total)**: `N07683` ($|\operatorname{Aut}| = 42, B_3 = 7, h = 2$), `N02123` ($|\operatorname{Aut}| = 36, B_3 = 5, h = 2$), `N07684` ($|\operatorname{Aut}| = 14, B_3 = 7, h = 2$), and three order-12 parents `N02316`, `N03846`, `N05652`.
- **Scale calibration**: the 75 Gate 5 parents shorten to 2,785 distinct even $[41,7,18]_2$ seeds across repeated-pair strata $m \in \{0, 1, 2, 3, 4\}$. Stratified Horvitz–Thompson sampling estimates **$16{,}917 \pm 2{,}313$** distinct projective parents reachable in **one shortening-extension hop alone** (with global total unidentifiable and likely much larger). **Exhaustive parent-by-parent enumeration of all projective $[42,8,18]_2$ codes is therefore computationally infeasible.**

---

## 3. Time-boxed exact lift batch & high-symmetry solver breakthrough

### Frozen Gate 3 solver batch (`gate7_manifest.json`, `gate7_audit.json`)
All decisions in the audited batch used the frozen Gate 3 binary `./gate3_walsh` (`SHA-256: 91b238690df9a7310e454ad9ada95063df572803abe8ca6c1e784fecf6134802`) in projective binary mode at distance 34.

| Stratum (complete parents) | Parents | Puncturing orbits (all UNSAT) | Native CPU-hours |
|---|---:|---:|---:|
| $h = 2$, high symmetry ($|\operatorname{Aut}| \ge 12$: `N02123`, `N02316`, `N05652`) | 3 | 18 | 4.07 |
| $h = 4$ (Tier-1) | 33 | 1,386 | 1.20 |
| $h = 6$ (Tier-1, low $B_3 \in \{8, 9, 10\}$) | 41 | 1,686 | 22.63 |
| **Total complete batch** | **77** | **3,090** | **27.90** |

Notable complete exclusion: **`N02123` ($|\operatorname{Aut}| = 36, B_3 = 5$)** had all 4 puncturing orbits time out at 90 s and 600 s, then all 4 completed **UNSAT** in the 3600 s tier (`2912.7–2945.8 CPU-s` each).

**Explicitly recorded timeout outliers (5 parents, 52 orbits, 10.68 native CPU-hours, 0 missing):**

| Parent | $|\operatorname{Aut}|$ | $h$ | $B_3$ | Orbits | Max deadline tested | Recorded CPU-s | Rank-2 $[78,9,36]_2$ branch (`gate7_fallback_w36`) |
|---|---:|---:|---:|---:|---:|---:|---|
| `N03846` | 12 | 2 | 6 | 7 | 3600 s | 29,605.8 | **UNSAT** (`44.65 s`) |
| `N07683` | 42 | 2 | 7 | 2 | 600 s | 1,380.0 | **UNSAT** (`109.57 s`) |
| `N07684` | 14 | 2 | 7 | 6 | 600 s | 4,140.0 | Not yet run |
| `N02559` | 6 | 2 | 3 | 13 | 90 s | 1,170.0 | Not yet run |
| `N02746` | 2 | 2 | 3 | 24 | 90 s | 2,159.9 | Not yet run |

### New algorithmic acceleration developed in Gate 7 (`gate7_fallback_rank2.md`, `gate7_sieve_check.json`)
Because low-$B_3$ / high-symmetry projective parents blow up the `mod8` cubic stage of `./gate3_walsh` (`> 1.4 \times 10^7` nodes on `N02123`), Gate 7 also derived and verified two exact accelerators:
1. **Shared rank-2 $[78,9,36]_2$ reduction (`gate7_fallback_w36.py`)**: excludes the anisotropic rank-2 quadratic branch simultaneously across every puncture of a parent. Verified UNSAT on `N02123` (`13.57 s`), `N02316` (`0.016 s`), `N03846` (`44.65 s`), `N05652` (`0.083 s`), and `N07683` (`109.57 s`).
2. **Reflected Gray-code quartic sieve (`gate7_sieve.cpp`, `gate7_sieve_check.json`)**: evaluates forced quartic relations incrementally over reflected Gray-code steps at the cubic stage; passed all planted, checkpoint, and frozen-solver oracle controls in `8.64 s`.

---

## 4. Recommendation for Gate 8

**Do NOT continue scaling brute-force parent-by-parent Walsh sweeps** — with $\ge 16{,}917$ one-hop projective parents and low-$B_3$ parents costing hours each under Gate 3's solver, brute-force parent exhaustion cannot resolve $[74,9,33]_2$. Instead, Gate 8 should pivot to the **highest-leverage global and algorithmic routes uncovered by Gate 7**:

1. **Direct classification / obstruction of projective doubly-even $[78,9,36]_2$ codes and the surviving global genus ($h=5, t=0, B_3=0$ and anisotropic $h=7, t=0$)**: Gate 7's Gram-image theorem collapsed the global MacWilliams landscape drastically (eliminating 3 of 4 Gate 2 spectra and linking anisotropic $h=7$ to doubly-even $[78,9,36]_2$). Extending the higher-order plane-count / triple-weight LP + SAT constraints from `gate7_global_planes.py` (which already showed individual tables fail higher aggregate split-dual rows!) is the cleanest route to a **global nonexistence proof** for $[75,9,34]_2$!
2. **Deploy and certify `gate7_sieve` + `gate7_fallback_w36`** to rapidly close the 5 low-$B_3$/high-symmetry Gate 7 outliers (`N03846`, `N07683`, `N07684`, `N02559`, `N02746`) and test if $p = 3$ automorphisms (`c = 25, r = 0` and partial-cycle strata) can be completely excluded using a custom C++ canonical-orbit solver (paralleling `gate7_auto_13` / `gate7_auto_15`, which solved $p = 5$ in seconds!).
3. **Targeted constructive search for $d^\perp \ge 4$ (42-cap) $[42,8,18]_2$ parents or new $[74,8,34]_2$ seeds**: since the sole surviving Gate 2 spectrum (`a17_min`) has $B_3 = 0$ ($d^\perp \ge 4$ on the length-75 code!), testing whether any projective even $[75,9,34]_2$ with $B_3 = 0$ (or any projective $[42,8,18]_2$ with $B_3 = 0$) exists directly targets the exact surviving loophole!

---

## Reproduction

Under WSL (`Ubuntu-22.04`) from `E:\codex_project\Time-Boxed`:
- `bash gate7_reproduce.sh --audit` — independently re-verifies all 7,684 new parents vs Gate 5 (exact GL(8,2)), all 77 complete batches (3,090 UNSAT orbits), all 5 outliers, the saved global bounds, and the frozen solver SHA-256.
- `bash gate7_reproduce.sh --verify-all` — additionally runs the `gate7_sieve` oracle suite and `gate7_fallback_w36` control + `N02123` replay.
- `bash gate7_reproduce.sh --resume [jobs] [cpu_hours]` — resumes the Part 3 pool from durable checkpoints.

[Full audit](gate7_audit.json) · [Batch manifest](gate7_manifest.json) · [Automorphisms](gate7_automorphisms.json) · [Length-74 probe](gate7_len74_probe.json) · [Global bounds](gate7_global_bounds.md) · [Landscape](gate7_landscape.json) · [Shared rank-2 reduction](gate7_fallback_rank2.md) · [Quartic sieve check](gate7_sieve_check.json) · [Reproduction script](gate7_reproduce.sh)
