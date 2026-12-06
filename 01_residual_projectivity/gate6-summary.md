# Gate 6 · Repeated-pair parity parents

**Every one of the 352,797 repeated-pair residual classes is UNSAT. Any binary [74,9,33]₂ construction must therefore have projective parity parents for all its weight-34 residuals in its even extension. Existence remains open in the projective-parent family beyond the 2,890 Gate 5 exclusions.**

| Quantity | Count |
|---|---:|
| Verified inequivalent length-40 seeds | 172 |
| Eligible seeds with complete extension manifests | 172 |
| Normalized odd-row extensions generated | 427,384 |
| Distinct repeated-pair residual orbits generated | 352,797 |
| Fresh completed decisions | 350,423 |
| Exact Gate 4 decisions reused | 2,374 |
| Generated orbits without a recorded attempt | 0 |
| Attempted orbits still unresolved | 0 |
| Fully decided seeds | 172 |
| Cumulative UNSAT residuals including Gate 5 | 355,687 |

## Catalog and orbit coverage

Two- and three-column equal-XOR exchanges from the supplied seeds reached a closed set of 167 classes. For an even code these exchanges change each word weight by 0 or ±2. The distance screen therefore needs only the weight-18 words. Translating four selected columns by one common seven-bit vector found five further hull-dimension-one classes. The four-column test also screens weight-20 words. The catalog replays all discoveries, preserves repeated columns, and checks all 127 nonzero weights, rank and hull dimension.

All 172 classes are even, zero-free and have column multiplicity at most two. Of 14,706 pairs, multiplicity and weight-incidence invariants separate all but three. Exhausting the possible independent basis images distinguishes the remaining three. The hull counts 33, 62 and 77 at dimensions 1, 3 and 5 match the complete published classification. [Table A5, Optimal Linear Codes and Their Hulls](https://www.mdpi.com/2227-7390/13/15/2491)

At length 40, 171 seeds are projective. The supplied fifth seed has the sole repeated column pair. All 172 seeds admit projective residual extensions. [Per-seed generation counts](gate6_orbits_index.json)

| Hull dimension | Seed classes | Generated orientations | Residual orbits | Completed UNSAT |
|---:|---:|---:|---:|---:|
| 1 | 33 | 76,619 | 40,725 | 40,725 |
| 3 | 62 | 107,859 | 83,943 | 83,943 |
| 5 | 77 | 242,906 | 228,129 | 228,129 |

For each seed the extender appends one projected zero and traverses all normalized odd-row orientations. A doubled projected point uses both lift bits, and the zero lifts to the parity column. The manifest partitions all admissible orientations under the seed automorphisms and row additions. Each representative has 41 distinct nonzero columns, rank eight and minimum distance 17. Quotient by its column XOR followed by deletion of the zero recovers the seed. This canonical recovery separates residuals from distinct seeds. A projective residual's parity parent can have only the one pair created by appending its XOR. Gate 5 covers a disjoint projective-parent family.

The supplied fifth seed produced 1,620 normalized orientations under a column-space automorphism group of order 60. It has 26 orbits of size 60 and two of size 30. All 28 completed UNSAT, using 20.379 native CPU-seconds.

The one-pair parents account for 352,797 distinct classes. The fifth seed also yields a length-42, rank-eight, minimum-distance-18 parent with two doubled columns, 64 and 128. Puncturing one coordinate leaves a repeated pair in that parent. Its 255 nonzero weights were verified directly. This additional class accounts exactly for the difference from the published total of 352,798 dual-distance-two parents. [Two-pair parent and weight enumerator](gate6_parent_count_witness.json) · [Published count following Table 8](https://arxiv.org/html/1907.10363)

## Lift search and reproduction

The accepted Gate 3 executable ran in projective binary mode at distance 34. Fresh attempts accounted for 364,372.757 recorded native CPU-seconds (101.215 CPU-hours), with 0 attempts lacking CPU timing. The per-seed active solve intervals sum to 24,414.232 seconds. Per-seed timing, retries and outstanding keys are in the audit. Snapshot time 2026-12-02T17:25:33.387362+00:00.

Under WSL, run `bash gate6_reproduce.sh` for an independent workspace-local replay. Use `bash gate6_reproduce.sh --resume` for the current checkpoints. For one residual, run `python3 -B gate6_solve.py --payload 'ORBIT_KEY' | ./gate3_walsh`. The payload contains the projective flag, time limit and exact Walsh domains.

[Seed matrices and discovery records](gate6_catalog.json) · [Per-seed orbit manifests](gate6_orbits/) · [Per-orbit decision ledgers](gate6_decisions/) · [Audited counts and per-seed runtimes](gate6_audit.json) · [Reproduction script](gate6_reproduce.sh)
