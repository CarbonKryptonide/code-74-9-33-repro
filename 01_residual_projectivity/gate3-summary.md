# Gate 3 · Exact R47 lift search

**R47 is UNSAT.** Three fresh processes using the same binary on WSL logical CPU 0 completed in **2.357248, 2.258842, and 2.234957 seconds** wall time. The median was **2.258842 s**, the range **2.234957–2.357248 s**, and compilation took **4.125322 s** separately. Wall time includes native process launch, input, output, and exit. The 30-second native deadline, source and binary hashes, exact columns, counters, and completion flags are recorded with the results. [R47 record](gate3_r47.json) · [Exact stdin](gate3_r47.stdin) · [Build](gate3_build.json)

## What eliminated R47

R47 is entry 46 (zero-based) in `gate2_sample.json`, from seed `cyclic-D40-03`, with column XOR 128, 30 words of weight 17 and maximum weight 34. Both raw Gate 2 runs match the archived report. At the 30-second cap, 1,288,892,416 masks were visited in 28.911 s. At the 90-second cap, the run visited 3,665,293,312 in 87.255 s. Of those, 16,783,561 (0.458%) passed the projection bounds, and 17,992 spectra reached energy accounting. The 13,312 minimum was confined to that partial search. [Baseline cross-check](gate3_coverage.json)

Gate 2 solved the degree-four binary equations for the mod-16 digit, then enumerated the entire affine basis in Gray order. Its `mod16` counter increments upon entry with a fully specified mask, before the deadline and even/odd projection tests. A mask passing those tests enters the mod-32 linear system. Consistent final digits and remaining third-value choices produce spectra for Parseval and inverse-Walsh verification.

Gate 3 adds **one pruning rule**. At a partially assigned basis, a coordinate keeps both mod-16 residue domains while any remaining generator can toggle it. Otherwise it keeps the selected domain. For each coordinate take the least squared Walsh value over every remaining admissible weight, including the third value when present. The sum of these separate minima bounds every completion from below, even when the minimizing choices are mutually incompatible. It includes the origin's 1,156. A sum strictly above 8,704 eliminates the subtree because every binary support of size 34 has energy exactly 8,704. Invertible basis operations prioritize coordinates with large cost differences. Parity, translation normalization and final-digit checks are inherited. Multiset mode retains the original traversal because its energy is $256\sum_v x_v^2$. [Modified solver](gate3_walsh.cpp)

An independent GF(2) rank calculation found **34,897,822,027** raw masks across 278 affine spaces. Each timed run visited 96,823,568 tree nodes and rejected 48,390,796 on energy, including 47,817,978 before a complete assignment. Only **21,127** complete masks reached the original projection tests. **69** entered the mod-32 solver, which produced **zero** terminal spectra. Consequently every spectrum that the original R47 traversal could record has energy above 8,704. Its exact minimum and complete histogram remain unknown. [Independent census](gate3_prune_census.json)

## Regression

All 13 original planted supports were recovered exactly. Independent generator reconstruction checked all 511 nonzero words per lift, including six projective and seven multiset cases. Twelve fixtures exercised the third mod-16 value and one had coincident parity columns. These fixtures have target distances below 34. All 12 optimized Grassl decisions were UNSAT. The original full-enumeration path matched every frozen histogram bin and all 576 spectra. [Planted cases and decisions](gate3_verify_regression.json) · [Full histograms](gate3_verify_histograms.json)

The original binary plants had only one energy-tree node each. A less constrained version of plant 25 exercised **161 internal prunes** and recovered the same support as full enumeration. Both modes independently verified all 511 words at minimum distance 28. [Branch-pruning regression](gate3_verify_branch.json)

The serial pilot decided **60/60 UNSAT with zero timeouts**. Median wall time was **1.262 s**, the 95th percentile was **2.493 s** (nearest rank), and 58 cases finished in under 5 s. **R17** was slowest at **6.819 s**, followed by **P06** at **6.335 s**. They visited 131,935 and 131,073 mod-8 assignments respectively, compared with 278 for R47. [Every pilot run](gate3_benchmark.json)

## Next track

**Choose B, the repeated-pair parent stratum.** The 36 tested residuals in that stratum averaged **1.465 CPU s**. Four local length-40 seed matrices give exactly **2,374** inequivalent residuals. That tranche projects to **0.97 Walsh CPU-hours** at the pooled rate, or **1.22** when each seed's pilot mean is weighted by its known class count. At the published upper count of **352,798** dual-distance-two parents, the pooled rate projects to **143.5 Walsh CPU-hours**. The target even parents with exactly one repeated pair form a subset. These scenarios exclude generation and orbit reduction, and runtimes for unseen families can differ. [Local seed and archive audit](gate3_coverage.json) · [Published parent classification, Table 8 and following paragraph](https://arxiv.org/html/1907.10363)

Parity extension appends the residual column XOR. In this stratum that column already occurs, and puncturing either copy yields the same projective residual. Quotienting by its span and deleting the unique zero recovers the even length-40 seed. For coverage, exhaust all valid odd-row extensions of every eligible seed and retain one representative per orbit under row addition and the seed automorphism group. This handles duplicates within seeds, while canonical seed recovery separates different seeds. The published count is 172 length-40 seed classes. Four matrices are verified locally; the two checked repository archives did not supply the full list. The pilot excludes 36 repeated-pair residuals and 24 projective-parent residuals. The rest of both strata and the binary `[74,9,33]` existence question remain open in this search. [Seed classification](https://www.mdpi.com/2227-7390/13/15/2491) · [Published distance bounds](https://www.codetables.de/BKLC/BKLC.php?k=9&n=74&q=2)

## Reproduction

Run from the workspace under WSL.

```sh
taskset -c 0 python3 -B gate3_build.py
taskset -c 0 ./gate3_walsh < gate3_r47.stdin
python3 -B gate3_prune_census.py
python3 -B gate3_verify.py
python3 -B gate3_verify_branch.py
python3 -B gate3_benchmark.py --cpu 0
```
