# Gate 4 · Four-seed exclusion for the binary [74,9,33] problem

**None of the 2,374 inequivalent projective [41,8,17] residuals arising from the four local repeated-pair seeds admits an even [75,9,34] lift.** All 2,374 orbit keys have a complete UNSAT decision. There are zero missing or unresolved cases. The other repeated-pair seed families and the projective-parent stratum remain open, so this exclusion does not decide existence of a binary [74,9,33] code.

| Length-40 seed | Normalized extensions | Orbits, all UNSAT | Fresh | Reused | Unresolved | Fresh solver CPU seconds |
|---|---:|---:|---:|---:|---:|---:|
| cyclic-D40-01 | 668 | 168 | 160 | 8 | 0 | 185.957 |
| cyclic-D40-02 | 833 | 833 | 822 | 11 | 0 | 288.284 |
| cyclic-D40-03 | 844 | 39 | 31 | 8 | 0 | 37.378 |
| cyclic-D40-04 | 1,334 | 1,334 | 1,325 | 9 | 0 | 500.559 |
| **Total** | **3,679** | **2,374** | **2,338** | **36** | **0** | **1,012.178** |

## Coverage and search

The extender finished every left assignment for all four seeds and emitted every admissible normalized odd row. Seed automorphisms act on the singleton labels. Adding an even row restores the fixed-basis normalization. The manifest records the least integer orientation mask in each orbit, its 41 columns and every member mask. The audit reconstructed these orbits, checked disjointness and size sums, and matched all four archived orbit-size histograms during generation. Quotienting each residual by its column XOR and deleting the unique zero recovered its seed. The four seeds have distinct weight enumerators. Direct enumeration of the 256 row combinations for each representative verified rank 8 and minimum distance 17; all 41 columns were distinct and nonzero. [Representative manifest](gate4_manifest.json) · [Manifest generator](gate4_manifest.py) · [Audit](gate4_audit.json)

Seed 03 was searched first. Each reused Gate 3 input matched the actual columns of a normalized member of its orbit, including R47. The 2,338 other representatives ran through the accepted Gate 3 binary in projective mode at distance 34. Every recorded fresh solve finished within its initial 90-second limit. The audit reconciled each decision with its orbit, the solver digest, and either a completed native run or the original pilot record. [Per-orbit decisions](gate4_results.json) · [Checkpoint by orbit key](gate4_attempts.jsonl)

## Measured time

Manifest generation and its checks took **10.207 s wall** and **10.147 s CPU**. The 2,338 completed fresh searches used **1,012.178 solver CPU-seconds** (0.2812 CPU-hours), with up to ten single-threaded processes. The 36 reused decisions account for **52.724 CPU-seconds** incurred in Gate 3.

The batch resumed after checkpoint 1,392. **243.822 s** elapsed from the first checkpoint to final completion, including the interruption. The two recorded active intervals sum to **110.723 s**: 71.286 s from first to last checkpoint before interruption and 39.438 s on the resumed batch's monotonic timer. The first interval excludes startup and any uncheckpointed tail. [Session timings](gate4_sessions.jsonl)

## Reproduce

From the workspace under WSL, run `bash gate4_reproduce.sh`. It creates a new Gate 4 directory within the workspace, regenerates the manifest, solves the 2,338 fresh orbits and audits all 2,374 decisions. To audit the delivered run alone, use `python3 -B gate4_audit.py`. To rerun one representative, pipe `python3 -B gate4_batch.py --payload 'ORBIT_KEY'` into `./gate3_walsh`, substituting its manifest key. [Reproduction script](gate4_reproduce.sh) · [Batch driver](gate4_batch.py) · [Audit code](gate4_audit.py)
