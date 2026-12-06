# Gate 5 · Grassl projective-parent family

**None of the 2,890 inequivalent projective [41,8,17]₂ residuals in this one-step family admits an even [75,9,34]₂ lift.** The completed decisions comprise 2,866 fresh UNSAT searches and 24 certified Gate 3 exclusions. The final reconciliation found zero missing or unresolved orbits. Together with Gate 4, this excludes **5,264 distinct residual classes**. The existence of a binary [74,9,33]₂ code remains open outside these families.

| Parent set | Inequivalent parents | Coordinate positions | Puncturing orbits | Fresh UNSAT | Reused UNSAT |
|---|---:|---:|---:|---:|---:|
| Matched to Gate 2 | 58 | 2,436 | 2,176 | 2,152 | 24 |
| Outside the Gate 2 archive | 17 | 714 | 714 | 714 | 0 |
| **Total** | **75** | **3,150** | **2,890** | **2,866** | **24** |

## Generation and equivalence

All 12 seed extenders finished. For Grassl coordinate representatives 0, 1, 2, 3, 4, 5, 6, 8, 9, 25, 29, 41, they emitted **5, 3, 11, 16, 5, 22, 4, 5, 2, 4, 2, 11** normalized extensions, respectively. All 90 were parity-extended and retained through exact linear equivalence testing. The 17 additional parents have sources at coordinates 3 (15 parents), 5 (one), and 29 (one). This accounts for both equal-enumerator seed pairs and the sampling-signature collision at coordinate 5. [Generation manifest, source maps, and archive correspondence](gate5_generation.json)

The 75 parents all have rank 8, even weights, minimum distance 18, and 42 distinct nonzero columns. Their actions on columns give 2,750 orbits of size one, 80 of size two, and 60 of size four. Every puncturing representative has rank 8 and minimum distance 17, and its column XOR recovers its removed point. A residual equivalence therefore extends to a parent equivalence carrying one removed point to the other. An independent basis search verified parent inequivalence, the full automorphism groups and each exported orbit. [Parents, group maps, and residual columns](gate5_manifest.json) · [Audit code](gate5_audit.py)

## Lift decisions

For each of R01–R12 and P01–P12, the recorded invertible map takes the pilot's parity point to the chosen removed point and maps its 41 columns onto the exported representative. All 24 keys are distinct. The accepted Gate 3 binary solved the remaining 2,866 representatives at distance 34 in projective binary mode. All searches completed within the first 90-second limit. The ten-worker batch used **572.550 s wall** and **5,646.409 fresh solver CPU-seconds**. The longest fresh search, H018:123, took **49.737 s wall**. [Pilot maps](gate5_pilots.json) · [Per-orbit decisions](gate5_results.json) · [Attempts](gate5_attempts.jsonl) · [Session timings](gate5_sessions.jsonl)

The audit checked the disjointness criterion on every residual in both manifests. In Gate 5 the XOR is absent from the 41 columns and its addition gives a projective parent. In all 2,374 Gate 4 classes it is present and its addition creates a repeated pair. This property is invariant under code equivalence. The exclusion covers the four Gate 4 seeds and the 75 projective parents obtained here by one extension step. [Final reconciliation](gate5_audit.json)

## Reproduction

From the workspace in WSL, run `bash gate5_reproduce.sh`. It regenerates the family and runs the batch and audit in a fresh workspace-local directory. To audit the delivered results alone, run `python3 -B gate5_audit.py`. To solve one saved representative, run `python3 -B gate5_batch.py --payload H018:123 | ./gate3_walsh`, substituting the desired orbit key. [Reproduction script](gate5_reproduce.sh)
