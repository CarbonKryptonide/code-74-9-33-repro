# Order-three exclusions for a hypothetical even projective binary [75,9,34] code

**Result:** No order-three coordinate automorphism has 22 or 23 triple cycles. Its complementary constituent cannot have dimension two over F4 for any cycle count. This is a computer-assisted branch exclusion, not a nonexistence proof for the code, nor a proof that its automorphism group has no element of order three.

Read PROOF.md first. The companion notes give the maximum-weight bound and the hand parts. The with-fixed-coordinates and rank-three notes describe earlier stages; their statements of open branches are historical, superseded where PROOF.md closes them.

## Reproduce

With Node.js 20 or later and no third-party packages, run `node verify.js`. This command runs all five entries afresh sequentially, checks exit status and exact coverage counters, and checks that no witness was returned. Independently replayed on Node.js v24.22.3; the slowest branch took about 21 seconds in the parallel audit run. Recorded outputs are included in `*.log`.

The remaining candidates after the exclusions collected here have e=1 with 17–21 cycles, e=3 with 24–25, or e=4 with 25, before any other independent branch-specific exclusions. A permutation type is not a claim of existence. For c=24 and e=3, the earlier result separately rules out fixed-coordinate projection rank two. No external LP envelope or private solver run is used.

