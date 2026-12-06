# The 17-cycle branch with one quaternary dimension has no hull of dimension one

This is a computer-assisted exclusion of a specific subcase of a hypothetical projective even binary [75,9,34] code. Under a 3-automorphism with 17 triple cycles and one quaternary complementary dimension, the full binary hull has dimension 3 or 5. The 17-cycle branch itself remains open.

## Inputs

The earlier signed split-Krawtchouk certificates are supplied here in `code-75-9-34-one-quaternary-dimension.js`; the corresponding reductions are documented in the identically named Markdown file. They give the following for this branch:

1. The 17 moving-cycle labels A and the 24 fixed-coordinate labels F are each sets of distinct nonzero elements of F₂⁷.
2. The two sums of labels are equal to a common nonzero p.
3. The fixed part has negative quadratic Gauss sum G.

The complement has binary dimension two; its three nonzero words all have weight 34, each with half-weight 1 modulo 2. The associated polar form is nonsingular. Fixed and complementary words are orthogonal, so the full hull radical dimension equals that of the seven-dimensional fixed part. If the hull dimension were 1, the fixed alternating form would have rank six. As G is nonzero and negative, G=−16. The standard magnitude follows by squaring the sum: summing over translations vanishes off the radical, and its two elements have q=0. For J=Σᵤ(−1)^(q(u)+u·p), if p is nontrivial on the radical then J=0 by translation. Otherwise the twist is an inner product with some vector in the alternating quotient, where completing the square gives J=G or −G. Thus J∈{−16,0,+16}.

## Exact rows

For u in F₂⁷ write w,s for its evaluations' weights on A,F. The full fixed word has weight 3w+s and each of the three other words from the same u has weight 34−w+s. For u≠0 the minimum weight gives 3w+s≥34 and s≥w. Evenness gives w+s even. The elementary maximum-weight argument in `maximum-weight.md` gives 3w+s≤70. These restrictions leave 77 pairs (w,s). Let N(w,s) be the nonnegative integer multiplicity of the corresponding pair, excluding u=0; the sum is 127.

Let D(i,j) count pairs of subsets of A,F of sizes i,j with combined sum zero. With K the binary Krawtchouk polynomial, Fourier orthogonality gives the exact identity
```
-Σ_(w,s) K_i(17,w) K_j(24,s) N(w,s)
    = binom(17,i) binom(24,j) - 128 D(i,j).
```
The left side is at most the binomial product by D(i,j)≥0. The single- and two-column counts in either set vanish by distinct nonzero labels. D(17,0)=D(0,24)=0 because their sums are p≠0. Other equality rows are the all-bin count, 63 nonzero messages with even w, the signed sum of parity of s (−1), and the two half-weight parity rows giving G−1 and J−1. The subtraction of 1 always omits the zero message. In particular, q=(3w+s)/2 modulo 2.

## Replay

Run `node code-75-9-34-one-quaternary-dimension.js` for the inputs from the earlier split treatment, then `python3 check-hull-one.py` for the new exclusion. Only standard libraries and exact integer operations are used in the replay. The optional search script `make-hull-one.py` uses a numerical LP to *discover* multipliers, not to justify the result. The exact replay checks row signs, all 77 componentwise coefficients, and the rounded integer side of every inequality; no reliance on the LP solver is required. The certificates are small rationals represented by integer numerators and a common positive denominator, and the signed row multipliers are checked independently of how they were obtained.

At J=+16, a direct Farkas combination is contradictory. At J=−16, signed bounds force N(9,9)=7 and then both D(4,0)≥14 and D(4,0)≤13. At J=0, the possible values of N(9,9) are 6 through 10. Cases 6 and 7 contradict D(4,0); cases 8 and 9 force D(3,0)=D(1,1)=0 and N(4,22)=1. Case 8 then gives inconsistent bounds on N(11,11), and case 9 first forces N(5,19)=0 and then contradicts N(6,16). Case 10 gives inconsistent bounds on N(5,19). The total is 30 verified signed bounds plus the direct Farkas certificate. This excludes all twists in hull dimension one, without classifying [24,7,10] or [25,7,10] seeds.
