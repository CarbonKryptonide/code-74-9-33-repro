# Twisted Gauss sums in the 17-cycle case

Consider a hypothetical projective even binary [75,9,34] code with an order-three automorphism consisting of 17 triple cycles and 24 fixed positions and with a two-dimensional binary complementary constituent. Let B be its seven-dimensional fixed subcode. Let F and A be the sets of 24 fixed and 17 moving generator-column labels in F₂⁷, respectively. The previous split-weight proof gives a common nonzero sum p = sum F = sum A, excludes zero from A, and gives G = Σᵤ (−1)^q(u) in {−16, −32, −64}, where q(u) is half the full binary weight of the fixed word modulo two. [Derivation and prior certificate](one-quaternary-dimension.md).

Define J = Σᵤ (−1)^(q(u) + u·p). Then J is either G or zero. If G = −64, then J is zero; in this case p is nonzero on the five-dimensional radical of q and the fixed projection has at most 16 words of weight nine. If G = −16, the projection has at least six words of weight nine, so it has minimum distance exactly nine. In terms of the full code, the three values of G correspond to hull dimensions 1, 3 and 5 respectively. Thus in the hull-dimension-one case all six published [24,7,10] generator classes can be skipped without enumerating them. In the hull-dimension-five case, a fixed projection with more than 16 minimum words can be discarded before solving for A.

## Weight identities and the certificate

Let w and s denote the weights of u on A and F. The weights of the four full codewords determined by u are 3w+s and three copies of 34−w+s. For u≠0 this gives 3w+s≥34 and s≥w; evenness gives s≡w (mod 2). These are the only bin restrictions in the checker. In particular s≥9, and s=9 implies w=9 and q=0. Since p≠0, 63 of the 127 nonzero messages have even w, and w mod 2 is u·p. For i,j let Dᵢⱼ count zero-sum choices of i distinct members of A and j distinct members of F. Orthogonality of characters gives
```
Σ_(u≠0) −K_i(17,w)K_j(24,s) = C(17,i)C(24,j) − 128D_ij.
```
Here C(n,i) denotes the binomial coefficient and K the binary Krawtchouk polynomial. The exact zero counts used by the checker are D₀₁, D₀₂, D₁₀, D₂₀ and D₀,₂₄. The first four follow from each label set having distinct nonzero members. The last follows from p≠0. For other rows, Dᵢⱼ≥0 gives the upper bound with the same binomial term.

The signed Gauss rows have values (−1)^q and (−1)^(q+w), with right sides G−1 and J−1 after removing the zero word. Exact rows may use either sign. The first integer combination in the checker is nonnegative on each of the 80 allowed bins, yet its upper bound is −5,386, −6,106 or −7,546 respectively when J=−G. The second combination additionally assumes N(9,9)≤5. With G=−16 and J≤0 its upper bound is −22,852, despite again having nonnegative coefficient on every bin. That proves N(9,9)≥6 under G=−16. The integer certificate uses neither the global B₃ bound nor the maximum-weight bound, and the replay does not require a solver or published generator matrices.

## Interpretation of the twist

Let R be the radical of the alternating form b polarizing q. The nonzero G implies q|R=0. If p is nonzero on R, translation by a radical vector negates the summands in J and gives J=0. Otherwise u↦u·p equals b(u,t) for a suitable t well-defined modulo R, and J=(−1)^q(t)G by translation. The first certificate therefore excludes the sign flip. It also means that whenever p annihilates R, its induced vector on the nondegenerate quotient must be isotropic.

When G=−64, the quotient has dimension two and negative Gauss sum −2. Its unique isotropic vector is zero. As p≠0 it cannot arise from the zero vector, so p is nonzero on R and J=0. The set q=0 is then exactly R, of dimension five, and only 16 of its words have odd u·p. Each s=9 message is among those 16. This supplies the upper limit without a separate integer certificate.

The result still permits 17 cycles, and the 24- and 25-cycle branches in the complementary dimension-three case are unaffected. For the fixed distances, the published classification derives all six [24,7,10] classes and 188,572 [25,7,10] classes before evenness or parity-puncture filtering. To screen a parity extension, remove the marked column, keep distinct nonzero remaining labels, and compute the 127 nonzero weights. [Bouyukliev–Jakobsson, Table 2](https://arxiv.org/pdf/1006.0109#page=5) · [Independent six-class count by Jaffe](https://www.sciencedirect.com/science/article/pii/S0012365X99001351) · [Generator reproduction procedure](https://pmc.ncbi.nlm.nih.gov/articles/PMC7340884/).
