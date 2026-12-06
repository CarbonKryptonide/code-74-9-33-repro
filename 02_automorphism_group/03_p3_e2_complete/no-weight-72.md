# A projective even binary [75,9,34] code cannot have a word of weight 72

This removes collapsed fixed weight 24 in the 25-cycle order-three case without relying on the reported global envelope.

Suppose b has weight 72. For each c write i for its weight on supp(b) and j for its weight on the other three coordinates. For c other than 0,b, both c and c+b are nonzero, so i+j≥34 and 72−i+j≥34. Thus |i−36|≤2+j and the slack Δ=(2+j)²−(i−36)² is nonnegative. The 512 uniform codewords of a projective code have independent fair bits in any two coordinates: their corresponding binary generator columns are nonzero and distinct, hence linearly independent. Consequently E j=3/2, E j²=3, and E(i−36)²=72/4=18. Therefore sum over all c of Δ is 512(13−18)=−2560. At each of 0 and b, Δ=4−1296=−1292. Hence the sum of Δ over all other words equals 24.

Consider the subcode K formed by vanishing at the three outside positions, of dimension at least 9−3=6. It contains b and is even. On K, Q(c)=wt(c)/2 mod 2 is a quadratic form, since Q(c+d)−Q(c)−Q(d) equals the binary inner product. If the polar form is zero, Q is linear and at least half its values are zero. Otherwise choose u,v with polar form 1. On each coset of span(u,v) the sum of Q over its four vectors equals 1 modulo two, so at least one of the four is zero. Thus K has at least 2^(dim K−2)≥16 zeros of Q.

For c in K other than 0,b the allowable even weights are 34, 36, 38. A zero of Q among these has weight 36, so contributes Δ=4. The two extreme words are zeros, leaving at least fourteen words of weight 36 and slack at least 56, contradicting the exact total 24. Therefore the weight-72 word cannot exist. This is a short elementary proof, not an assertion that the other weights ruled out by the user's global envelope were independently excluded.

## Weight 74 and the full bound

If b has weight 74, let i count support weight, j the single outside bit. For c other than 0,b, require |i−37|≤3+j. The sum of Δ=(3+j)²−(i−37)² over all 512 words is 512((9+16)/2−74/4)=−3072. Each of 0,b contributes 9−37²=−1360, leaving −352 on the nonnegative terms, impossible. Since all weights are even and at most 75, the two elementary arguments independently prove w_max(C)≤70 under projectivity, without any spectral LP certificate.

