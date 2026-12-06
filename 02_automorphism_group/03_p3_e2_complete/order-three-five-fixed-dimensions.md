# Order-three automorphisms on 25 cycles

Consider the order-three branch with 25 cycles and no fixed coordinates for a hypothetical projective even binary [75,9,34] code C. Its fixed subcode cannot have dimension five. The cases of fixed dimensions one and three are not excluded here, nor are the permutation types with fixed coordinates.

## Standard decomposition and the weight formula

Let σ act on the 25 triples. The projector 1+σ+σ² splits C as its fixed subcode and its even-on-each-triple subcode E. The fixed subcode collapses to a binary length-25 code B by replacing each constant triple by its bit. The sum of the weights on C is even word by word. Since triples repeat a fixed bit three times, B is even and each nonzero b has weight w≥12. On each even triple identify 000 with 0 in F4 and the other three patterns with the three nonzero symbols so σ acts by multiplication by one primitive cube root. E is F4-linear and a nonzero symbol contributes binary weight two. No coordinate of E is identically zero. If it were, all words of C would be constant on the corresponding triple, giving repeated generator columns, against projectivity. The decomposition is the usual odd-prime automorphism decomposition, with no self-dual or LCD hypothesis used. [Standard decomposition reference](https://arxiv.org/abs/2108.01417).

If b is active on w triples and a word of E is nonzero on t triples, with intersection size s, their binary sum has weight 2t+3w−4s. On an active triple of b, adding 111 replaces weight 0 by 3 or weight 2 by 1. The fixed dimension is odd because the dimension of E over F2 is even. Possible fixed dimensions are 1,3,5,7 (nontrivial action). Dimension seven is impossible even from the fixed code alone: the binary Griesmer lower bound for [25,7,12] is 26.

## Excluding fixed dimension five

If dim B=5, then E has dimension two over F4. Partition its 25 nonzero columns into the five projective column classes of PG(1,4), with sizes a_i. For each class i there is a nonzero E-word whose zero coordinates are exactly that class. Its binary weight is 2(25−a_i)≥34, so a_i≤8. For a nonzero b of B, let w_i be its weight in class i. The mixed word using the E-word with these zeros has t=25−a_i and s=w−w_i. Its required weight at least 34 gives

    4w_i ≥ 2a_i + w − 16.

Each restriction B→F2^{a_i} with a_i≥3 is injective, since w≥12 makes the right side positive for every nonzero b. Such a restriction has dimension five and minimum weight at least ceil((a_i−2)/2). Sizes 3 and 4 fail injectivity. Size 5 requires distance 2, excluded by the Griesmer lower bound 6. Size 7 requires distance 3, excluded by the Griesmer lower bound 8. Size 8 also requires distance 3, excluded by Hamming sphere packing since 32×(1+8)>2^8. Thus every class size belongs to {0,1,2,6}. The five sizes sum to 25, forcing (6,6,6,6,1) up to order.

In each size-6 class, the restriction is binary [6,5,≥2], hence the even-weight subspace. All four restricted weights are even. Therefore the singleton coordinate of every b is zero, by global parity. Its inequality with a_i=1 then gives w≤14. Every nonzero b has some weight-2 restriction among the four even classes, since otherwise each would have weight at least four and w≥16. Applying the inequality in a size-6 class with w_i=2 gives w≤12. Thus all 31 nonzero b have weight 12. Their total weight would be 372. Each of the 24 non-singleton coordinates is a nonzero linear functional on B and contributes 16 to the weight sum, totaling 384. Contradiction.

## Related audit observations

- Projectivity makes the coordinate action faithful on the nine-dimensional binary code. The only possible odd primes ≤75 in GL(9,2) are 3,5,7,17,31,73, by factoring ∏_{i=1}^9(2^i−1). The last three can be excluded without search. The nontrivial constituent dimension divisible by ord_p(2) gives fixed dimensions 1,4,0 respectively. For p=17 at least seven coordinates are fixed but at most one nonzero column can be fixed. For p=73 at least two are fixed but no nonzero column can be fixed. For p=31 the fixed-column cap is 15, so the permutation must have two 31-cycles and 13 fixed coordinates. Projection of the dimension-four fixed code onto its two cycle bits must be injective because a zero-cycle word would have weight at most 13. This is impossible.
- If the user’s exclusions for all odd primes 5–73 stand, then the group order really is a product of powers of 2 and 3. An open p=3 case prevents a 2-group conclusion, but is consistent with this smoothness statement. Cauchy's theorem plus the embedding into S75 suffices. The assistant’s separate review conflated the two statements.

