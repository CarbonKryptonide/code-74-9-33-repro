# A weight-70 word is impossible in the order-three e=3 case

**Claim.** An even projective binary [75,9,34] code with an order-three automorphism whose complementary constituent has dimension three over F4 has no word of weight 70. This does not rule out such a code, or rule out an order-three automorphism. The last step is a finite exhaustive computation, not a Lean proof.

The reduction in ../global/weight-70.md leaves only 24 triple cycles and three stationary coordinates; the word b0 of weight 70 is fixed, with exactly 23 nonzero triple cycles and one nonzero stationary coordinate. The dimension of the binary fixed constituent is 9−2·3=3. Its generator columns on the three stationary coordinates are nonzero and distinct (projectivity, and the complement vanishes on these coordinates). If they had rank two, they would sum to zero, forcing every fixed word to have even stationary weight. Consequently the stationary projection is an isomorphism. No earlier computer-assisted rank-two exclusion is needed.

**Moving geometry.** The quaternary columns are nonzero projective points of PG(2,4), counted with multiplicity m. A zero column would repeat the three binary generator columns within its cycle. Every line L has weight z≤7: its quaternary defining functional gives a complementary binary word of weight 2(24−z)≥34. Multiplicity m(Q)≤2 at every Q, because the line weights on its five-line pencil sum to 24+4m(Q)≤35. A fixed word with moving weight w, stationary weight s and moving weight u on L gives, by adding it to the complementary word, mixed weight 48−2z+s−w+4u. This counts 3 on its nonzero cycles inside L, 1 on its nonzero cycles off L and 2 on all other cycles off L.

Let P be the point corresponding to the unique outside cycle of b0. Setting w=23, s=1 and u=z−1[P in L] in the mixed formula shows z≥4 off P and z≥6 through P. Summing the latter inequalities forces m(P)=2; the five line weights are exactly 7,7,6,6,6.

**Reduction to one binary assignment.** Choose the fixed word b whose stationary support is one of the other two singleton coordinates. Its stationary weight is one, and that of b+b0 is two. Let q be the common bit of the pair on the outside cycle, and g the moving weight of b among the 23 remaining cycles. Their moving weights are w=g+q and W=23−g+q. Pure fixed words must satisfy 3w+1≥34 and even, and 3W+2≥34 and even. Equivalently w≥11 is odd and W≥12 is even. Since w+W=23+2q, the only (q,g) are (0,11), (1,10), (1,12).

At any point i let h_i=m(i)−1[i=P] count the inside cycles and let x_i (an integer from 0 to h_i) count those with b-bit one; require sum(x_i)=g. On each line write A=sum_L x_i, H=sum_L h_i, and d=q·1[P in L]. The two mixed-distance conditions are

    48−2z+1−w+4(A+d) ≥ 34,     48−2z+2−W+4(H−A+d) ≥ 34.

These are necessary even when the fourth through seventh nonzero fixed words are ignored. There is no choice satisfying them.

**Standalone certificate.** Run `node direct.js` (Node 18+; built-in library only, no cutoff). Generate PG(2,4) over the polynomial X²+X+1. Choose coordinates P=(1,0,0); the GL(2,4) action on the quotient by P is transitive on ordered pairs of distinct projective directions, so its first two pencil lines may be assigned weight 7. The other four entries on each pencil line range independently in {0,1,2}, with totals respectively 5,5,4,4,4. Of 1,755,904 vectors, 1,456 meet the other 16 line bounds. No orbit reduction is used for these 1,456 maps. For each map test all three (q,g). Depth-first search over x_i prunes a node only if its desired global sum or a line interval cannot be reached with the remaining capacity. Counts:

    {"raw":1755904,"admiss":1456,"cases":4368,"nodes":34237668,"solutions":0}

**Second replay.** `node replay.js` uses a separate geometry implementation and full fixed-column label constraints. Up to the computed 576-element group stabilizing P and the pair of heavy lines, the 1,456 maps give nine orbits (the code checks the full image count). Thirteen globally admissible profiles produce 117 systems. Of these, 58 fail during propagation and 59 enter a finite search (23,779 nodes in total); no timeouts or solutions. Its fixed-column labeling solver was adapted from the earlier c75-d18/w18/labels.js proof for this batch. This second check is not needed by the standalone certificate.
