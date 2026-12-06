# At 23 triple cycles, the six fixed coordinates have rank at least four if the quaternary constituent has dimension two

Assume a binary projective even [75,9,34] code with an order-three automorphism, 23 triple cycles and six fixed coordinates. In the case under consideration the complementary constituent E has quaternary dimension two and the fixed constituent B has binary dimension five. The 23 nonzero quaternary columns belong to five classes of PG(1,4), of sizes a_i≤6 because E has minimum distance at least 17. For any nonzero b in B let w be its weight across the 23 collapsed cycle coordinates, s its weight on the six fixed coordinates, and u_i its moving weight in class i. As before, 3w+s≥34 and w≡s mod 2. Adding an E word zero precisely on class i gives the mixed weight inequality 4u_i≥2a_i+w−s−12. Summing over classes gives w≤5s+14...

Suppose the projection S to the six fixed coordinates has rank three. Its six generating columns are distinct and nonzero by original binary projectivity. They are six of the seven nonzero points of F2³. Thus S is the simplex code with one column removed. Its nonzero weights are 3 and 4, and all words of weight four lie in the rank-two subspace of messages that annihilate the omitted column.

A class of size at least five has injective B restriction. Indeed u_i=0 would imply w−s≤2, whereas 3w+s≥34 and s≤6 imply w−s≥4. If a_i=5, the injective restriction is an isomorphism onto F2^5. The inverse images of the five unit vectors form a B basis, and u_i=1 forces w−s≤6, hence s≥4. All five images in S would therefore be in the same rank-two subspace, contradicting rank three. There is no size-five class.

If a_i=6, the restriction has dimension five. A unit vector would require w−s≤4, hence s=6, which is impossible in S. The length-six dimension-five class code is therefore the even code. Let K be the kernel of the fixed projection. Its dimension is two. Every nonzero b in K has s=0 and even w with 12≤w≤14. In each size-six class, the mixed bound gives u_i≥3, and u_i is even, so the restriction of K is a binary [6,2,≥4] code. Its three nonzero words all have weight four. For instance their total weight is at most 12 since each of six positions can contribute at most two incidences across the three words.

Five class sizes in {0,1,2,3,4,6} summing to 23 have only three possibilities. For (6,6,6,4,1) and (6,6,6,3,2), every nonzero b in K would have w≥15 by combining the three contributions of four and the mixed lower bounds from the last two classes. For (6,6,4,4,3), the lower bound is 14 when w=12, and 16 when w=14. Both choices are impossible. Hence S cannot have rank three. Rank below three cannot support six distinct nonzero columns. This leaves ranks four and five. The argument is elementary and does not close either remaining rank or the order-three existence question.

## At rank four, only four class-size patterns remain

At rank four the fixed projection has a unique nonzero kernel word k, with s=0 and w even in {12,14}. Let lower bound in class i be max(0, ceil((2a_i+w−12)/4)). Checking the five decreasing integers a_i≤6 summing to 23 against w≥sum of these lower bounds leaves the following patterns. Every entry is tight.

| Sizes | w(k) | Class weights of k |
| --- | --- | --- |
| 6,6,6,5,0 | 12 | 3,3,3,3,0 |
| 6,6,6,4,1 | 12 | 3,3,3,2,1 |
| 6,6,6,3,2 | 12 | 3,3,3,2,1 |
| 6,6,5,4,2 | 12 | 3,3,3,2,1 |
| 6,6,4,4,3 | 12 | 3,3,2,2,2 |
| 6,5,4,4,4 | 12 | 3,3,2,2,2 |
| 5,5,5,5,3 | 14 | 3,3,3,3,2 |

If a length-six class occurs, its B image is an injective dimension-five code containing the weight-three restriction of k. A binary codimension-one code without any unit vector has an all-one parity check and consists entirely of even words. Thus this class has a unit vector. Its inverse image r has s=6 and w=10 because the mixed bound gives w−s≤4 and 3w+s≥34. There is exactly one such unit vector in the class: the sum of two would have s=0 and thus equal k, whose class weight is three rather than two.

The two preimages of the fixed word 111111 are r and r+k. In every length-six class precisely one of them gives the unit vector. The other gives weight two, since the sole unconstrained coordinate is one in the odd-weight class restriction of k. If there are three length-six classes and all choose the same preimage, that word has moving weight at most 3+5=8, contradicting its required weight 10. If both preimages occur, the one chosen at least twice has total weight at most 4+5=9, also a contradiction. Thus the first three patterns in the table are excluded. The four remaining patterns at rank four, and the rank-five case, remain open.

## Fixed projection normal form for the surviving patterns with a six-class

At rank four any pattern containing a size-six quaternary class forces the fixed-coordinate code S to contain 111111, by the same unit-vector argument. Its binary dual has dimension two and minimum weight at least three because the six fixed columns are distinct and nonzero. Orthogonality to 111111 makes every dual weight even, so nonzero weights are four or six. A weight-six word would have sum of weight two with a weight-four word, which is impossible; there must be a weight-four word because there is only one possible weight-six word. Thus all three nonzero dual words have weight four. They contribute 12 incidences across six dual generator columns, so every column is nonzero and each of the three binary nonzero column types occurs exactly twice. The six fixed coordinates can therefore be paired by those repeated dual columns, and S consists of exactly the words whose three pair parities are equal. This normalization applies to the three remaining size patterns containing a six-class. The all-≤5 pattern is not handled by this observation.

