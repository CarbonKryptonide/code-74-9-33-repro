# Global enumerator bounds for a projective even [75,9,34] code

Gate 6 excludes one entire Gram-image configuration. When the hull has dimension seven and all three nonzero quotient cosets have weights congruent to 2 modulo 4, **none of the 75 generator columns lies in the Gram image**. A separate character bound excludes the parent spectra of three of the four full split witnesses from Gate 2. The fourth passes the character bound, the single-mark split test and the all-mark quotient tests described below. Existence remains open. [Exact models, spectra and solver results](gate7_global_bounds.json)

## The syndrome of a marked word

Let the columns of a generator matrix (G) form the set (Psubsetmathbb F_2^9). For a column message (x), write (w=G^Tx) and (L=GG^T). Then (Lx=Gw) is the XOR of the columns in the support of (w). All words have even weight, so the XOR of all 75 columns is zero. Hence the XOR on the complement is also (Lx). If (p=Lx) is a column, then (x^Tp=x^TLx=0), so that column lies in the complement.

Suppose (w) has weight 34. Its 41 complementary columns lie in (x^perp) and give a projective [41,8,17] residual after identifying this space with (mathbb F_2^8). They have nonzero XOR, since the residual contains a word of odd weight. Its even parity parent appends that XOR as the 42nd column. Thus Gate 2 excludes (Lx=0), and Gate 6 excludes (Lxin P) for every such (x). In the split dual enumerator for the 34 support coordinates and the 41 complementary coordinates, (B_{34,0}) detects the former equality. (B_{34,1}) counts the complementary columns equal to (Lx). These coefficients equal (B_{0,41}) and (B_{0,40}) respectively because the all-ones vector belongs to the dual. [Gate 2 reduction](gate2-summary.md) · [Gate 6 theorem](gate6-summary.md)

## A bound on the global spectrum

Put (H=ker L), (h=dim H), and (U=operatorname{im} L=H^perp). The image of (H) in the code is its hull. The matrix (L) is alternating since (x^TLx=mathrm{wt}(G^Tx)mod 2=0). Its rank (r=9-h) is even. Define (q(x)=mathrm{wt}(G^Tx)/2mod2). Its polar form is (x^TLy), by the identity for the weight of the sum of two binary words. From the parent weight counts (A_j), form the two integers

[
G_0=sum_j(-1)^{j/2}A_j,qquad
G_1=sum_j(-1)^{j/2}(75-2j)A_j .
]

Let (F(p)=sum_x(-1)^{q(x)+p^Tx}). Squaring (F(0)) and grouping by the difference (z) of the two messages gives (F(0)^2=512sum_{zin H}(-1)^{q(z)}). The restriction of (q) to (H) is linear. For (G_0=F(0)
e0), this restriction vanishes and (|G_0|=2^{(9+h)/2}). Translation by a suitable radical vector gives (F(p)=0) outside (U). Completing the square gives (F(Lz)=(-1)^{q(z)}G_0).

For each message (x), the character sum over the columns is (75-2mathrm{wt}(G^Tx)). Therefore (G_1=sum_{pin P}F(p)). Write (t=|Pcap U|). Restricting the message space to (H) creates exactly (t) zero coordinates. Deleting them gives a length-(75-t), dimension-(h) code. Every nonzero word has even weight at least 36 because Gate 2 excludes weight 34 in (H). The binary Griesmer bound (g(h,36)=sum_{i=0}^{h-1}lceil36/2^iceil) now gives

[
|G_1/G_0| le t le min(2^{9-h}-1, 75-g(h,36)).
]

All four prior split witnesses have (B_{34,0}=B_{34,1}=0) at their marked word. Their ordinary parent spectra give the following tests. Each exclusion is specific to that spectrum and does not eliminate the residual statistic used to label it. [Gate 2 split witness data](gate2_macwilliams_results.json)

| Gate 2 witness | (G_0) | (G_1/G_0) | (h) | Largest possible (t) | Outcome |
|---|---:|---:|---:|---:|---|
| `a17_min` | 128 | 0 | 5 | 4 | Passes |
| `a17_max` | −128 | 14 | 5 | 4 | Excluded |
| `b33_or_above` | −32 | 81 | 1 | 39 | Excluded |
| `b41` | −32 | 67 | 1 | 39 | Excluded |

## What Gate 6 adds

For (G_0
e0), exactly (t_-=(t-G_1/G_0)/2) of the columns in (Pcap U) have the form (Lz) with (q(z)=1). The entire coset (z+H) for each such column has weights congruent to 2 modulo 4. Gate 6 prevents every one of its (2^h) words from having weight 34. Counting the messages with (q(x)=1) gives

[
A_{34} le (512-G_0)/2 - 2^h t_- .
]

Now take (h=7) and suppose (q) vanishes on (H) and is anisotropic on the two-dimensional quotient, meaning its value is 1 on all three nonzero cosets. Since (g(7,36)=74), at most one column is in (U). If that column is (Lz), it vanishes across (z+H) by alternation. Each of the other 74 coordinates takes each binary value equally often on this coset. Its average weight is therefore 37. Gate 6 forbids weight 34 there, so the minimum of the coset would be 38. This contradiction proves (t=0) and (G_1=0). A comparison on the same integer model found a feasible full coset spectrum for (t=1) with the Gate 6 restriction disabled and certified infeasibility with it enabled.

In this genus one can append the three nonzero points of (U) as new columns. They contribute zero on (H) and two on each nonzero coset. The resulting code is a projective doubly even [78,9,36] containing the appended line. Conversely, puncturing any line ({a,b,a+b}) in a projective doubly even [78,9,36] removes zero or two ones from each word. The rank stays nine and the even distance is at least 34. The Griesmer bound (g(9,36)=76) forces distance 34 at length 75. The deleted line has Gram rank two, and its contribution to half-weight modulo two makes the quotient anisotropic.

## Feasible witnesses and scope

The surviving Gate 2 spectrum is (1+117z^{34}+248z^{36}+4z^{38}+38z^{40}+55z^{42}+8z^{44}+12z^{46}+25z^{48}+3z^{50}+z^{58}). It has (B_3=0). The single-mark witness passes all (35	imes42=1{,}470) split-dual coefficients. An independent integer table with the same parent spectrum has (h=5, t=0) and passes all (16	imes76=1{,}216) image-syndrome MacWilliams coefficients. For this table Gate 6 is imposed on all weight-34 messages.

In the anisotropic (h=7, t=0) case, another integral coset table passes all (4	imes76) coefficients. Its formal length-78 extension has enumerator (1+275z^{36}+126z^{40}+73z^{44}+32z^{48}+5z^{56}) and dual coefficient (B_3=25).

For both examples an additional integer model counts the unordered triples of messages ({x,y,x+y}) by their three weights. The pair totals, degree-one and degree-two projectivity equations, and aggregate marked-word syndrome constraints all admit integral tables. Their particular tables violate some higher aggregate split-dual rows. The models agree through their parent spectrum. A generator realizing a spectrum, or a simultaneous solution to the higher-order pair constraints, remains open. [Integer witnesses and higher-order checks](gate7_global_bounds.json)

## Reproduction

From the workspace on Windows, run `python -B gate7_global_bounds.py` to solve the single-worker models with the installed workspace OR-Tools package. From WSL, `python3 -B gate7_global_bounds.py --verify` checks the saved single-mark split transforms, all quotient transform coefficients and the retained plane-count constraints with integer arithmetic and the Python standard library. [Enumerator and verifier](gate7_global_bounds.py) · [Plane-count model](gate7_global_planes.py)
