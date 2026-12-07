# Pillar 2: Automorphism Group Restrictions

## Main Theorem

Let $C$ be an even projective binary linear $[75,9,34]_2$ code (equivalently, the parity-check extension of a binary $[74,9,33]_2$ code). Then:

1. **No odd prime $p \ge 5$** divides $\lvert \mathrm{Aut}(C) \rvert$ (`01_odd_primes_5_to_73/`).
2. **No subgroup of order $9$** ($C_9$ or $C_3 \times C_3$) embeds in $\mathrm{Aut}(C)$ (`04_no_order_nine/`). Hence

   ```math
   \lvert \mathrm{Aut}(C) \rvert \in \lbrace 2^a, 3\cdot 2^a\rbrace \qquad (\text{Sylow-}3\text{ subgroup has order } \le 3).
   ```

3. **Every nontrivial order-3 automorphism has at most 3 fixed points** ($f \in \lbrace 0,3\rbrace$, i.e., $c \in \lbrace 24,25\rbrace$ triple cycles and quaternary complementary dimension $e \in \lbrace 3,4\rbrace$): **37 of 40** $(e, c)$ classes are closed (`02_p3_e1_complete/` closes $e=1$ completely; `03_p3_e2_complete/` closes $e=2$ completely).
4. **Weight upper bound**: $w_{\max}(C) \le 70$ unconditionally via a 10-line elementary proof (`00_elementary_wmax70/no-weight-72.md`), tightening to **$w_{\max}(C) \le 68$** whenever $3 \mid \lvert \mathrm{Aut}(C) \rvert$ (`05_p3_weight70_e_ge_3/`).

## Remaining Open Order-3 Subcases (3 / 40)

- **`(e=3, b=3, c=24, f=3)`** (`06_p3_e3_c24_narrowing/`): fixed-coordinate projection has **rank 3** (rank 2 closed); the unique `111`-fixed word has moving weight $\in \lbrace 11,13,15,17,19\rbrace$ (21 closed); no weight-1 fixed word has moving weight 23 (weight-70 closed).
- **`(e=3, b=3, c=25, f=0)`** (`07_p3_e3_c25_narrowing/`): quaternary distance is **$d_4 = 17$** ($d_4=18$ closed); all nonzero folded fixed weights lie in **$\lbrace 12,14,16,18\rbrace$** ($w=24$ by hand; $w=22$ closed across all 5 profiles including `replay_profile5_patch.js`; $w=20$ closed across all 12 profiles / 737 cases via Hermitian 2-adic layers + C++17 search).
- **`(e=4, b=1, c=25, f=0)`**: quaternary constituent is a projective $`[25,4,17]_4`$ code with unique nonzero fixed word of moving weight $k \in \lbrace 12,14,16,20\rbrace$ ($k=18,22$ excluded by the plane bound below and $k=24$ by $w_{\max}\le 70$).

At $c=25$, let $F$ be the fixed word's support, $k=\lvert F\rvert$, and $O$ its complement. The columns indexed by $O$ give distinct points of $\mathrm{PG}(3,4)$ by binary projectivity. A plane section $H$ has $\lvert H\rvert\le8$, and the mixed weight condition $50-k-2\lvert H\rvert+4\lvert F\cap H\rvert\ge34$ gives $2\lvert O\cap H\rvert\le16-k/2$. At $k=22$, a plane through the three outside points violates this bound. At $k=18$, the seven outside points have at most three on any plane. Any five can be normalized to the four coordinate points and $[1:1:1:1]$. A sixth would require its three remaining coordinates, after normalizing the first to $1$, to be pairwise distinct elements of $\mathbb{F}_4\setminus\lbrace 0,1\rbrace$. There are only two such elements.

## Dependency DAG (Zero Circularity)

- `00_elementary_wmax70/no-weight-72.md` $\to$ unconditional $w_{\max}(C) \le 70$.
- `03_p3_e2_complete/` + `00_elementary_wmax70/` $\to$ all $e=2$ closed $\to$ `04_no_order_nine/` (no $C_9$, no $C_3\times C_3$).
- `00_elementary_wmax70/` + `02_p3_e1_complete/code-75-9-34-one-quaternary-dimension.js` + `seventeen-cycle-twisted-gauss.js` + `hull-one/` $\to$ `four-block/` (all $e=1$ closed).
- `02_p3_e1_complete/` + `03_p3_e2_complete/` + `05_p3_weight70_e_ge_3/` $\to$ $f \in \lbrace 0,3\rbrace$ and $3 \mid \lvert \mathrm{Aut}(C) \rvert \implies w_{\max}(C) \le 68$.
- `07_p3_e3_c25_narrowing/d18-proof/` uses the published bound $n_2(8,36)=77$ (Bouyukliev–Jaffe–Vavrek, 2000).
