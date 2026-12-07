# Pillar 3: Global & Local Spectral Bounds (Gates 8A & 8B)

## Main Results

1. **Gate 8A Exact Rational Joint LP & Integral Witnesses** (`gate8a_global_joint.py`, `gate8a_global_joint.json`):
   - Exact rational LP audit across all **180** $(h, G_0, t)$ hull/Gram genera (**7,823** exact rational LP decisions; **72** genera feasible; outer bounds $90 \le A_{34} \le 228$, $44 \le w_{\max} \le 70$).
   - 12-row exact Farkas certificate excluding the `a17_min` fixed spectrum (gap `13364/135359`).
   - Exact algebraic identity $1011 - 12 B_3 \ge 0$ ($B_3 \le 84$) in the enumerator relaxation, together with **25** complete integral formal joint witnesses spanning $B_3 = 0 \dots 84$ (demonstrating that pure split-dual / Gram-coset enumerator constraints alone cannot rule out $[75,9,34]_2$).
2. **Gate 8B Reed–Muller Contraction** (`gate8b_rm_bounds.py`, `gate8b_rm_bounds.json`):
   - Replays the original global upper bound $B_3(C) \le 78$ via $RM(3,9)/RM(3,7)$ divisibility constraints on the $[78,9,36]_2$ extension in $(7,-256,0)$ ($B_3 \in \lbrace 79,\dots,84\rbrace$ all yield 0 solutions; all other 179 genera have $B_3 < 76.41$).
   - Eliminates **18 of 21** Gate 8A formal integer witnesses in $(7,-256,0)$, leaving only $B_3 \in \lbrace 21,30,37\rbrace$.
3. **Doubly-even Reed–Muller support lemma** (`gate8b_rm_support_lemma.py`):
   - For a doubly-even $[n,m,d]_2$ code with $m\ge5$ and $D=8\lceil d/8\rceil$, if $n=g_2(m-4,D)<2D$, the number of words of weight divisible by eight, including zero, cannot be $3\cdot 2^{m-4}$.
   - For $[78,9,36]_2$ the forbidden count is $96$. The verifier checks the four-dimensional quadratic calculation and enumerates the endpoint distributions: all $5,3,2,1$ distributions at $B_3=75,76,77,78$, respectively, require count $96$. The archived exact rational slices exclude $B_3\ge76$ in all other genera. Thus $B_3(C)\le75$ globally and $B_3(C)\le74$ in $(7,-256,0)$.
4. **Gate 8B Tang–Fan Audit & $p=3$ CP-SAT Refinements** (`gate8b_sprint_certs.py`, `gate8b_sprint_certs.json`):
   - Tests Tang–Fan (`arXiv:2611.24997`, Lemma 4.2) across all 72 surviving genera: 0/72 eliminated (min $\max W_0 = 159.55$ at $(5,128,4)$), strictly lowering coset-LP $\max B_3$ on 51/72 genera.
   - Independently certifies 6 $p=3$ exclusions via exact integer CP-SAT (including `m=4, c=25, k=22` cross-check and `m=2, c=25`).

## Verification Commands

```bash
python3 gate8a_global_joint.py --verify   # Pure Python stdlib (~15-30s)
python3 gate8b_rm_bounds.py --verify      # Original weight-count check
python3 gate8b_rm_support_lemma.py        # Improved endpoint check
python3 gate8b_sprint_certs.py --verify   # Requires ortools (~12s)
```
