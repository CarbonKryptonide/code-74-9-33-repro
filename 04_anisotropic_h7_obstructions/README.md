# Pillar 4: Anisotropic $h=7$ Obstructions & Kurz M1/M2 Exclusions

## Main Results

1. **Gram-Image & Projective Line Bounds** (`gate7_global_bounds.py`, `gate7_global_bounds.json`):
   - Establishes $t \le \min(2^{9-h}-1, 75 - g_2(h,36))$ and the structural equivalence: an anisotropic $h=7$ $[75,9,34]_2$ code exists if and only if a projective doubly-even $[78,9,36]_2$ code containing a 3-point projective line exists.
2. **Exact Exclusions of Both Published Kurz $[75,7,36]_2$ Seeds** (`gate8b_kurz_m1_m2.py`, `gate8b_m1_walsh.cpp`, `gate8b_kurz_seeds.json`, `gate8b_kurz_m1_m2.json`):
   - **Universal Parseval-on-cosets inequality**: for any nonzero $h \in H$ of weight $w$ in a $[75,7,36]_2$ hull extending to a projective $[75,9,34]_2$ code,

     ```math
     w \le 62 + \tfrac{1}{3}(c_2^{\mathrm{in}} - c_2^{\mathrm{out}}) + (c_3^{\mathrm{in}} - c_3^{\mathrm{out}}) + 2(c_4^{\mathrm{in}} - c_4^{\mathrm{out}}), \qquad m_v \le 2.
     ```

   - **Kurz M2** ($36^{76}40^{50}64^1$, $\max m_v = 2$, from Kurz `arXiv:2610.39870` p. 15): proved **UNSAT analytically with zero search** ($186 > 180$, bound $w \le 63 < 64$).
   - **Kurz M1** ($36^{75}40^{51}60^1$, projective): proved **1-row UNSAT across all 150/150 admissible outside cosets** via an exact $4\times 16$ $V_2^\perp$-coset Walsh-slack C++ engine (`gate8b_m1_walsh.cpp`, ~13s on 1 core, with an embedded positive control).
3. **Real $[75,7,36]_2$ Seed Catalog & Constructive Scan** (`gate8b_classify75.py`, `gate8b_de75_7_36.json`, `gate8b_sa_lottery.cpp`, `gate8b_sa_lottery.json`):
   - Complete Griesmer-chain classification $[10,3,5]=2 \to [19,4,9]=7 \to [37,5,18]=14 \to [73,6,36]=11$ (0 timeouts).
   - Lower-bound catalog of **1,971** inequivalent real doubly-even $[75,7,36]_2$ codes (186 projective + 1,785 with $\max m_v = 2$; 1,967 survive RM/3-div/Parseval).
   - 28-core C++ simulated annealing constructive scan (`32.56s`, ~6.3B steps): 0 two-row hits, 1,047/1,967 seeds admit real 1-row extensions (2,318 unique cosets), documenting the intractability barrier for naive exhaustive $h=7$ search.

## Verification Commands

```bash
python3 gate8b_kurz_m1_m2.py --verify     # Compiles gate8b_m1_walsh.cpp (g++ / WSL) & verifies M2 + M1 (~14s)
python3 gate7_global_bounds.py --verify   # Requires ortools
```
