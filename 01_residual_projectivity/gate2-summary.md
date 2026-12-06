# Gate 2 feasibility study

The exact Walsh search ruled out 59 of 60 verified, inequivalent residual codes. R47 remained open after a 90-second retry. The study established a lower bound of **4,550** residual classes and found no certified exclusions from the MacWilliams screen. [Report and per-code measurements](gate2-report.json)

## Proven reductions and bounds

- A nonzero repeated generator column would give a binary $[73,8,\ge34]_2$ code by restricting to its zero kernel and deleting both coordinates. A zero column gives the same parameters by shortening at a nonzero coordinate and deleting the zero column. Both contradict $n_2(8,34)=74$. The Griesmer bound alone gives 72. Thus every target lift is projective, and the left block requires binary indicators. [Bouyukliev, Jaffe and Vavrek](https://doi.org/10.1109/18.850690)
- Since $g_2(9,36)=76$, an even target code has a word of weight 34. Residual projection on its complement gives a projective $[41,8,17]_2$ code. Its parity kernel is the unique even $[41,7,18]_2$ subcode $D_7$. Projecting columns modulo the residual XOR gives multiplicity at most two and at most one zero column. [Exact distance bounds for length 41](https://www.codetables.de/BKLC/BKLC.php?k=8&n=41&q=2)
- **All parent weights above 70 vanish.** For a word of weight $w<68$, ordinary residual Griesmer permits every even weight from 34 to 66. For $w\ge68$, use the Walsh spectrum of the $w$ distinct inside columns. Its required nonzero energy is $256w-w^2$. The paired distance constraints give $|W_y|\le w-68+2b_y$ for $y\ne0$, with $b_y$ the outside weight. The first two exterior moments bound the energy by $256(49+75-w)-(w-68)^2$. At 74 the required 13,468 exceeds 12,764. At 72 the deficit is 48, allowing at most three nonsaturated coordinates. On the even exterior hyperplane, saturation gives $(a-b)/2=1\pmod 2$. Therefore $1+(a-b)/2\bmod 2$ is a nonzero quadratic supported on at most four points there. A nonzero quadratic on a binary space of dimension at least seven has support at least 32. The split enumerator constraints admit formal witnesses at weights 68 and 70, so they give no smaller cutoff. [High-weight certificates](gate2_macwilliams_high_weights.json)

For each residual, the screen imposes $2^8 B'_j=\sum_b A_b K^{(41)}_j(b)$ with nonnegative integer $B'_j$ and $B'_1=B'_2=0$. The even weights give the corresponding dimension-seven transform with $B^D_1\le1$ and $B^D_2\le20$. For a target parent and its weight-34 word, the split enumerator $H_{a,b}$ is symmetric under $a\mapsto34-a$, has marginal $\sum_a H_{a,b}=2A_b$, and gives support only to allowed even parent weights in $[34,70]$ and the zero word. Its dual coefficients satisfy

$$
512 B_{i,j}=\sum_{a,b} H_{a,b}K_i^{(34)}(a)K_j^{(41)}(b),
\qquad B_{i,j}\in\mathbb Z_{\ge0},\qquad B_{i,j}=0\text{ for }i+j\in\{1,2\}.
$$

The univariate and full split systems both give $1\le A_{17}\le57$ with formal witnesses at both endpoints. A full split witness has $b_{\max}=41$. Actual projective residual matrices in the sample reach 34, including R13. A feasible formal enumerator certifies passage through the screen. [Exact integer witnesses](gate2_macwilliams_results.json)

## Verifier and pilot measurements

The generalized solver keeps $\ell+32$ whenever a mod-16 domain is $\{\ell,\ell+16,\ell+32\}$ and the mod-32 bit is zero. Its final inverse check tests integrality and nonnegativity, plus an upper bound of one in projective mode. In multiplicity mode the energy is $256\sum_v x_v^2$ and the solver bypasses the binary energy cutoff.

- All 12 Gate 1 energy histograms matched exactly. A second run allowing multiplicities also returned UNSAT on those 12 residuals.
- All 13 planted fixtures returned SAT and passed independent enumeration of all 511 nonzero words. The 12 weight-33 fixtures include six binary and six repeated lifts. They leave 64 split weights free and use distances 24–28. The extra fixture exercises the parity-zero inverse with multiplicity 34. These are conditioned regressions at lower distances. [Validation records](gate2_verify-validation.json)
- The 60-code pilot contains 12 Grassl benchmarks, 36 new residuals with a repeated parity parent, and 12 new residuals with a projective parity parent. All 21 cases with $b_{\max}\ge33$ exercised the third mod-16 value. The completed Walsh solves took 0.309–8.882 seconds wall, with a median of 1.787 seconds. Their 4–16,160 terminal spectra gave minimum energy gaps of 1,792–10,752 over 8,704. R47 had 17,992 partial spectra after 86.387 CPU seconds on retry and remains unresolved. [Measured per-code results](gate2-report.json)
- At the 3-second screen budget, 52/60 had full integer split witnesses and eight were inconclusive. A longer R47 screen certified a 53rd witness. The safe pipeline retained 60/60. Matching verified profiles extend formal survival to at least 74 of the 4,550 enumerated classes. The pilot was stratified by construction and gives no population survival rate.

## Scale and CPU estimates

Parity extension is canonical. A projective parent contributes one residual per coordinate orbit. A parent with one repeated pair contributes one projective residual by puncturing that pair. Full orbit reduction confirmed **2,176** residuals across 58 generated projective parents and **2,374** across four completely searched $D_{40}$ seeds. The published 352,798 dual-distance-2 parents cap the repeated-pair stratum. Their even, exactly-one-pair subset can be generated from at most 172 known length-40 seed classes. [Projective-parent orbit counts](gate2_sample_projective_scale.json) · [Exact repeated-pair orbit counts](gate2_scale.json) · [Published enumeration](https://arxiv.org/abs/1907.10363)

A rigorous broad bracket is $4{,}550\le N_{41}\le1.677\times10^{32}$. The upper bound comes from residualizing at weight 17 to a projective $[24,7,\ge9]_2$ code. There are at most six distance-10 classes. In the distance-9 case, residualizing again gives one of 530 projective $[15,6,\ge5]_2$ classes. The two normalized inside supports give the upper bound $(6+530\binom{63}{8})\binom{127}{16}$. [Dimension-seven count](https://www.mdpi.com/2227-7390/13/15/2491) · [Dimension-six classification, Appendix 1](https://www.moi.math.bas.bg/moiuser/~iliya/q2_d6.pdf)

An illustrative model uses 593.5 residuals per tested length-40 seed and 37.52 per generated projective parent. At the observed 100% screen retention, the resulting class counts also estimate $N_{41,\mathrm{surv}}$ under those assumptions. The CPU model uses 5.837 seconds per repeated-parent residual and 1.584 seconds per projective-parent residual. The former includes the censored R47 retry. Costs exclude generation, equivalence reduction, and screening.

| Assumed length-40 seeds | Assumed projective parents | Residuals sent to Walsh | Walsh CPU-hours at pilot rates |
|---:|---:|---:|---:|
| 4 | 58 | 4,550 | 4.8 |
| 172 | 1,000 | 139,599 | 182 |
| 172 | 10,000 | 477,254 | 331 |
| 172 | 100,000 | 3,853,806 | 1,816 |

The total number of projective parents and the CPU tail remain unidentified. At the published cap, the repeated-pair stratum alone would take about 572 CPU-hours at the measured rate.

## Reproduce

Run from this directory. The sampler and verifier use GNU C++20 in Ubuntu-22.04 WSL. The MacWilliams screen used OR-Tools CP-SAT 9.15.6755 with exact integer verification of every accepted split coefficient. Use a Python environment with that package for the benchmark commands.

```powershell
python -B gate2_verify.py --validate
python -B gate2_sample.py
python -B gate2_sample.py --projective-parents --seed-limit 12 --target 12
python -B gate2_sample.py --projective-parents --seed-limit 12 --target 0 --puncture-derived-parents --output gate2_sample_projective_scale.json
python -B gate2_scale.py
python -B gate2_benchmark.py
python -B gate2_benchmark.py --sample gate2_sample_projective.json --output gate2_benchmark_projective.json --jobs 4
```

**Verdict: PIVOT.** Use the bounded repeated-pair stratum as the next feasibility target and improve exact pruning on R47-like cases before committing to a full classification.
