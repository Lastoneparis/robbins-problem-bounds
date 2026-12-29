# Robbins' problem: bounds for the linear loss and for quadratic losses

> **Correction, 27 December 2026.** An earlier version of this page presented the bounds for the loss r as improvements on the best ones known to us. They are not records. Better deterministic bounds were already public: 2.303101 < V < 2.307162 (sinana, 16 December) and 2.303310 < V < 2.307045 (Boguslavskaya, 25–26 December), and a much narrower statistical interval (sinana). What remains here is the methods and their programs. We thank Alexander Gnedin for pointing us to this work.

Robbins' problem asks for the least expected rank V that can be achieved when selecting online one of n i.i.d. uniform observations, as n → ∞. Neither the optimal rule nor V is known.

## The rate of convergence is (log n)/n (new, 29 December 2026)

Let v_n be the least expected rank with n observations. Gnedin & Carreira proved c/n ≤ V − v_n ≤ C√(log n / n) and asked for the true order. [rate/rate.pdf](rate/rate.pdf) proves that it is **exactly of order (log n)/n**. It also proves that the optimal threshold satisfies (1−t)H_t → 2 in probability, which they had suggested, and that the rank selected by the optimal rule has infinite variance. The proof does not use a computer. We found no earlier proof of these statements.

## Losses r(r+1) and r² (new, 29 December 2026)

Here the observations are seen, and the cost is a function of the final rank r of the selected one. V is the limiting least expected cost.

| loss | proved lower bound | proved upper bound | best hyperbolic threshold b/(1−t) | best nonrandom curve (numerical) |
|---|---|---|---|---|
| r(r+1) | 10.7602 | 12.2605 | 12.7409 | 12.398 |
| r² | 8.4434 | 9.7895 | 10.1995 | 9.914 |

"Proved" means computer-assisted, with directed rounding. We found no earlier published bounds for these two values with observable scores. The lower bounds are the weaker side: simulated rules reach about 12.17 and 9.72.

- [quadratic/](quadratic/): paper, supplement, programs, expected output.
- [convergence/](convergence/): for all losses of at most power growth, V is the common limit of two values given by finite dynamic programs, with an error of order √(log n / n). The rate for the loss r, and the construction, are due to Gnedin & Carreira; the cells go back to Prellberg and to Brice, Bruss, Majumdar & Raskin. This is a theorem of convergence and does not give better numbers.
- [nonrandom/](nonrandom/): numerical estimates of the best nonrandom threshold curves.

These papers, and the one on the rate, were checked with the AI system that helped to write them, not yet by a mathematician.

## The loss r

For the classical problem this repository has three separate results.

**1. Upper bound V < 2.31294, without simulation.** It is the expected rank of an explicit rule that remembers up to eight rejected observations by bins, bounded by a deterministic recursion. It is below the 2.313633 of Gnedin & Carreira, but above the later bounds in the table. The computation uses directed rounding throughout, with constants enclosed in ball arithmetic (Arb): [paper/upper_bound.pdf](paper/upper_bound.pdf).

**2. Lower bound V > 2.269, without simulation, conditional on the preprint of Gnedin & Carreira.** They prove V > 2.2202 and give a sharper inequality whose value, about 2.27, they evaluate without controlling the integration errors. Here every integral of that inequality is bounded from above on cells. The inequality and the input 2.2202 are theirs; all six terms are certified with directed rounding. The first version gives V ≥ 2.24936152; with a refinement by counts in the two largest terms (29 December) it becomes V ≥ 2.26918493. This remains below the bounds of sinana and Boguslavskaya: [paper/lower_bound.pdf](paper/lower_bound.pdf).

**3. A statistical interval.** The repository gives a simulation scheme with proved inequalities E S⁻ ≤ V ≤ E S⁺ and surely bounded scores. A run of 4·10⁸ paths, with its plan fixed beforehand, gives

**2.306449 ≤ V ≤ 2.306522, confidence at least 99.98 %, width 7.3·10⁻⁵.**

**The third result is a statistical statement, not a proved numerical bound.** It assumes that the pseudo-random generator behaves as independent uniforms, it does not cover rounding errors, and nothing here has been peer reviewed.

| Bounds on V | Nature | Source |
|---|---|---|
| 1.8502 < V < 2.3268 | proved | Assaf & Samuel-Cahn 1996; Bruss & Ferguson 1993 |
| 2.2202 < V < 2.313633 | proved | [Gnedin & Carreira, arXiv:2612.20230](https://arxiv.org/abs/2612.20230) |
| 2.303101 < V < 2.307162 | computer-assisted, deterministic | [sinana, v1.2, 16 Dec 2026](https://doi.org/10.5281/zenodo.25266731) |
| **2.303310 < V < 2.307045** | computer-assisted, deterministic; best we know of | [Boguslavskaya, hexagon:2612.07943 v2](https://hexagonmath.org/2612.07943v2) |
| 2.3065087 ≤ V ≤ 2.3065099 | statistical, 99 % | sinana, as quoted by Boguslavskaya |
| V < 2.31294 | computer-assisted, directed rounding | **this repository** |
| V > 2.269 | computer-assisted, directed rounding, conditional on the theorems of Gnedin & Carreira | **this repository** |
| 2.2731 ≤ V ≤ 2.3088 | statistical, 99.9 % per side | [Mazzella 2026](https://doi.org/10.5281/zenodo.23899928) |
| 2.305939 ≤ V ≤ 2.306646 | statistical, 99.98 % | [Meng, hexagon:2611.01462 v2](https://hexagonmath.org/abs/2611.01462) |
| 2.306163 ≤ V ≤ 2.306615 | statistical, 99.98 % | our companion draft, [companion/](companion/) |
| 2.306449 ≤ V ≤ 2.306522 | statistical, 99.98 % | **this repository** |

The interval is about 9.7 times narrower than Meng's and 6.2 times narrower than our own earlier one, and lies inside both. It is about 65 times wider than sinana's, which it contains.

## What is new in the statistical interval
Details and proofs: [paper/robbins_enriched_martingale.pdf](paper/robbins_enriched_martingale.pdf).

1. **A richer martingale with an exact compensator.** The earlier interval was wide because of the martingale, not the sampling: 0.00042 of its 0.00045. The integrand now uses an estimate D of the remaining gain, both in the threshold and in the response to a rejected atom. The compensator stays elementary. The gap E S⁺ − E S⁻ falls from 4.2·10⁻⁴ to 5.8·10⁻⁵.
2. **Low-noise fitting.** The scheme itself provides an unbiased pathwise target for D, with the martingale as control variate. Validity does not depend on the fit: a poor network only widens the interval.
3. **A sharper terminal bound**, which adds the expected number of later atoms to the frozen ranks, solved exactly on time slabs.

Meng's integrand already has the same general form, with a trained network. Points 1–3 concern the exact compensator, the fitting target and the terminal bound.

## Check the upper bound
Written for macOS (`clang`, Grand Central Dispatch); `tables.py` needs `python-flint`. About 5 minutes and 2 GB of memory for the full run:
```
cd upper && clang -O3 -mcpu=native -frounding-math -o upper_ivl upper_ivl.c
python tables.py 26 6 3.0 957 1024 2 25 > T && ./upper_ivl T      # light run, V <= 2.3138839407
python tables.py 26 8 3.1 957 1024 3 25 > T && ./upper_ivl T      # V <= 2.3129299489 (0x1.280e16ac24a3fp+1)
python check_upper.py 6 3 3 1.22 7 48                             # second implementation, small case
```
`upper.c` is the earlier version in ordinary double precision. `convergence.sh` recomputes the table of the bound against N, bin ratio, substeps, W and final time (output in `convergence.txt`).

## Check the lower bound
```
cd lower && clang -O3 -mcpu=native -o integ integ.c -lm && clang -O3 -mcpu=native -o klate klate.c -lm
./par.sh Rc 1e-7 200 ; ./par.sh R1 1e-7 300                   # 8 processes
./par.sh K1 4e-7 40 ; ./par.sh Kc 4e-7 40                     # up to about 9 minutes each
./klate 1 280 32 ; ./klate 2 200 32
python closed.py                                              # closed formulas for the late times
python total.py                                               # sums the logs of the reported run
```
These are the double-precision programs. The certified version, with directed rounding, is in [lower/interval/](lower/interval/), and the sharper version of two terms in [lower/counts/](lower/counts/); its README has the commands and the assumptions. To add up the certified terms of the reported run: `cd lower/interval && clang++ -std=c++17 -O3 -mcpu=native -frounding-math -ffp-contract=off -o total total.cpp && cat out/*.cert.[0-9] out/late.txt | ./total`.

## Check the statistical interval
```
python src/certify_rich.py run/batches.csv run/plan.json     # recompute the interval from the batch sums (rational arithmetic)
```
Rerun a piece of the final run (chunk k covers paths k·10⁷ to (k+1)·10⁷ − 1; each path has its own random stream):
```
clang -O3 -mcpu=native -ffp-contract=off -o src/rich src/robbins_rich.c -lm
./src/rich seed=20261229 first=0 n=100000 c=0.045 c1=0.3 delta=0.06 net=data/n3.net hold=0.03 ntest=8 nslab=128 mcap=500 psicap=5 gslack=1 extratio=40000 epsbin=0.001 lamlo=0.001984783325835263 m0lo=2.306445 lamup=0.0175 m0up=2.306526
```
The line `B 0` should match the first row of `run/batches.csv` (last digits may differ on another processor).

Independent recomputation of single paths, and test of the terminal bound (numpy, scipy):
```
./src/rich seed=31 n=70 c=0.045 c1=0.3 delta=0.06 net=data/n3.net hold=0.03 ntest=8 nslab=128 mcap=4 psicap=2.5 gslack=0.2 extratio=400 epsbin=0.002 dump=70 dumpfile=d.txt > /dev/null
python src/verify_rich.py d.txt C0=0.045 D0=0.06 NSLAB=128 NTEST=8 EXTMAX=20000 MCAP=4 PSICAP=2.5 GSLACK=0.2     # every counter under "bad" must be 0
clang -O2 -ffp-contract=off -o src/slab_test src/slab_test.c -lm && python src/test_slab.py
```

## Contents
- `rate/`: the rate of convergence of v_n to V
- `quadratic/`, `convergence/`, `nonrandom/`: losses r(r+1), r² and general losses
- `paper/`: the note (TeX, PDF)
- `upper/`: deterministic upper bound, second implementation, simulation of the rule
- `lower/`: cell bounds for the lower bound, logs of the reported run; `lower/interval/`: the same with directed rounding
- `src/`: simulator (`robbins_rich.c`, `rich_net.h`, `slab.h`), training (`gen.sh`, `train.py`), verifiers, certification
- `data/n3.net`: the network used
- `run/`: plan written before the run, all 4000 batch sums, result
- `verify/`: output of the independent recomputation
- `companion/`: the earlier draft on which the note builds, with its program and data

## Credits
This work was directed by Hugo Moriceau and carried out with the help of an AI system (Claude, Anthropic) for the mathematics, the programs and the text. The work builds on the Poisson model of Gnedin and Carreira, on the duality of Rogers and of Haugh and Kogan, and on Meng's use of bounded scores and betting bounds (Waudby-Smith and Ramdas).

Corrections and independent checks are welcome. MIT License.
