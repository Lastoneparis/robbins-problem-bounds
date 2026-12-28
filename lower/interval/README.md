# Lower-bound programs with rigorous rounding

Recomputes the six terms of the lower bound (repo/lower) with directed rounding. The result is conditional on the theorem of Gnedin and Carreira on the two brackets and on V >= 2.2202.

| file | role |
|---|---|
| `ia.hpp` | intervals stored as (-lo, hi), rounding mode upward; own exp, log, asinh, sin, cos with Taylor remainders; no libm value enters a bound |
| `grid.h` | base cells |
| `tree.c`, `cell_d.c` | double precision; choose the refinement and the exponents only. `cell_d.c` is `../cell.c` with larger arrays |
| `cert.cpp` | certifies R1, Rc, K1, Kc on the leaves; bisects the base cells again itself, so the leaves tile the domain |
| `late.cpp` | R2, R2~, K2', K2*, D3', D3 |
| `total.cpp` | exact sum, rounded outward |
| `test_ia.*` | 20000 random points of every interval function against mpmath (200 bits) |
| `check_cert.py`, `check_mc.py` | random cells against the double program; Monte Carlo at random points |
| `neg.sh` | deliberate failures, all of which must be refused or detected |

## Run
    F=(-std=c++17 -O3 -mcpu=native -frounding-math -ffp-contract=off)
    for p in test_ia cert late total; do clang++ $F -o $p $p.cpp; done; clang -O3 -mcpu=native -w -o tree tree.c; clang -O2 -w -o cd cell_d.c
    ./tree R1 1e-7 300 0 1 > out/R1.tree.0;  ./tree Rc 1e-7 200 0 1 > out/Rc.tree.0
    for p in 0 1 2; do ./tree K1 4e-7 40 $p 3 > out/K1.tree.$p & ./tree Kc 4e-7 40 $p 3 > out/Kc.tree.$p & done; wait
    zsh run_cert.sh R1 300 4; zsh run_cert.sh Rc 200 4; zsh run_cert.sh K1 40 4; zsh run_cert.sh Kc 40 4; ./late > out/late.txt
    cat out/*.cert.<-> out/late.txt | ./total

The trees in `out/` can be reused: `cert` does not trust them for anything except the choice of cells and exponents.

## Assumed
IEEE 754 double arithmetic with correct +, -, *, /, sqrt in the mode "towards +infinity"; the compiler respects `-frounding-math -ffp-contract=off` (checked at start-up and by `test_ia`); the theorem on the FFT error, Higham, Accuracy and Stability of Numerical Algorithms (2nd ed.), Theorem 24.2, with unit roundoff 2^-52; the mathematics of the note and of [GC].

## Result (27 December 2026)
V >= 2.24936152 (sum of the six terms <= 0.0839718130), 55794 leaves. `test_law.*` checks the transform with its error term against exact Poisson sums.

## Bugs found in the double program
- `../cell.c` declared `w[400]` (now enlarged) but wrote 2 nwx + 7 nodes: 607 for R1 (nwx = 300), 407 for Rc (nwx = 200). Out-of-bounds write; the certified values show that the published R1 and Rc are unaffected.
- The lower bound of the mean omits the tilt of atoms above 300 when w e^d > 300 (included in `cert.cpp`); no visible effect.
