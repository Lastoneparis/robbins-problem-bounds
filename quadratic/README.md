# Bounds for Robbins' problem with losses r(r+1) and r^2: paper and programs

Paper: [note_short.pdf](note_short.pdf); supplement: [supplement.pdf](supplement.pdf).

| folder | content |
|---|---|
| `upper/` | `tab3.py`, `exits.py`: constants in ball arithmetic (python-flint). `up3.c`: the recursion, all operations rounded upwards. |
| `lower/` | `low13.cpp`: the lower bounds, all operations rounded upwards |
| `checks/` | separately written programs. They support the programs and are not part of the proof. |
| `supplement/` | `low4.c`: the older, weaker lower bound, which uses published bounds of the linear problem |
| `expected/` | output to compare with |

## Requirements
C and C++20 compiler (clang tested), Python 3 with python-flint and numpy, IEEE 754 double precision. The compiler must respect the rounding mode (`-frounding-math -ffp-contract=off`).

## Upper bounds
- `upper/run_small.sh`: a small case, a few seconds; compare with `expected/upper_small.txt`.
- `upper/run_theorem.sh`: V2 <= 12.2604080867 and W2 <= 9.7894807397; compare with `expected/upper_theorem.txt`.

## Lower bounds
- `lower/run_small.sh`: small cases, a few seconds; compare with `expected/lower_small.txt`.
- `lower/run_theorem.sh`: V2 > 10.76023779 and W2 > 8.44344705; about 2.5 hours each on 3 threads and 0.8 GB for a checkpoint; compare with `expected/lower_theorem.txt`.
- `build13.sh` is written for Apple processors (`-mcpu=apple-m1`). The digits do not depend on the number of threads.

## Checks (small cases, run inside `checks/`, after `lower/run_small.sh`)
- `PP=0.85 python3 check11.py 1 5 2 700 1 6 3 200 1 4`: solves the modified problem for N=2; prints `violations 0`.
- `python3 direct.py 1 5 2 4 700 1 1.8 0.85 4 400 6 7`: prints 5.824 +- 0.004; `../lower/low13 1 5 2 4 700 1 1.8 3 0.85` gives the interval [5.686, 5.882].
- `clang++ -O2 -std=c++20 sim12.cpp -o sim12; DUMP=1 ../lower/low13 1 8 3 4 800 1 3 3 0.85 2>&1 >/dev/null | ./sim12 1 8 3 4 800 1 3 300000 5 0.85`: 8.50 +- 0.05, above the bound 8.0995.

## Status
Work directed by Hugo Moriceau and carried out with the help of an AI system (Claude, Anthropic) for the mathematics, the programs and the text. Not peer reviewed.
