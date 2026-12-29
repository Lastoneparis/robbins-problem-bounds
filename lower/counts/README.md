# The two terms with one kept atom, with counts: V >= 2.26918493

Section "Sharper terms with one kept atom, with counts" of [../../paper/lower_bound.pdf](../../paper/lower_bound.pdf). Conditional on the theorems of Gnedin & Carreira (arXiv:2612.20230) and their input V >= 2.2202. Weaker than the bounds of sinana and Boguslavskaya.

- `tree2.c`: double precision, chooses cells and exponents only. Nothing in it enters the proof.
- `cert3_4.cpp`: directed rounding; reads the trees in `run/` and recomputes every leaf. It stops if a cell is missing or occurs twice.
- `run/`: trees and output (`*.cert.*`, 128 parts per term). The other four terms are those of `../interval/out/`.

Compile: `clang++ -std=c++17 -O3 -mcpu=native -frounding-math -ffp-contract=off -o cert3_4 cert3_4.cpp` (the same flags for `total.cpp`, output `total2`).
Total: `zsh total2.sh run`. Rerun everything: `./run_cert3.sh DIR ./cert3_4`, with copies of the trees in DIR. One part: `PART=0/128 ./cert3_4 K1 20 run/K1.tree.*`.
