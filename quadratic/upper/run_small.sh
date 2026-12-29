#!/bin/sh
# Small case of the upper bound (K=10, N=4), both losses. A few seconds. Needs python-flint.
set -e; cd "$(dirname "$0")"; PY=${PY:-python3}
cc -O3 -frounding-math -ffp-contract=off up3.c -o up3 -lm
for L in 1 0; do $PY tab3.py $L 10 4 4.2 900 1024 3 26 2.4,2.6,2.8,3.0,3.2,3.4 1.8:3.1:1.5,2.2:3.1:1.5,2.6:3.3:1.5 > T.small$L; ./up3 T.small$L 2>/dev/null; done
