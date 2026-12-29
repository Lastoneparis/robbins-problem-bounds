#!/bin/sh
# The two upper bounds of the theorem (13,123,110 states each; one thread each, memory about 1 GB each).
set -e; cd "$(dirname "$0")"; PY=${PY:-python3}
B=2.4,2.5,2.6,2.7,2.8,2.9,3.0,3.1,3.2,3.4,3.6
R=1.8:3.1:1.5,2.0:3.1:1.5,2.2:3.1:1.5,2.4:3.1:1.5,2.6:3.1:1.5,2.8:3.1:1.5,2.2:3.0:1.5,2.6:3.0:1.5,2.2:3.3:1.5,2.6:3.3:1.5,3.0:3.3:1.5
cc -O3 -frounding-math -ffp-contract=off up3.c -o up3 -lm
for L in 1 0; do ( $PY tab3.py $L 17 10 4.4 942 1024 4 44 $B $R > T.up$L && ./up3 T.up$L 2>/dev/null ) & done; wait
