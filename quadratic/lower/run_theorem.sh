#!/bin/sh
# V2 > 10.76023779 and W2 > 8.44344705; about 2.5 hours each on 3 threads of an Apple M1.
# arguments: loss (1: r(r+1), 0: r^2) K N W rnum delta0 T substeps p threads checkpoint
cd "$(dirname "$0")" && ./build13.sh low13 || exit 1
./low13 1 28 7 5 938 0.8 5 5 0.85 3 a.ck; ./low13 0 28 7 5 938 0.9 5 5 0.85 3 b.ck
