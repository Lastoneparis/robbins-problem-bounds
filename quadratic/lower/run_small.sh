#!/bin/sh
# small cases of both losses (about a minute); compare with ../expected/lower_small.txt
cd "$(dirname "$0")" && ./build13.sh low13 || exit 1
./low13 1 14 4 4.5 870 0.8 3 6 0.85 2; ./low13 0 14 4 4.5 870 0.9 3 6 0.85 2
