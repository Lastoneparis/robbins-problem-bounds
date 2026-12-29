#!/bin/sh
# usage: build13.sh output [extra flags];  the sha256 of low13.cpp is compiled in
cd "$(dirname "$0")"; o=$1; shift; h=$(shasum -a 256 low13.cpp | cut -c1-64)
exec clang++ -std=c++20 -O3 -mcpu=apple-m1 -frounding-math -ffp-contract=off -Wall -Wno-unused-function -Wno-unknown-pragmas -DSRC="\"$h\"" "$@" low13.cpp -o $o
