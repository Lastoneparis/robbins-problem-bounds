#!/bin/zsh
# par.sh TERM tol nwx : 8 processes, prints the sum
T=$1; mkdir -p out; for p in 0 1 2 3 4 5 6 7; do ./integ $T $2 $3 $p 8 > out/$T.$2.$3.$p & done; wait
cat out/$T.$2.$3.? | awk -v t="$*" '{u+=$5;m+=$7;e+=$9;n++}END{print t,":",n,"parts upper",u,"centres",m,"evals",e}'
