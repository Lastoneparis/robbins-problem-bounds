#!/bin/zsh
# run_cert.sh TERM nwx nprocs : certifies the leaves of out/TERM.tree.* in nprocs processes, writes out/TERM.cert.*
T=$1; for p in {0..$(($3-1))}; do PART=$p/$3 nice ./cert $T $2 out/$T.tree.<-> > out/$T.cert.$p 2>&1 & done; wait; cat out/$T.cert.*
