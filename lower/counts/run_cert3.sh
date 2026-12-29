#!/bin/sh
# run_cert3.sh DIR [program]: certifies DIR/{K1,Kc}.tree.* in 128 parts per term, 5 processes
export D=$1 P=${2:-./cert3}
seq 0 127 | sed 's/.*/K1 &/;p;s/K1/Kc/' | xargs -P 5 -L 1 sh -c 'PART=$1/128 nice -n 10 $P $0 20 $D/$0.tree.* > $D/$0.cert.$1 2>&1'
grep -l FATAL $D/*.cert.*; cat $D/*.cert.* | grep -c certified; zsh ./total2.sh $D | tail -2
