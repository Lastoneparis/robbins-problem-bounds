#!/bin/zsh
# runs the 40 chunks of runs/final/plan.json, 10 at a time; a finished chunk is not run again
cd "$(dirname $0)/.."; A=$(python3 -c "import json;p=json.load(open('runs/final/plan.json'));print(p['args'],'seed=%d'%p['seed'],'n=%d'%p['chunk_size'],'bsize=%d'%p['bsize'],'lamlo='+p['lamlo'],'m0lo='+p['m0lo'],'lamup='+p['lamup'],'m0up='+p['m0up'])")
one(){ f=runs/final/chunk$1.txt; [ -s $f ] || { ./src/rich ${=A} first=$(($1*10000000)) flog=runs/final/forced$1.txt out=$f.part && mv $f.part $f; }; }
for w in {0..9}; do for k in {0..3}; do one $((w+10*k)); done & done; wait; ls runs/final/chunk*.txt | wc -l
