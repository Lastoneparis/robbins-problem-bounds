#!/bin/zsh
# gen.sh tag seedbase npaths_per_proc ptrain [extra args]
tag=$1; sb=$2; n=$3; p=$4; shift 4
for i in {0..9}; do ./src/rich seed=$((sb+i)) n=$n c=0.045 c1=0.3 delta=0.06 train=data/$tag.$i.bin ptrain=$p "$@" > data/$tag.$i.log & done; wait
grep -h TOTAL data/$tag.*.log | awk '{split($3,a,"=");split($5,b,"=");l+=a[2];u+=b[2];k++}END{printf "lower %.6f upper %.6f gap %.6f\n",l/k,u/k,(u-l)/k}'
