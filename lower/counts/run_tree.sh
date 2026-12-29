#!/bin/zsh
# run_tree.sh DIR TERM tol nwx nparts : 4 processes
seq 0 $(($5-1)) | xargs -P 4 -I{} sh -c "nice -n 10 ./tree2 $2 $3 $4 {} $5 > $1/$2.tree.{} 2> $1/$2.tlog.{}"
cat $1/$2.tlog.* | awk '{s+=$4;c+=$7;n+=$9} END{printf "tree %.7f centre %.7f leaves %d parts %d\n",s,c,n,NR}'
