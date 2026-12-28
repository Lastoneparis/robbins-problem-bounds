# convergence table of paper/upper_bound.tex (upper_ivl, directed rounding); output in convergence.txt. Run in upper/ after building upper_ivl.
run(){ python3 tables.py $1 $2 $3 $4 1024 $5 $6 > T.conv.$$ && ./upper_ivl T.conv.$$ | grep 'V <=' | sed "s/^/rho=1024\/$4 /"; rm -f T.conv.$$; }
for N in 1 2 3 4 5 6 7; do run 14 $N 3.0 877 2 11; done
for q in 785 837 877 911 ; do case $q in 785) K=8;S=7;; 837) K=11;S=9;; 877) K=14;S=11;; 911) K=19;S=15;; esac; run $K 5 3.0 $q 2 $S; done
for n in 1 2 3 4; do run 14 5 3.0 877 $n 11; done
for s in 6 8 11 14 18; do run 14 5 3.0 877 2 $s; done
for W in 3.0 3.4 3.8; do run 14 5 $W 877 2 11; done
