#!/bin/zsh
# ev.sh net seed n_per_proc [extra]
net=$1; sd=$2; n=$3; shift 3; t=$(mktemp -d)
for i in {0..9}; do ./src/rich seed=$sd first=$((i*n)) n=$n c=0.045 c1=0.3 delta=0.06 ${net:+net=$net} "$@" > $t/$i & done; wait
cat $t/* | python3 -c "
import sys,numpy as np
R=np.array([[float(x) for x in l.split()[2:]] for l in sys.stdin if l.startswith('B ')]);n=R[:,0].sum();s=R.sum(0)
a,b=s[1]/n,s[3]/n;va,vb=s[2]/n-a*a,s[4]/n-b*b;cv=s[5]/n-a*b
print(f'n={n:.3g} lower {a:.6f} (sd {va**.5:.4f}) upper {b:.6f} (sd {vb**.5:.4f}) gap {b-a:.6f} +- {((va+vb-2*cv)/n)**.5:.1e} se {(va/n)**.5:.1e} M {s[10]/n:.4f}+-{(s[11]/n/n)**.5:.4f} T {s[12]/n:.3f} ev {s[14]/n:.1f} viol {s[26]:.0f} forced {s[15]:.0f}')"
rm -r $t
