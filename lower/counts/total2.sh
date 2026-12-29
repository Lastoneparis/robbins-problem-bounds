#!/bin/zsh
# total2.sh DIR : exact outward-rounded total; R1, Rc and the late terms are the certified values of ../ivl_lower
cat ../interval/out/{R1,Rc}.cert.<-> ../interval/out/late.txt $1/K1.cert.<-> $1/Kc.cert.<-> | ./total2
