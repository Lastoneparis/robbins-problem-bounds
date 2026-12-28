#!/bin/zsh
# deliberate failures: each line must report a refusal or a detected violation
F=(-std=c++17 -O3 -mcpu=native -frounding-math -ffp-contract=off); mkdir -p neg
echo "1 rounding to nearest instead of upward in the interval library:"; sed 's/FE_UPWARD/FE_TONEAREST/; s/die("rounding inactive")/(void)0/' ia.hpp > neg/ia.hpp; cp test_ia.cpp neg/; clang++ $F -o neg/test_ia neg/test_ia.cpp; (cd neg; python3 ../test_ia.py | grep -v BAD | head -1)
echo "2 same, with the start-up check kept:"; sed 's/FE_UPWARD/FE_TONEAREST/' ia.hpp > neg/ia.hpp; clang++ $F -o neg/test_ia neg/test_ia.cpp; ./neg/test_ia
echo "3 a base cell missing from the tree:"; grep -v '^C 30 ' out/t.txt > neg/t3; ./cert Rc 20 neg/t3
echo "4 a leaf missing:"; sed '10s/L0 $//' out/t.txt > neg/t4; ./cert Rc 20 neg/t4
echo "5 a base cell twice:"; (cat out/t.txt; grep '^C 30 ' out/t.txt) > neg/t5; ./cert Rc 20 neg/t5
echo "6 L = 2.24, too large for the cap c = 0.3:"; sed 's/LL = q_(22202, 10000)/LL = q_(22400, 10000)/g; s/#include "ia.hpp"/#include "..\/ia.hpp"/; s/#include "grid.h"/#include "..\/grid.h"/' cert.cpp > neg/cert6.cpp; clang++ $F -o neg/cert6 neg/cert6.cpp; ./neg/cert6 Rc 20 out/t.txt
