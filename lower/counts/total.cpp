// total.cpp -- adds the certified upper ends (hexadecimal, exact) and rounds outward.  cat out/*.cert.* out/late.txt | ./total
#include "ia.hpp"
#include <iostream>
#include <string>
#include <sstream>
#include <map>
int main() { ia_init(); std::map<std::string, I> S; std::map<std::string, int> cnt, need; std::string l; while (std::getline(std::cin, l)) { std::istringstream s(l); std::string t; s >> t; if (l.find("FATAL") != std::string::npos) die("a part failed");
        if (t == "LATE1" || t == "LATE2") { std::string v; s >> v; double x = strtod(v.c_str(), nullptr); x = std::nextafter(x, 1.0); S[t] = I(x); cnt[t]++; need[t] = 1; }
        size_t p = l.find("certified upper"); if (p == std::string::npos) continue; int a, b; sscanf(l.c_str()+l.find("part"), "part %d/%d", &a, &b); size_t q = l.find('(', p); double x = strtod(l.c_str()+q+1, nullptr); S[t] = S.count(t) ? S[t]+I(x) : I(x); cnt[t] += 1+1000*a; need[t] = b+1000*(b*(b-1)/2); }
    I tot(0.0); for (auto &k : S) { if (cnt[k.first] != need[k.first]) die("parts missing"); printf("%-6s <= %.10f\n", k.first.c_str(), k.second.h+1e-10); tot = tot+k.second; }
    if (S.size() != 6) die("a term is missing"); I V = q_(7, 3)-tot; double lo = V.lo(); long m = (long)std::floor(-((-lo)*1e8))-1; if (!(((I((double)m)/I(1e8)).h) <= lo)) die("print"); printf("sum    <= %.10f\nV >= %.8f   (rounded down; interval lower end %.17g)\n", tot.h+1e-10, m/1e8, lo); }
