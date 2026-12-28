#include "ia.hpp"
#include <random>
int main() { ia_init(); std::mt19937_64 R(5); std::uniform_real_distribution<double> U(-1, 1);
    for (int i = 0; i < 20000; i++) { double x = U(R)*(i%3 ? 3 : 600), y = U(R)*(i%2 ? 5 : 9000), z = std::fabs(U(R))*(i%2 ? 1e-3 : 50)+1e-9; I e = exp1(x), s, c; sincos1(y, s, c); I l = ilog1(z), q = isqrt(I(z)), h = iasinh(I(z)), d = I(x)/I(z), m = I(x)*I(y), a = I(x)-I(y);
        printf("%a %a %a", x, y, z); for (I v : {e, s, c, l, q, h, d, m, a}) printf(" %a %a", v.lo(), v.h); printf("\n"); } }
