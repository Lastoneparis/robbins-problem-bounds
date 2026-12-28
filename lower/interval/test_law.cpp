// the transform against exact double sums (test_law.py)
#define NOMAIN
#include "cert.cpp"
int main() { ia_init(); int Q = 34; double c[3][3] = {{3.25, 1.75, 0.125}, {40.5, 21.25, -0.375}, {0.5, 0.0625, 0.03125}}; for (auto &r : c) for (int s = 0; s < 2; s++) { V J(2*Q+1, 0.0); J[Q-7] = r[0]; J[Q+19] = r[1]; double t2, v = law(J.data(), Q, 1.0/32, 2048, s, I(r[2]), &t2); printf("%.17g %.17g %.17g %d %.17g %.17g\n", r[0], r[1], r[2], s, v, t2); } }
