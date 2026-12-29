/* low4.c -- lower bounds for the loss c(r)-lam*r, c = r(r+1) (LOSS 1) or r^2 (LOSS 0), at most N past atoms counted: sub-solution on grid nodes ("corner" interpolation), all roundings downwards.
   usage: low4 LOSS M N W rnum nsub steps lam V1       (V1: proved lower bound of the least expected rank; the last column is lam*V1 + bound)     ratio r = rnum/1024;  nodes 0 = x_0 < x_1 < ... < x_M = W, x_k = W r^(M-k)
   u(omega) = E U(c), every atom of omega in the cell (x_{k-1},x_k] goes to one of its two ends with its mean kept, independently.
   At most N atoms are kept; atoms above W are deleted.  Starts from a known lower bound L0 of the value plus a half-prophet term; every iterate is a valid bound. */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <fenv.h>
#pragma STDC FENV_ACCESS ON
#pragma STDC FP_CONTRACT OFF
#define MM 70
#define NM 44
static int LOSS, M, N, nsub, steps; static double be, ga, W, r, xl[MM], xh[MM], hl[MM], hh[MM]; static long C[MM+NM+2][NM+2], sz[NM+2], off[NM+2], S;
#define UP(expr_neg) (-(expr_neg))                       /* UP(-a*b...) : write the negated quantity, rounded down, negate -> rounded up */
static inline long rk(const int *k, int m) { long s = off[m]; for (int j = 0; j < m; j++) s += C[k[j]+j][j+1]; return s; }
static inline void next(int *k, int m) { int j = 0; while (j < m-1 && k[j] == k[j+1]) j++; k[j]++; for (int i = 0; i < j; i++) k[i] = 0; }
#define ALL int k[NM+2]; for (int m = 0; m <= N; m++) { for (int j = 0; j < m; j++) k[j] = 0; for (long i_ = 0, at = off[m]; i_ < sz[m]; i_++, at++) { if (i_) next(k, m);
#define END }}
/* value of a sorted list of m <= N+1 atoms.  For N+1 atoms the highest one is deleted; it may not be the one whose end is highest, so with weight
   th = a/(a+b) (a, b atoms at the last but one / last node) one atom is raised to the last node (see the note).  A minimum of linear forms with weights >= 0. */
typedef struct { long i, i2; double th; } Ix;
static inline Ix idx(int *k, int m) { Ix t; t.th = 0; if (m <= N) { t.i = t.i2 = rk(k, m); return t; } int tp = k[N], j = N-1; t.i = t.i2 = rk(k, N); while (j >= 0 && k[j] == tp) j--; if (j < 0 || k[j] != tp-1) return t;
    int l = j; while (l >= 0 && k[l] == tp-1) l--; double a = j-l, n = a+(N-j); t.th = UP(-a/n); k[j] = tp; t.i2 = rk(k, N); k[j] = tp-1; return t; }
static inline double val(const double *A, Ix t) { double x = A[t.i]; if (t.i2 == t.i) return x; double y = A[t.i2]; return y < x ? x+(-t.th)*UP(y-x) : x; }
/* loss of stopping: x = j+z, z = q y;  C = x^2 + b1 x + z + g0,  b1 = be-lam, g0 = ga-lam;  cl rounded down, cu rounded up (yl <= y <= yu) */
static double b1, g0, lam, inch[NM+2];
static inline double cl(double q, double yl, double yu, double j) { double z = q*yl, x = j+z, t = b1 >= 0 ? b1*x : (-(-b1))*UP(-j-UP((-q)*yu)); return x*x+z+t+g0; }
static inline double cu(double q, double yl, double yu, double j) { double z = UP((-q)*yu), x = UP(-j-z), t = b1 >= 0 ? UP((-b1)*x) : UP((-b1)*(j+q*yl)); return UP((-x)*x-z-t-g0); }
/* lower bound of C over q in {q}, y in the cell, for a fixed j */
static inline double cmin(double q, double yl, double yu, double j) { double x0 = j+q*yl, x1 = UP(-j-UP((-q)*yu)), h = -0.5*b1, z = q*yl; if (x0 >= h) return x0*x0+b1*(b1 >= 0 ? x0 : x0)-1e-12*(1+x0*x0)+z+g0; if (x1 <= h) return x1*x1+b1*x1-1e-12*(1+x1*x1)+z+g0; return (-h)*h-1e-12*(1+h*h)+z+g0; }
/* x times a width in [h, H], rounded down for either sign of x */
static inline double wd(double h, double H, double x) { return x >= 0 ? h*x : H*x; }
/* lower bound of the integral over a cell of width in [h, H] of min(line t0->t1, line L0->L1) */
static inline double mn(double h, double H, double t0, double t1, double L0, double L1) { double a = UP(L0-t0), b = UP(L1-t1);       /* upper bounds of t-L */
    if (a <= 0 && b <= 0) return wd(h, H, 0.5*(t0+t1)); double al = t0-L0, bl = t1-L1; if (al >= 0 && bl >= 0) return wd(h, H, 0.5*(L0+L1));
    if (a > 0 && b > 0) return wd(h, H, 0.5*((t0 < L0 ? t0 : L0)+(t1 < L1 ? t1 : L1)));
    double p = a > 0 ? a : b, n = a > 0 ? -b : -a;       /* p >= positive end, n <= size of the negative end */
    return wd(h, H, 0.5*(t0+t1)+(-0.5*p)*p/UP(-p-n > 0 ? -p-n : -(p+n))*1.0); }
/* step boundary: past atoms with old coordinate in (W, W/r] have levels in the top cell (x_{M-1}, W] but are not in the list k.  The loss is not monotone, so take the least value
   over all numbers of such atoms at the two nodes of the top cell (at most N-m of them count). */
static double low_top(const double *U, int *k, int m) { long b = off[m]; double z; for (int j = 0; j < m; j++) b += C[k[j]+j][j+1]; z = U[b];
    for (int t = 1; t <= N-m; t++) for (int l = 0; l <= t; l++) { long s = b-off[m]+off[m+t]; for (int j = m; j < m+t; j++) s += C[(j < m+l ? M-1 : M)+j][j+1]; if (U[s] < z) z = U[s]; } return z; }
typedef struct { double u0, u1; } Two;
/* lower bounds of  sum_k Phi_k(c) - W U(c)  at both ends of the substep, r = 0 (q0, values A) and r = d (q1, values B); one choice of case for both */
static double marg = 1e300;                                      /* least margin of the test for atoms above W */
static Two Hc(const double *A, const double *B, double q0, double q1, double d, int m, const int *k, long at) {
    Two s = {0, 0}; Ix up[MM]; int kk[NM+2]; double dd = LOSS == 2 ? 0 : 0.25*d*d;
    if (m < N) { long suf[NM+2]; suf[m] = 0; for (int j = m-1; j >= 0; j--) suf[j] = suf[j+1]+C[k[j]+j+1][j+2]; long P = 0; int p = 0; for (int i = 0; i <= M; i++) { while (p < m && k[p] <= i) { P += C[k[p]+p][p+1]; p++; } up[i].i = up[i].i2 = off[m+1]+P+C[i+p][p+1]+suf[p]; up[i].th = 0; } }
    else for (int i = 0; i <= M; i++) { int p = 0; while (p < m && k[p] <= i) { kk[p] = k[p]; p++; } kk[p] = i; for (int j = p; j < m; j++) kk[j+1] = k[j]; up[i] = idx(kk, m+1); }
    int p = 0;                                            /* p = number of atoms at nodes < i-1 when cell i is treated */
    for (int i = 1; i <= M; i++) { while (p < m && k[p] < i-1) p++; int a = 0, b = 0; while (p+a < m && k[p+a] == i-1) a++; while (p+a+b < m && k[p+a+b] == i) b++;
        int n = a+b; double x0 = xl[i-1], x1 = xl[i], h = hl[i], H = hh[i], j = p+a, e0 = UP(-xh[i-1]*xh[i-1]*dd), e1 = UP(-xh[i]*xh[i]*dd);
        double A0 = val(A, up[i-1]), A1 = val(A, up[i]), B0 = val(B, up[i-1]), B1 = val(B, up[i]);
        double hq0 = UP((-0.5*hh[i])*q0), hq1 = UP((-0.5*hh[i])*q1), c0 = LOSS == 2 ? 0 : UP((-hq0)*hq0), c1 = LOSS == 2 ? 0 : UP((-hq1)*hq1);            /* tangent at the middle of the cell instead of the parabola */
        double X0 = xh[i-1], X1 = xh[i], tA0 = cl(q0, x0, X0, j)-e0, tA1 = cl(q0, x1, X1, j)-e1, tB0 = cl(q1, x0, X0, j)-e0, tB1 = cl(q1, x1, X1, j)-e1;
        if (!n) { s.u0 += mn(h, H, tA0-c0, tA1-c0, A0, A1); s.u1 += mn(h, H, tB0-c1, tB1-c1, B0, B1); continue; }
        /* atoms at the ends of this cell: the continuation values of all lists with the same n+1 atoms on the two nodes */
        double Al = A0 < A1 ? A0 : A1, Ah = A0 > A1 ? A0 : A1, Bl = B0 < B1 ? B0 : B1, Bh = B0 > B1 ? B0 : B1;
        for (int z = 0; z <= n+1; z++) if (z != a && z != a+1) { memcpy(kk, k, sizeof(int)*p); for (int w = 0; w <= n; w++) kk[p+w] = w < z ? i-1 : i; for (int w = p+n; w < m; w++) kk[w+1] = k[w]; Ix t = idx(kk, m+1);
            double g = val(A, t), f = val(B, t); if (g < Al) Al = g; if (g > Ah) Ah = g; if (f < Bl) Bl = f; if (f > Bh) Bh = f; }
        #define CU4(q) fmax(fmax(cu(q, x0, X0, p), cu(q, x1, X1, p)), fmax(cu(q, x0, X0, p+n), cu(q, x1, X1, p+n)))
        if (CU4(q0) <= Al && CU4(q1) <= Bl) { s.u0 += wd(h, H, 0.5*((tA0-c0)+(tA1-c0))); s.u1 += wd(h, H, 0.5*((tB0-c1)+(tB1-c1))); continue; }     /* all accepted */
        double la = 1e300, lb = 1e300; for (int z = 0; z <= n; z++) { double t = cmin(q0, x0, X1, p+z); if (t < la) la = t; t = cmin(q1, x0, X1, p+z); if (t < lb) lb = t; }
        if (la-e1 >= Ah && lb-e1 >= Bh && la-e1 >= Bh && lb-e1 >= Ah) { s.u0 += wd(h, H, 0.5*(A0+A1)); s.u1 += wd(h, H, 0.5*(B0+B1)); continue; }                              /* all rejected */
        if (n == 1) { double y = xh[i], s0_ = UP(-1-b1-2*UP(-p-UP((-q1)*y))), s1_ = UP(1+b1+2*(p+1+q0*x0)), sl; if (s0_ < 0) s0_ = 0; if (s1_ < 0) s1_ = 0; sl = UP((-q1)*UP(-s0_-s1_)); double de = UP((-0.125*sl)*hh[i]*hh[i]);
            s.u0 += mn(h, H, tA0-c0, tA1-c0, Al, Al)-de; s.u1 += mn(h, H, tB0-c1, tB1-c1, Bl, Bl)-de; continue; }
        double Fa[NM+2], Fb[NM+2]; for (int z = 0; z <= n; z++) { double t = cmin(q0, x0, X1, p+z)-e1; Fa[z] = t < Al ? t : Al; t = cmin(q1, x0, X1, p+z)-e1; Fb[z] = t < Bl ? t : Bl; }
        double ma = Fa[a], mb = Fb[a]; for (int l = 0; l < a; l++) for (int g = a+1; g <= n; g++) { double t = ((g-a)*Fa[l]+(a-l)*Fa[g])/(g-l); if (t < ma) ma = t; t = ((g-a)*Fb[l]+(a-l)*Fb[g])/(g-l); if (t < mb) mb = t; }
        s.u0 += wd(h, H, ma); s.u1 += wd(h, H, mb); }
    { double cw = cl(q0, W, W, m), g = cw-A[at], f = cw-B[at]; if (g < marg) marg = g; if (f < marg) marg = f; }
    if (!(q0*W >= -b1 && marg > 0)) { fprintf(stderr, "W too small\n"); exit(3); }                                                     /* atoms above W are never accepted with profit */
    s.u0 += (-W)*A[at]; s.u1 += (-W)*B[at]; return s; }
/* upper bound of the loss due to the curvature of the path:  sum_k h_k max(e+(c+ends)) + W e-(c) */
static double Mar(const double *e, int m, const int *k, long at) { double s = 0, l = 0; int kk[NM+2]; for (int i = 0; i <= M; i++) { int p = 0; while (p < m && k[p] <= i) { kk[p] = k[p]; p++; } kk[p] = i; for (int j = p; j < m; j++) kk[j+1] = k[j];
        Ix t = idx(kk, m+1); double z = e[t.i] > e[t.i2] ? e[t.i] : e[t.i2]; if (z < 0) z = 0; if (i) s -= hh[i]*(l > z ? l : z); l = z; } double w = e[at] < 0 ? -e[at] : 0; return UP(s+(-W)*w); }
int main(int argc, char **v) { if (argc < 8) return 1; LOSS = atoi(v[1]); M = atoi(v[2]); int NN = atoi(v[3]); W = atof(v[4]); int rn = atoi(v[5]); nsub = atoi(v[6]); steps = atoi(v[7]);
    if (M >= MM || NN > NM-2) return 1; r = rn/1024.0; be = LOSS ? 3 : 2; ga = LOSS == 1 ? 2 : 1; if (fesetround(FE_DOWNWARD) || fegetround() != FE_DOWNWARD) abort();
    xl[M] = xh[M] = W; for (int k = M-1; k >= 1; k--) { xl[k] = r*xl[k+1]; xh[k] = UP((-r)*xh[k+1]); } xl[0] = xh[0] = 0;
    for (int k = 1; k <= M; k++) { hl[k] = xl[k]-xh[k-1]; hh[k] = UP(xl[k-1]-xh[k]); }
    for (int n = 0; n <= M+NN+2; n++) { C[n][0] = 1; for (int j = 1; j <= NN+2; j++) C[n][j] = n == 0 ? 0 : C[n-1][j-1]+C[n-1][j]; }
    S = 0; for (int m = 0; m <= NN+1; m++) { sz[m] = C[M+m][m]; off[m] = S; if (m <= NN) S += sz[m]; } fprintf(stderr, "states %ld, x1 = %g\n", S, xl[1]);
    double *U = malloc(S*8), *Un = malloc(S*8), *P = malloc(S*8), *Q = malloc(S*8), *G = malloc(S*8), *E = malloc(S*8), *R = calloc(S, 8); U[0] = ga;       /* the loss is at least c(1) >= ga */
    double vm = 1-r; double nv[64], V1 = argc > 9 ? atof(v[9]) : 0; if (LOSS > 1) return 1; lam = argc > 8 ? atof(v[8]) : 0; b1 = be-lam; g0 = ga-lam;
    if (lam > (LOSS ? 2*(NN+2) : 2*NN+3) || lam > be+3 || lam < 0) { fprintf(stderr, "lam too large for N\n"); return 1; }
    double ls[NM+3], L0; for (int J = 0; J <= NN+1; J++) { ls[J] = 1e300; for (int R = J+1; R < 60; R++) { double t = (LOSS ? (double)R*(R+1) : (double)R*R)-UP((-lam)*R); if (t < ls[J]) ls[J] = t; } }      /* min over r > J of c(r)-lam r */
    L0 = ls[0]; for (int J = 0; J <= NN; J++) { inch[J] = ls[J+1]-ls[J]-1e-13; if (inch[J] < 0) inch[J] = 0; } L0 -= 1e-12;
    /* em[k] <= exp(-x_k), from the series of exp(x/64) with a remainder, everything rounded safely: 1/exp(x) with exp rounded up */
    double em[MM+2]; em[M+1] = 0; for (int k = 0; k <= M; k++) { double z = UP(-xh[k]/64), t = 1; for (int j = 20; j >= 1; j--) t = UP(-1-UP((-z)*t)/j*1.0); t = UP(-t-1e-15); for (int j = 0; j < 6; j++) t = UP((-t)*t); em[k] = 1/t; }
    double eM = em[M]; em[M] = 0; (void)eM; for (int e = 0; e <= nsub; e++) nv[e] = floor(vm*e/nsub*16777216)/16777216; nv[nsub] = vm;
    for (N = getenv("NMIN") ? atoi(getenv("NMIN")) : argc > 9 ? 0 : NN; N <= NN; N++) { if (lam > (LOSS ? 2*(N+2) : 2*N+3)) continue;                  /* c(r)-lam r must be nondecreasing for r >= N+1 */
        if (0) { for (long i = sz[N]-1; i >= 0; i--) U[off[N]+i] = 0; int k[NM+2] = {0}; for (long i = 0; i < sz[N]; i++) { if (i) next(k, N); U[off[N]+i] = U[rk(k, N-1)]; } }     /* the highest atom is deleted */
        long SN = off[N]+sz[N]; memset(G, 0, SN*8); memset(R, 0, SN*8); { /* start: v >= E min_{r>J} (c(r)-lam r), J = #{x_j < Y}, Y ~ Exp(1) the lowest later atom, atoms moved up by one node; L0 <= the value */
            ALL double s = L0; for (int j = 0; j < m; j++) { s += inch[j]*(k[j]+1 > M ? 0 : em[k[j]+1]); } U[at] = s; END }
        double mgmin = 1e300, tht = 0, prev = -1e9, prev2 = 0; int st;
        for (st = 0; st < steps; st++) {
            { ALL double s = 0; int kk[NM+2], z = 0; while (z < m && k[z] == 1) z++; int f = 0; while (f < m && k[f] == 0) f++; z = 0; while (f+z < m && k[f+z] == 1) z++;         /* one step: x_k -> x_{k-1}; the atoms of x_1 go to 0 or x_1 */
                double w[NM+2], wu[NM+2]; w[0] = wu[0] = 1; for (int j = 0; j < z; j++) { w[j+1] = wu[j+1] = 0; for (int g = j+1; g >= 0; g--) { w[g] = w[g]*r+(g ? w[g-1]*(1-r) : 0); wu[g] = UP((-wu[g])*r+(g ? (-wu[g-1])*(1-r) : 0)); } }                        /* w[g]: probability that g of them go to 0 */
                for (int j = f+z; j < m; j++) kk[j] = k[j]-1; for (int g = 0; g <= z; g++) { for (int j = 0; j < f+z; j++) kk[j] = j < f+g ? 0 : 1; double lt = low_top(U, kk, m); s += lt >= 0 ? w[g]*lt : wu[g]*lt; } Un[at] = s; END }
            { double *t = U; U = Un; Un = t; }
            for (int q = nsub; q >= 1; q--) { marg = 1e300; double em_ = 0, d = nv[q]-nv[q-1], q0 = 1-nv[q], q1 = 1-nv[q-1];
                for (long i = 0; i < SN; i++) P[i] = U[i]+d*G[i];
                { ALL Two h = Hc(U, P, q0, q1, d, m, k, at); Q[at] = U[at]+0.5*d*(h.u0+h.u1)+R[at]; END }                     /* R: correction seen in the previous substep */                         /* prediction: any numbers may be used */
                { ALL Two h = Hc(U, Q, q0, q1, d, m, k, at); P[at] = U[at]+0.5*d*(h.u0+h.u1); G[at] = h.u1; double z = h.u1-h.u0, zu = UP(h.u0-h.u1); E[at] = z >= 0 ? UP((-0.125*d)*zu) : 0.125*d*z; if (-E[at] > em_) em_ = -E[at]; END }
                if (!(marg > em_)) { fprintf(stderr, "W too small (margin)\n"); exit(3); } if (marg-em_ < mgmin) mgmin = marg-em_;
                double th = 0; { ALL double z = P[at]+(-d)*Mar(E, m, k, at), t = UP(z-Q[at]); if (t > th) th = t; R[at] += z-Q[at]; END } tht += th;
                for (long i = 0; i < SN; i++) U[i] = Q[i]-th; }
            if (getenv("V")) fprintf(stderr, "%d %.5f\n", st+1, U[0]);
            if (st > 14 && fabs(U[0]-prev) < 2e-5) { st++; prev2 = prev; break; } prev2 = prev; prev = U[0]; }
        double tot = lam*V1+U[0];
        printf("loss %s M %d N %d W %g r %d/1024 nsub %d steps %d states %ld: lam %g V1 %.12g start %.4f capped value %.8f  lower bound %.10f  (last change %.1e, time error %.1e per step, margin at W %.1f)\n", LOSS ? "r(r+1)" : "r^2", M, N, W, rn, nsub, st, SN, lam, V1, L0, U[0], tot, U[0]-prev2, tht/st, mgmin); fflush(stdout); }
    return 0; }
