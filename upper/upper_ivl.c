/* upper_ivl.c -- upper bound of V with every rounding directed upwards.   usage: tables.py ... > T ; upper_ivl T
   All constants are read from T (doubles rounded outwards from Arb enclosures).  Every arithmetic operation runs with FE_UPWARD, in each
   thread; each quantity below is an UPPER bound of the real one, and the inequalities of the proof are only used in that direction.
   The numbers U, f, a, c, x (cuts) are doubles and are treated as exact real numbers. */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <fenv.h>
#include <dispatch/dispatch.h>
#pragma STDC FENV_ACCESS ON
#pragma STDC FP_CONTRACT OFF
#define KM 64
#define NM 12
#define NB 11
#define MN 41
static int K, N, nsub, steps; static double W, lo[KM], hl[KM], hh[KM], ih[KM], node[MN], PB[MN][NB][KM], FAR[128][MN][NB], pj[128][NM+1], t0[128][NM+1], t1[128][NM+1];
static long C[KM+NM+2][NM+2], sz[NM+2], off[NM+2], S;
static inline long rank_(const int *k, int m) { long r = 0; for (int j = 0; j < m; j++) r += C[k[j]+j][j+1]; return r; }
static void unrank(long r, int m, int *k) { for (int j = m-1; j >= 0; j--) { int a = 0, b = K; while (a < b) { int c = (a+b+1)/2; if (C[c+j][j+1] <= r) a = c; else b = c-1; } k[j] = a; r -= C[a+j][j+1]; } }
static inline void next(int *k, int m) { int j = 0; while (j < m-1 && k[j] == k[j+1]) j++; k[j]++; for (int i = 0; i < j; i++) k[i] = 0; }
#define CH 20000
typedef void (^body)(int m, const int *k, long at);
static void forall(body f) { for (int m = 0; m <= N; m++) { long nc = (sz[m]+CH-1)/CH;
    dispatch_apply((size_t)nc, dispatch_get_global_queue(QOS_CLASS_UTILITY, 0), ^(size_t c) { if (fesetround(FE_UPWARD) || fegetround() != FE_UPWARD) abort();
        int k[NM+1]; long a = (long)c*CH, b = a+CH < sz[m] ? a+CH : sz[m]; unrank(a, m, k); for (long i = a; i < b; i++) { f(m, k, off[m]+i); if (i+1 < b) next(k, m); } }); } }
static inline double Yb(int st, int e, int c, int m, const int *k) { double s = FAR[st][e][c]; for (int j = 0; j < m; j++) s += PB[e][c][k[j]]; return s; }
static inline int best(int st, int e, int m, const int *k) { int r = 0; double x = 1e18; for (int c = 0; c < NB; c++) { double y = Yb(st, e, c, m, k); if (y < x) { x = y; r = c; } } return r; }
/* the cuts and the neighbours of a state: a function of X and of the middle node only, so identical in all calls of a substep */
typedef struct { long r[KM]; double x[KM]; int below[KM], in[KM], c; } Cut;
static inline void cuts(const double *X, int st, int em, int m, const int *k, Cut *t) {
    long suf[NM+2], A = 0; double Y = 0; suf[m] = 0; double q = 1-node[em]; t->c = 0;
    if (m == N) { t->c = best(st, em, m, k); Y = Yb(st, em, t->c, m, k); } else for (int j = m-1; j >= 0; j--) suf[j] = suf[j+1]+C[k[j]+j+1][j+2];
    int p = 0; for (int i = 0; i <= K; i++) { int p0 = p; while (p < m && k[p] <= i) { if (m < N) A += C[k[p]+p][p+1]; p++; }
        double up; if (m < N) { t->r[i] = off[m+1]+A+C[i+p][p+1]+suf[p]; up = X[t->r[i]]; } else up = Y+PB[em][t->c][i];
        int ni = p-p0; double a0 = i ? 1.0+p0 : 1.0+ni, sl = i ? ni*ih[i] : 0, x = (up-a0-q*lo[i])/(sl+q); t->x[i] = x < 0 ? 0 : x > hl[i] ? hl[i] : x; t->below[i] = i ? p0 : ni; t->in[i] = i ? ni : 0; } }
/* upper bound of the source at node e: cost of the accepted atoms, and the exits at capacity */
static inline double Src(const Cut *t, int st, int e, int m, const int *k) { double s = 0, q = 1-node[e], Y = m == N ? Yb(st, e, t->c, m, k) : 0;
    for (int i = 0; i <= K; i++) { double x = t->x[i]; s += x*(1.0+t->below[i]+q*lo[i])+0.5*x*x*(t->in[i]*ih[i]+q); if (m == N) s += (hh[i]-x)*(Y+PB[e][t->c][i]); } return s; }
/* upper bound of (L v)(n) for any vector v: remaining width rounded up if v >= 0, down otherwise */
static inline double Lin(const Cut *t, const double *v, int m, long at) { double s = (-W)*v[at]; if (m < N) for (int i = 0; i <= K; i++) { double z = v[t->r[i]], w = z >= 0 ? hh[i]-t->x[i] : -(t->x[i]-hl[i]); s += w*z; } return s; }
static double rd(FILE *f) { double x; if (fscanf(f, "%la", &x) != 1) abort(); return x; }
int main(int argc, char **argv) {
    FILE *f = argc > 1 ? fopen(argv[1], "r") : 0; int nb; if (!f || fscanf(f, "%d %d %d %d %d", &K, &N, &nsub, &steps, &nb) != 5 || nb != NB || K >= KM || N > NM-1 || 2*nsub >= MN || steps > 126) return 1;
    W = rd(f); for (int k = 0; k <= K; k++) { lo[k] = rd(f); hl[k] = rd(f); hh[k] = rd(f); ih[k] = rd(f); }
    int nn = 2*nsub+1; for (int e = 0; e < nn; e++) node[e] = rd(f); for (int e = 0; e < nn; e++) for (int c = 0; c < NB; c++) for (int k = 0; k <= K; k++) PB[e][c][k] = rd(f);
    for (int s = 0; s <= steps; s++) { for (int e = 0; e < nn; e++) for (int c = 0; c < NB; c++) FAR[s][e][c] = rd(f); for (int j = 0; j <= N; j++) pj[s][j] = rd(f); for (int j = 0; j <= N; j++) t0[s][j] = rd(f); for (int j = 0; j <= N; j++) t1[s][j] = rd(f); }
    fesetround(FE_UPWARD);
    for (int n = 0; n < KM+NM+2; n++) { C[n][0] = 1; for (int j = 1; j < NM+2; j++) C[n][j] = n == 0 ? 0 : C[n-1][j-1]+C[n-1][j]; }
    for (int m = 0; m <= N; m++) { sz[m] = C[K+m][m]; off[m] = S; S += sz[m]; } fprintf(stderr, "states %ld\n", S);
    double *U = malloc(S*8), *Un = malloc(S*8), *F = malloc(S*8), *A = malloc(S*8), *G = malloc(S*8), *B = malloc(S*8), *X = malloc(S*8), *S1 = malloc(S*8);
    forall(^(int m, const int *k, long at) { U[at] = Yb(steps, 0, best(steps, 0, m, k), m, k); });
    for (int st = steps-1; st >= 0; st--) {
        double *V = U; U = Un; Un = V; double *u = U; int s1 = st+1;
        forall(^(int m, const int *k, long at) { int kk[NM+1]; for (int j = 0; j < m; j++) kk[j] = k[j] ? k[j]-1 : 0; int c = best(s1, 0, m, kk), J = N-m; double s = t0[s1][J]*Yb(s1, 0, c, m, kk)+t1[s1][J]*PB[0][c][K];
            for (int j = 0; j <= J; j++) { for (int q = 0; q < j; q++) kk[m+q] = K; s += pj[s1][j]*V[off[m+j]+rank_(kk, m+j)]; } u[at] = s; });
        for (int q = nsub; q >= 1; q--) { int eh = 2*q, em = 2*q-1, el = 2*q-2; double d = node[eh]-node[el];      /* exact by construction */
            forall(^(int m, const int *k, long at) { Cut t; cuts(u, st, eh, m, k, &t); X[at] = u[at]+0.5*d*(Src(&t, st, eh, m, k)+Lin(&t, u, m, at)); });                  /* prediction, only used for the cuts */
            forall(^(int m, const int *k, long at) { Cut t; cuts(X, st, em, m, k, &t); double s = Src(&t, st, eh, m, k), z = Src(&t, st, el, m, k); S1[at] = (z-s)/d; F[at] = s+Lin(&t, u, m, at); });
            forall(^(int m, const int *k, long at) { Cut t; cuts(X, st, em, m, k, &t); A[at] = 0.5*(S1[at]+Lin(&t, F, m, at)); });                                            /* 2a >= sigma' + L f */
            forall(^(int m, const int *k, long at) { Cut t; cuts(X, st, em, m, k, &t); G[at] = Lin(&t, A, m, at)/3; });                                                        /* 3c >= L a */
            forall(^(int m, const int *k, long at) { Cut t; cuts(X, st, em, m, k, &t); double z = d*Lin(&t, G, m, at)/3; B[at] = z > 0 ? z : 0; });                            /* 3b >= d (L c)^+ */
            double mx = 0; for (long i = 0; i < S; i++) if (B[i] > mx) mx = B[i]; double eta = d*W*mx/3;
            forall(^(int m, const int *k, long at) { double z = u[at]+d*(F[at]+d*(A[at]+d*(G[at]+B[at]+eta))), y = Yb(st, el, best(st, el, m, k), m, k); u[at] = z < y ? z : y; }); }
    }
    printf("K %d N %d W %a nsub %d steps %d states %ld :  V <= %.10f  (%a)\n", K, N, W, nsub, steps, S, U[0], U[0]); return 0;
}
