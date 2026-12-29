/* up3.c -- as up2.c, plus exits with rising level (tables of tab3.py), used only where no convexity in time is needed: ends of substeps, step boundaries.
   Constants from tab_up.py (doubles, rounded outwards).  U,f,a,c, cuts are exact given doubles.  Single thread.
   -DDOWN: all roundings downwards (NOT a bound; only measures the total rounding error).  */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <fenv.h>
#pragma STDC FENV_ACCESS ON
#pragma STDC FP_CONTRACT OFF
#define KM 64
#define NM 14
#define NBM 40
#define MN 24
#define SM 100
static int LOSS, K, N, nsub, steps, NB, NC; static double be, ga, W, lo[KM], hl[KM], hh[KM], ih[KM], g2[KM], node[MN], kap[NBM];
static double PM[MN][NBM][KM], PS[MN][NBM][KM], GG[MN][NBM][KM], F0[SM][MN][NBM], FX[SM][MN][NBM], pj[SM][NM+1], t0[SM][NM+1], t1[SM][NM+1], t2[SM][NM+1];
static long C[KM+NM+2][NM+2], sz[NM+2], off[NM+2], S;
static inline long rank_(const int *k, int m) { long r = 0; for (int j = 0; j < m; j++) r += C[k[j]+j][j+1]; return r; }
static inline void next(int *k, int m) { int j = 0; while (j < m-1 && k[j] == k[j+1]) j++; k[j]++; for (int i = 0; i < j; i++) k[i] = 0; }
#define ALL int k[NM+1]; for (int m = 0; m <= N; m++) { for (int j = 0; j < m; j++) k[j] = 0; for (long i_ = 0, at = off[m]; i_ < sz[m]; i_++, at++) { if (i_) next(k, m);
#define END }}
/* exit loss: constant + one-atom terms + pair terms, k sorted upwards */
static inline double Yb(int st, int e, int c, int m, const int *k) { double s = F0[st][e][c]+m*FX[st][e][c]; int eq = 0;
    for (int j = 0; j < m; j++) { eq = (j && k[j] == k[j-1]) ? eq+1 : 0; s += GG[e][c][k[j]]+(j-eq)*PM[e][c][k[j]]+eq*PS[e][c][k[j]]; } return s; }
static inline int best(int st, int e, int m, const int *k, int nb) { int r = 0; double x = 1e300; for (int c = 0; c < nb; c++) { double y = Yb(st, e, c, m, k); if (y < x) { x = y; r = c; } } return r; }
typedef struct { long r[KM]; double x[KM]; int below[KM], in[KM], c; } Cut;
/* mean loss at distance e above the lower end of bin i:  a0 + a1 e + a2 e^2 (coefficients >= 0, increasing in q) */
static inline void acc(const Cut *t, int i, double q, double *a0, double *a1, double *a2) { double n = t->in[i], s = n*ih[i], m0 = t->below[i]+q*lo[i], m1 = s+q;
    *a0 = m0*m0+q*lo[i]+be*m0+ga; *a1 = 2*m0*m1+s+q+be*m1; *a2 = n > 1 ? (n-1)*ih[i]*s+2*s*q+q*q : 2*s*q+q*q; }
/* loss of the exit with one more atom, in bin i: increments with respect to Y(n) */
static inline void incr(int st, int e, int c, int m, const int *k, double *z) { double up = 0; int j = m;       /* up: atoms above bin i */
    for (int i = K; i >= 0; i--) { int in = 0; while (j > 0 && k[j-1] == i) { j--; in++; } z[i] = FX[st][e][c]+GG[e][c][i]+j*PM[e][c][i]+in*PS[e][c][i]+up; up += in*PM[e][c][i]; } }
static inline void cuts(const double *X, int st, int em, int m, const int *k, Cut *t) {
    long suf[NM+2], A = 0; double Y = 0, z[KM]; suf[m] = 0; double q = 1-node[em]; t->c = 0;
    if (m == N) { t->c = best(st, em, m, k, NC); Y = Yb(st, em, t->c, m, k); incr(st, em, t->c, m, k, z); } else for (int j = m-1; j >= 0; j--) suf[j] = suf[j+1]+C[k[j]+j+1][j+2];
    int p = 0; for (int i = 0; i <= K; i++) { int p0 = p; while (p < m && k[p] <= i) { if (m < N) A += C[k[p]+p][p+1]; p++; }
        double up; if (m < N) { t->r[i] = off[m+1]+A+C[i+p][p+1]+suf[p]; up = X[t->r[i]]; } else up = Y+z[i];
        t->below[i] = i ? p0 : p; t->in[i] = i ? p-p0 : 0;
        double a0, a1, a2; acc(t, i, q, &a0, &a1, &a2); double x;
        if (up <= a0) x = 0; else if (a0+hl[i]*(a1+hl[i]*a2) <= up) x = hl[i]; else { double d = up-a0; x = 2*d/(a1+sqrt(a1*a1+4*a2*d)); if (x > hl[i]) x = hl[i]; if (!(x >= 0)) x = 0; }
        t->x[i] = x; } }
static inline double Src(const Cut *t, int st, int e, int m, const int *k) { double s = 0, q = 1-node[e], Y = 0, z[KM]; if (m == N) { Y = Yb(st, e, t->c, m, k); incr(st, e, t->c, m, k, z); }
    for (int i = 0; i <= K; i++) { double x = t->x[i]; if (x > 0) { double a0, a1, a2; acc(t, i, q, &a0, &a1, &a2); s += x*(a0+x*(0.5*a1+x*a2/3)); } if (m == N) s += (hh[i]-x)*(Y+z[i]); } return s; }
/* the exits at capacity are not convex in time: an upper bound of -sigma'' (see the note) */
static inline double Kap(const Cut *t, int m, const int *k) { double s = 0, w = 0; for (int j = 0; j < m; j++) if (k[j]) w += g2[k[j]]; for (int i = 0; i <= K; i++) s += (hh[i]-t->x[i])*(w+g2[i]); return s*kap[t->c]; }
static inline double Lin(const Cut *t, const double *v, int m, long at) { double s = (-W)*v[at]; if (m < N) for (int i = 0; i <= K; i++) { double z = v[t->r[i]], w = z >= 0 ? hh[i]-t->x[i] : -(t->x[i]-hl[i]); s += w*z; } return s; }
static double rd(FILE *f) { double x; if (fscanf(f, "%la", &x) != 1) abort(); return x; }
int main(int argc, char **argv) {
    FILE *f = argc > 1 ? fopen(argv[1], "r") : 0, *pol = argc > 2 ? fopen(argv[2], "wb") : 0;
    if (!f || fscanf(f, "%d %d %d %d %d %d %d", &LOSS, &K, &N, &nsub, &steps, &NB, &NC) != 7 || NB > NBM || K >= KM || N > NM-2 || 2*nsub >= MN || steps >= SM) return 1;
    be = LOSS ? 3 : 2; ga = LOSS ? 2 : 1;
    W = rd(f); for (int k = 0; k <= K; k++) { lo[k] = rd(f); hl[k] = rd(f); hh[k] = rd(f); ih[k] = rd(f); g2[k] = rd(f); }
    int nn = 2*nsub+1; for (int e = 0; e < nn; e++) node[e] = rd(f); for (int c = 0; c < NC; c++) kap[c] = rd(f);
    for (int e = 0; e < nn; e++) for (int c = 0; c < NB; c++) { for (int k = 0; k <= K; k++) PM[e][c][k] = rd(f); for (int k = 0; k <= K; k++) PS[e][c][k] = rd(f); for (int k = 0; k <= K; k++) GG[e][c][k] = rd(f); }
    for (int s = 0; s <= steps; s++) { for (int e = 0; e < nn; e++) for (int c = 0; c < NB; c++) { F0[s][e][c] = rd(f); FX[s][e][c] = rd(f); }
        for (int j = 0; j <= N; j++) pj[s][j] = rd(f); for (int j = 0; j <= N; j++) t0[s][j] = rd(f); for (int j = 0; j <= N; j++) t1[s][j] = rd(f); for (int j = 0; j <= N; j++) t2[s][j] = rd(f); }
#ifdef DOWN
    fesetround(FE_DOWNWARD);
#else
    if (fesetround(FE_UPWARD) || fegetround() != FE_UPWARD) abort();
#endif
    for (int n = 0; n < KM+NM+2; n++) { C[n][0] = 1; for (int j = 1; j < NM+2; j++) C[n][j] = n == 0 ? 0 : C[n-1][j-1]+C[n-1][j]; }
    for (int m = 0; m <= N; m++) { sz[m] = C[K+m][m]; off[m] = S; S += sz[m]; } fprintf(stderr, "states %ld\n", S);
    double *U = malloc(S*8), *Un = malloc(S*8), *F = malloc(S*8), *A = malloc(S*8), *G = malloc(S*8), *B = malloc(S*8), *X = malloc(S*8), *S1 = malloc(S*8);
    { ALL U[at] = Yb(steps, 0, best(steps, 0, m, k, NB), m, k); END }
    for (int st = steps-1; st >= 0; st--) {
        double *V = U; U = Un; Un = V; double *u = U; int s1 = st+1;
        { ALL int kk[NM+1]; for (int j = 0; j < m; j++) kk[j] = k[j] ? k[j]-1 : 0; int J = N-m; double s = 1e300;       /* more than N atoms: the exit with the least total tail */
            for (int c = 0; c < NB; c++) { double z = FX[s1][0][c]+GG[0][c][K]+m*PM[0][c][K], t = t0[s1][J]*Yb(s1, 0, c, m, kk)+t1[s1][J]*z+t2[s1][J]*(0.5*PS[0][c][K]); if (t < s) s = t; }
            for (int j = 0; j <= J; j++) { for (int q = 0; q < j; q++) kk[m+q] = K; s += pj[s1][j]*V[off[m+j]+rank_(kk, m+j)]; } u[at] = s; END }
        if (pol) { fprintf(stderr, "no policy dump in up3\n"); return 1; }
        for (int q = nsub; q >= 1; q--) { int eh = 2*q, em = 2*q-1, el = 2*q-2; double d = node[eh]-node[el], mx = 0;
            { ALL Cut t; cuts(u, st, eh, m, k, &t); X[at] = u[at]+0.5*d*(Src(&t, st, eh, m, k)+Lin(&t, u, m, at)); END }                 /* prediction, only for the cuts */
            { ALL Cut t; cuts(X, st, em, m, k, &t); double s = Src(&t, st, eh, m, k), z = Src(&t, st, el, m, k); S1[at] = (z-s)/d; if (m == N) s += Kap(&t, m, k)*d*d/8; F[at] = s+Lin(&t, u, m, at); if (pol) { double c = t.c; fwrite(t.x, 8, K+1, pol); fwrite(&c, 8, 1, pol); } END }
            { ALL Cut t; cuts(X, st, em, m, k, &t); A[at] = 0.5*(S1[at]+Lin(&t, F, m, at)); END }
            { ALL Cut t; cuts(X, st, em, m, k, &t); G[at] = Lin(&t, A, m, at)/3; END }
            { ALL Cut t; cuts(X, st, em, m, k, &t); double z = d*Lin(&t, G, m, at)/3; B[at] = z > 0 ? z : 0; if (B[at] > mx) mx = B[at]; END }
            double eta = d*W*mx/3; char *sw = pol ? malloc(S) : 0;
            { ALL double z = u[at]+d*(F[at]+d*(A[at]+d*(G[at]+B[at]+eta))); int c = best(st, el, m, k, NB); double y = Yb(st, el, c, m, k); u[at] = z < y ? z : y; if (sw) sw[at] = z < y ? 0 : 1+c; END }
            if (pol) { fwrite(sw, 1, S, pol); free(sw); } }
        fprintf(stderr, "%d %.7f\n", st, U[0]); }
    printf("loss %s K %d N %d W %a nsub %d steps %d states %ld :  bound %.10f  (%a)\n", LOSS ? "r(r+1)" : "r^2", K, N, W, nsub, steps, S, U[0], U[0]); return 0;
}
