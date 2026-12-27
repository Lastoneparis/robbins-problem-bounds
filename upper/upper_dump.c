/* upper.c -- deterministic upper bound for V (Robbins' problem): expected rank of an explicit rule, by a supersolution.
   Information of the rule: time and the numbers of past atoms in the bins (g[k-1], g[k]], k = 1..K, and [0,g[0]] (k = 0), up to
   level W = g[K]; atoms above W are not seen.  Given this information the seen atoms are uniform in their bins and the unseen ones
   Poisson, with the density e^tau - 1.  (A rejected atom is replaced by a uniform point of its bin, which is not higher in law; atoms
   of bin 0 are counted at level 0: both can only raise the ranks.)  With more than N seen atoms, or at the final time, the rule
   switches to the best of finitely many rules chi_b, with expected rank Y = J_b + sum p_b + mean of p_b over the unseen atoms.
   One step = the time in which levels are divided by rho; in units of its start an atom is (v,y), rate dv dy.
   In a substep the rule accepts y in bin k iff y < cut_k(n), a number fixed on the substep (any choice is allowed): the generator is then affine jointly in (v,u),
   so a cubic supersolution can be checked exactly.   usage: upper K N W rho nsub steps  */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
#include <dispatch/dispatch.h>
#define KM 130
#define NM 12
#define NB 11
static const double BB[NB] = {2.0, 1.6, 1.7, 1.8, 1.9, 2.1, 2.2, 2.3, 2.45, 2.6, 2.8};
static double PB[3][NB][KM+1], FAR[3][NB], D0; static int K, N; static double W, rho, g[KM+1], h[KM+1], lo[KM+1];
static long C[KM+NM+2][NM+2], sz[NM+2], off[NM+2], S;
static inline long rank_(const int *k, int m) { long r = 0; for (int j = 0; j < m; j++) r += C[k[j]+j][j+1]; return r; }
static void unrank(long r, int m, int *k) { for (int j = m-1; j >= 0; j--) { int a = 0, b = K; while (a < b) { int c = (a+b+1)/2; if (C[c+j][j+1] <= r) a = c; else b = c-1; } k[j] = a; r -= C[a+j][j+1]; } }
static inline void next(int *k, int m) { int j = 0; while (j < m-1 && k[j] == k[j+1]) j++; k[j]++; for (int i = 0; i < j; i++) k[i] = 0; }
#define CH 20000
typedef void (^body)(int m, long i, const int *k, long at);
static void forall(body f) {
    for (int m = 0; m <= N; m++) { long nc = (sz[m]+CH-1)/CH;
        dispatch_apply((size_t)nc, dispatch_get_global_queue(QOS_CLASS_USER_INITIATED, 0), ^(size_t c) {
            int k[NM+1]; long a = (long)c*CH, b = a+CH < sz[m] ? a+CH : sz[m]; unrank(a, m, k);
            for (long i = a; i < b; i++) { f(m, i, k, off[m]+i); if (i+1 < b) next(k, m); } }); } }
/* chi_b = "first atom of level <= b": J_b = 1 + b/2 + 1/(b^2-1); p_b(w) = P(final score > w) = 1 - w/(b+1) (w <= b), (w/b)^-b/(b+1) (w > b) */
static double Pint(double b, double w) { return w <= b ? w-w*w/(2*(b+1)) : b-b*b/(2*(b+1))+b/((b+1)*(b-1))*(1-pow(w/b, 1-b)); }
static void setv(int e, double v) { double q = 1.0-v; for (int c = 0; c < NB; c++) { double b = BB[c]; PB[e][c][0] = 1.0;
    for (int k = 1; k <= K; k++) PB[e][c][k] = (Pint(b, q*g[k])-Pint(b, q*lo[k]))/(q*h[k])*(1+1e-13);
    FAR[e][c] = q*W >= b ? 1+b/2+1/(b*b-1)+(D0+v)/q*b/((b+1)*(b-1))*pow(q*W/b, 1-b)*(1+1e-13)+1e-12 : 1e9; } }
static inline double Yb(int e, int c, int m, const int *k) { double s = FAR[e][c]; for (int j = 0; j < m; j++) s += PB[e][c][k[j]]; return s; }
static inline int best(int e, int m, const int *k) { int r = 0; double x = 1e18; for (int c = 0; c < NB; c++) { double y = Yb(e, c, m, k); if (y < x) { x = y; r = c; } } return r; }
static inline double Yv(int e, int m, const int *k) { return Yb(e, best(e, m, k), m, k)+1e-13; }
/* generator for the cuts given by uc (time vc), values u, time v; e: end of the substep (index of PB) */
static inline double Fat(const double *uc, double vc, int ec, const double *u, double v, int e, int m, const int *k, long at) {
    double un = u[at], s = 0.0, qc = 1.0-vc, q = 1.0-v; long A[NM+2], B[NM+2], suf = 0, pre = 0; double Yc = 0, Yn = 0; int c = 0;
    if (m == N) { c = best(2, m, k); Yc = Yb(ec, c, m, k); Yn = Yb(e, c, m, k); }      /* the continuation b is fixed on the substep */
    else { for (int j = m-1; j >= 0; j--) { B[j+1] = suf; suf += C[k[j]+j+1][j+2]; } B[0] = suf; for (int j = 0; j < m; j++) { A[j] = pre; pre += C[k[j]+j][j+1]; } A[m] = pre; }
    int p = 0; const double *ul = u+off[m+1], *ucl = uc+off[m+1];
    for (int i = 0; i <= K; i++) {
        int p0 = p; while (p < m && k[p] <= i) p++; int ni = p-p0, Nb = p0;
        double up, upc; if (m == N) { up = Yn+PB[e][c][i]; upc = Yc+PB[ec][c][i]; } else { long r = A[p]+C[i+p][p+1]+B[p]; up = ul[r]; upc = ucl[r]; }
        double a0 = 1.0+Nb, sl = 0.0; if (i == 0) a0 += ni; else sl = ni/h[i];
        /* accept y = lo + x: cost a0 + sl x + q (lo + x); cut x* from upc at the start of the substep */
        double x = (upc-a0-qc*lo[i])/(sl+qc); if (x < 0) x = 0; if (x > h[i]) x = h[i];
        s += x*(a0+q*lo[i]+0.5*x*(sl+q))+(h[i]-x)*up-h[i]*un;
    }
    return s;
}
/* linear part of the generator (accepted costs and values at capacity put to 0), for the same cuts */
static inline double Lat(const double *uc, double vc, int ec, const double *u, int m, const int *k, long at) {
    double un = u[at], s = 0.0, qc = 1.0-vc; long A[NM+2], B[NM+2], suf = 0, pre = 0;
    if (m == N) return -W*un;
    (void)ec; for (int j = m-1; j >= 0; j--) { B[j+1] = suf; suf += C[k[j]+j+1][j+2]; } B[0] = suf; for (int j = 0; j < m; j++) { A[j] = pre; pre += C[k[j]+j][j+1]; } A[m] = pre;
    int p = 0; const double *ul = u+off[m+1], *ucl = uc+off[m+1];
    for (int i = 0; i <= K; i++) {
        int p0 = p; while (p < m && k[p] <= i) p++; int ni = p-p0; long r = A[p]+C[i+p][p+1]+B[p];
        double a0 = 1.0+p0, sl = 0.0; if (i == 0) a0 += ni; else sl = ni/h[i];
        double x = (ucl[r]-a0-qc*lo[i])/(sl+qc); if (x < 0) x = 0; if (x > h[i]) x = h[i];
        s += (h[i]-x)*ul[r]-h[i]*un;
    }
    return s;
}
static FILE *DF;
int main(int argc, char **argv) { DF = fopen("pol.bin", "wb");
    if (argc < 7) return 1;
    K = atoi(argv[1]); N = atoi(argv[2]); W = atof(argv[3]); rho = atof(argv[4]); int nsub = atoi(argv[5]), steps = atoi(argv[6]);
    if (W/rho < 2.0 || K > KM || N > NM-1) return 2;
    for (int n = 0; n < KM+NM+2; n++) { C[n][0] = 1; for (int j = 1; j < NM+2; j++) C[n][j] = n == 0 ? 0 : C[n-1][j-1]+C[n-1][j]; }
    for (int k = 0; k <= K; k++) g[k] = W*pow(rho, k-K);
    for (int k = 0; k <= K; k++) { lo[k] = k ? g[k-1] : 0.0; h[k] = g[k]-lo[k]; }
    for (int m = 0; m <= N; m++) { sz[m] = C[K+m][m]; off[m] = S; S += sz[m]; }
    fprintf(stderr, "states %ld, g0 = %.4f, final time %.3f\n", S, g[0], steps*log(rho));
    double *u = malloc(S*8), *f0 = malloc(S*8), *t = malloc(S*8), *a0 = malloc(S*8), *c0 = malloc(S*8), *X = malloc(S*8);
    double vmax = 1.0-1.0/rho, d = vmax/nsub, eta_tot = 0;
    D0 = pow(rho, steps)-1.0; setv(0, 0.0);
    { double *U = u; forall(^(int m, long i, const int *k, long at) { (void)i; U[at] = Yv(0, m, k); }); }
    for (int st = steps-1; st >= 0; st--) {
        double *U = t, *Un = u, *T = u;
        /* boundary: shift of the bins, and Poisson number of atoms entering the top bin; D0 = density at the start of step st+1 */
        double lam = D0*h[K]; double pj[NM+2], cum = 0, cumj = 0; double tl0a[NM+2], tl1a[NM+2]; const double *tl0 = tl0a, *tl1 = tl1a;
        pj[0] = exp(-lam); for (int j = 1; j <= N; j++) pj[j] = pj[j-1]*lam/j;
        for (int J = 0; J <= N; J++) { cum += pj[J]; cumj += J*pj[J]; tl0a[J] = fmax(0, 1-cum)+1e-15; tl1a[J] = fmax(0, lam-cumj)+1e-15*(1+lam); }
        const double *pjp = pj; setv(0, 0.0);
        forall(^(int m, long i, const int *k, long at) { (void)i; int kk[NM+1]; for (int j = 0; j < m; j++) kk[j] = k[j] ? k[j]-1 : 0;
            int c = best(0, m, kk); double s = 0, Y = Yb(0, c, m, kk); int J = N-m; for (int j = 0; j <= J; j++) { for (int q = 0; q < j; q++) kk[m+q] = K; s += pjp[j]*Un[off[m+j]+rank_(kk, m+j)]; }
            U[at] = s+tl0[J]*Y+tl1[J]*PB[0][c][K]+1e-13; });
        D0 = pow(rho, st)-1.0;
        for (int q = 0; q < nsub; q++) {
            double vh = vmax-q*d, vl = q == nsub-1 ? 0.0 : vh-d; double vm = 0.5*(vh+vl); setv(0, vh); setv(1, vl); setv(2, vm);
            forall(^(int m, long i, const int *k, long at) { (void)i; X[at] = U[at]+0.5*d*Fat(U, vh, 0, U, vh, 0, m, k, at); });   /* prediction at mid-substep, used only to choose the cuts */
            fwrite(X, 8, S, DF);
            forall(^(int m, long i, const int *k, long at) { (void)i; f0[at] = Fat(X, vm, 2, U, vh, 0, m, k, at); });
            forall(^(int m, long i, const int *k, long at) { (void)i; (void)m; (void)k; T[at] = U[at]+d*f0[at]; });
            /* w(r) = u + r f0 + r^2 a is a supersolution iff 2a >= F1 + r La for 0 <= r <= d, F1 = (F(vl,u+d f0)-f0)/d, L the linear part */
            forall(^(int m, long i, const int *k, long at) { (void)i; a0[at] = (Fat(X, vm, 2, T, vl, 1, m, k, at)-f0[at])/(2*d); });
            /* w(r) = u + r f0 + r^2 a0 + r^3 c with 2 a0 = F1 is a supersolution iff 3c >= L a0 + r L c on [0,d]:
               c = c0 + b + eta, c0 = L a0/3, b = (d/3)(L c0)^+, eta >= (d/3) W max b  (the row sums of L are <= 0) */
            forall(^(int m, long i, const int *k, long at) { (void)i; c0[at] = Lat(X, vm, 2, a0, m, k, at)/3; });
            __block double Mx = 0; dispatch_semaphore_t sem = dispatch_semaphore_create(1);
            for (int m = 0; m <= N; m++) { long nc = (sz[m]+CH-1)/CH;
                dispatch_apply((size_t)nc, dispatch_get_global_queue(QOS_CLASS_USER_INITIATED, 0), ^(size_t c) {
                    int k[NM+1]; long a = (long)c*CH, b = a+CH < sz[m] ? a+CH : sz[m]; unrank(a, m, k); double mx = 0;
                    for (long i = a; i < b; i++) { long at = off[m]+i; double x = d/3*Lat(X, vm, 2, c0, m, k, at); if (x < 0) x = 0; T[at] = x; if (x > mx) mx = x; if (i+1 < b) next(k, m); }
                    dispatch_semaphore_wait(sem, DISPATCH_TIME_FOREVER); if (mx > Mx) Mx = mx; dispatch_semaphore_signal(sem); }); }
            double eta = d/3*W*Mx*(1+1e-9)+1e-9; eta_tot += eta*d*d*d;
            unsigned char *sw = calloc(S, 1);
            forall(^(int m, long i, const int *k, long at) { (void)i; double x = U[at]+d*(f0[at]+d*(a0[at]+d*(c0[at]+T[at]+eta)))+1e-12, y = Yv(1, m, k); U[at] = x < y ? x : y; sw[at] = !(x < y); });
            fwrite(sw, 1, S, DF); free(sw);
        }
        u = U; t = T;
        if (st % 5 == 0) { fprintf(stderr, "start of step %d: time %.2f\n", st, st*log(rho)); }
    }
    fclose(DF); printf("K %d N %d W %g rho %g nsub %d steps %d :  V <= %.7f   (eta loss %.6f)\n", K, N, W, rho, nsub, steps, u[0], eta_tot);
    return 0;
}
