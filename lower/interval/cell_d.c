/* cell.c -- upper bounds, uniform on parameter cells, for the terms of the "two brackets" theorem (Gnedin-Carreira, ap-T:brackets).
   Key fact: for Poisson sums, enlarging the jump measure increases the COMPENSATED sum in convex order, and so does a mean-preserving
   spread of the jumps.  Hence on a cell E(Z_p)^+ <= E( m_sup + S - ES )^+, E(Z_p)^- <= E( m_inf + S - ES )^-, S with the sup measure.
   No quadrature: every y-, w-integral is an upper (or lower) sum.  Floating point, not interval arithmetic. */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <complex.h>
typedef double complex cd;
#define YM 6000
#define NW 4000
static const double L1 = 0.8, L2 = 1.5, YMAX = 300.0, CAP = 0.3;
static double LL = 2.2202; static int KIND; static double TT;        /* kind 1 guard, 2 margin; TT: level L2 before, L1 after */
static double g(double y) { return y <= 2 ? 1-y/3 : 4/(3*y*y); }
static double psi(double y) { return KIND == 1 ? exp(-y) : g(y); }
static double rfun(double z) { return KIND == 1 ? LL+exp(-z)-1-z : 7.0/3-4*z/3-CAP; }
static int Nf; static cd *tw; static int *rv;
static void fsetup(int N) { if (N == Nf) return; free(tw); free(rv); Nf = N; tw = malloc(sizeof(cd)*N/2); rv = malloc(sizeof(int)*N); for (int i = 0; i < N/2; i++) tw[i] = cexp(-2*M_PI*I*i/N); int b = 0; while ((1<<b) < N) b++; for (int i = 0; i < N; i++) { int r = 0; for (int j = 0; j < b; j++) if (i>>j&1) r |= 1<<(b-1-j); rv[i] = r; } }
static void fft(cd *a) { int N = Nf; for (int i = 0; i < N; i++) if (rv[i] > i) { cd t = a[i]; a[i] = a[rv[i]]; a[rv[i]] = t; }
    for (int l = 2; l <= N; l <<= 1) { int h = l/2, st = N/l; for (int i = 0; i < N; i += l) for (int j = 0; j < h; j++) { double *u = (double *)&a[i+j], *v = (double *)&a[i+j+h], *w = (double *)&tw[j*st]; double x = v[0]*w[0]-v[1]*w[1], y = v[0]*w[1]+v[1]*w[0]; v[0] = u[0]-x; v[1] = u[1]-y; u[0] += x; u[1] += y; } } }
typedef struct { double ua, ub, za, zb, da, db; int kase; double th; int ramp; } Cell;      /* kase 0: no kept atom (u = 0, d = time), 1 low, 2 mid */
static double lev_hi(const Cell *c) { return c->kase == 1 ? L1 : (c->ua+c->da >= TT && c->ua >= TT ? L1 : L2); }
static double lev_lo(const Cell *c) { return c->kase == 1 ? L1 : (c->ub+c->db <= TT ? L2 : L1); }
/* missing density at y' : D(u,d) with levels l1 before u, l after */
static double Dm(const Cell *c, double u, double d, double l, double y) { double ed = exp(d); if (c->kase == 2 && y*ed < L1) return fmin(exp(u+d), L1/y)-1; return fmax(0, fmin(ed, l/y)-1); }
static double Ainf(const Cell *c) { double r = 1e9; for (int i = 0; i < 2; i++) { double u = i ? c->ub : c->ua, d = c->da, a; if (c->kase == 1) a = L1*d; else { double m = fmin(d, fmax(0, TT-u)); a = (c->kase == 2 ? L1*u : 0)+L1*d+(L2-L1)*m; } r = fmin(r, a); } return r; }
/* sup of c_theta over the cell: monotone in zeta, maximal at an end in u */
static double csup(const Cell *c) {
    double th = c->th, z = c->zb; if (th == 0) return 0;
    double up = 0, dn = 0; int n = 1500; double h = z/n; for (int i = 0; i < n; i++) up += h*expm1(th*(1-psi((i+1)*h)));
    double y = z; while (y < 400) { double y2 = y+0.004*(y+0.3); dn += (y2-y)*-expm1(-th*psi(y2)); y = y2; }
    double best = -1e18;
    for (int e = 0; e < 2; e++) { double u = e ? c->ub : c->ua, v = expm1(u)*(up-dn);
        if (c->kase == 2) { double lo = L1*exp(-u), s = lo*0; { int k = 200; double hh = lo/k; for (int i = 0; i < k; i++) s += hh*expm1(th*(1-psi(i*hh)))*expm1(u); k = 400; hh = (L1-lo)/k; for (int i = 0; i < k; i++) { double a = lo+i*hh; s += hh*expm1(th*(1-psi(a)))*(L1/(a+hh)-1); } } v -= s; }
        if (v > best) best = v; }
    return best; }
static int cmp(const void *a, const void *b) { double x = *(double *)a-*(double *)b; return (x > 0)-(x < 0); }
static double weight(const Cell *c) { if (c->kase == 0) return exp(-Ainf(c)); return exp(-Ainf(c)-c->th*rfun(c->zb)+csup(c)); }
/* upper bound of the mean of Q over the cell; fast = 1: moment bound (choice of theta only) */
static double Qsup(const Cell *c, int fast, int nwx) {
    static double y[YM], w[NW], sd[YM], Df[YM][4], P1[YM], P0[YM], M1[YM], M0[YM], yt[YM]; static double T1s[YM], T0s[YM], TUs[YM], T1i[YM], T0i[YM], TUi[YM];
    double ed0 = exp(c->da), ed1 = exp(c->db), l0 = expm1(c->ua+c->da), l1 = expm1(c->ub+c->db), th = c->th, lm = 0.5*(l0+l1);
    int K = c->kase; double lhi = lev_hi(c), llo = lev_lo(c);
    double sg = sqrt(0.6*lm*exp(K ? 0.5*th*0 : 0)+0.1), un = (sg+0.35)/(1+lm);
    /* w nodes */
    int nw = 0, n2; w[nw++] = 0; { double lowx = 2-9*un; if (lowx > 0.1) { for (int i = 1; i < 6; i++) if (lowx*i/6 > 0) w[nw++] = lowx*i/6; w[nw++] = lowx; } else lowx = 0; int m = nwx; for (int i = 1; i < m; i++) { double x = (double)i/m; w[nw++] = 2-(2-lowx)*pow(1-x, 1.6); } } n2 = nw; w[nw++] = 2;
    { double W = 2+14*un+2*(K > 0)/(1+lm)+0.2/(1+lm); int m = nwx; for (int i = 1; i <= m; i++) w[nw++] = 2+(W-2)*pow((double)i/m, 1.6); }
    /* y' grid */
    int ny = 0; y[ny++] = 0; for (double a = 0.002; a < 0.2; a *= 1.15) y[ny++] = a; for (double a = 0.2; a < 4; a += 0.02) y[ny++] = a; for (double a = 4; a < YMAX; a *= 1.03) y[ny++] = a; y[ny++] = YMAX; for (int i = 1; i < nw; i++) y[ny++] = w[i];
    qsort(y, ny, 8, cmp); { int j = 0; for (int i = 1; i < ny; i++) if (y[i] > y[j]) y[++j] = y[i]; ny = j+1; } int nc = ny-1;
    /* sup density and missing density per y' cell */
    for (int i = 0; i < nc; i++) { double a = y[i], b = y[i+1], s = fmax(0, ed1-fmax(1, llo/b)), T = 1;
        if (K) { double Y0 = a*ed0, Y1 = b*ed1; T = Y0 < c->zb ? exp(th*(1-psi(fmin(Y1, c->zb)))) : exp(-th*psi(Y1)); double o = K == 1 ? exp(c->ub+c->db)-ed1 : fmax(0, exp(c->ub+c->db)-fmax(ed1, L1/b)); s += T*o; }
        sd[i] = s*(b-a);
        double am = a > 0 ? a : 1e-300, dh = Dm(c, c->ub, c->db, lhi, am), dl = Dm(c, c->ua, c->da, llo, b), dd = b-a;
        Df[i][0] = dd*dh*(1-g(b)); Df[i][1] = dd*dl*g(b); Df[i][2] = dd*dl*(1-g(a)); Df[i][3] = dd*dh*g(a); }
    /* prefix: P1 = sup Def part below w, P0 = lower g part above w, etc. */
    double t0 = 0, t3 = 0; for (int i = 0; i < nc; i++) { t0 += Df[i][1]; t3 += Df[i][3]; }
    { double a = 0, b = 0, d = 0, e = 0; for (int i = 0; i <= nc; i++) { P1[i] = a-(t0-b); M1[i] = d-(t3-e); if (i < nc) { a += Df[i][0]; b += Df[i][1]; d += Df[i][2]; e += Df[i][3]; } } } (void)P0; (void)M0;     /* P1: sup of Def(w = y[i]); M1: inf */
    /* tilt integral on the time-u scale */
    int nt = 0; double smin = 1/ed1, smax = 1/ed0; static double p1s[YM], p0s[YM], pUs[YM], p1i[YM], p0i[YM], pUi[YM];
    if (K && th > 0) { for (double a = 0; a < 3; a += 0.01) yt[nt++] = a; for (double a = 3; a < YMAX; a *= 1.015) yt[nt++] = a; yt[nt++] = YMAX; yt[nt++] = c->za; yt[nt++] = c->zb; qsort(yt, nt, 8, cmp); { int j = 0; for (int i = 1; i < nt; i++) if (yt[i] > yt[j]) yt[++j] = yt[i]; nt = j+1; }
        for (int i = 0; i < nt-1; i++) { double a = yt[i], b = yt[i+1], dd = b-a, th1, th0, m1, m0;
            th1 = a < c->zb ? expm1(th*(1-psi(b))) : expm1(-th*psi(b)); th0 = b <= c->za ? expm1(th*(1-psi(a))) : expm1(-th*psi(a));
            m1 = K == 1 ? expm1(c->ub) : fmax(0, exp(c->ub)-fmax(1, L1/b)); m0 = K == 1 ? expm1(c->ua) : fmax(0, exp(c->ua)-fmax(1, a > 0 ? L1/a : 1e300));
            double g1 = g(smin*a), g0 = g(smax*b), P[4] = {th1*m1, th1*m0, th0*m1, th0*m0}, hi = -1e300, lo = 1e300; for (int q = 0; q < 4; q++) { hi = fmax(hi, P[q]); lo = fmin(lo, P[q]); }
            #define MX(A,B) fmax(fmax(hi*(A), hi*(B)), fmax(lo*(A), lo*(B)))
            #define MN(A,B) fmin(fmin(hi*(A), hi*(B)), fmin(lo*(A), lo*(B)))
            T1s[i] = dd*MX(1-g1, 1-g0); T1i[i] = dd*MN(1-g1, 1-g0); T0s[i] = dd*MX(-g1, -g0); T0i[i] = dd*MN(-g1, -g0); TUs[i] = fmax(T1s[i], T0s[i]); TUi[i] = fmin(T1i[i], T0i[i]); }
        p1s[0] = p0s[0] = pUs[0] = p1i[0] = p0i[0] = pUi[0] = 0; for (int i = 0; i < nt-1; i++) { p1s[i+1] = p1s[i]+T1s[i]; p0s[i+1] = p0s[i]+T0s[i]; pUs[i+1] = pUs[i]+TUs[i]; p1i[i+1] = p1i[i]+T1i[i]; p0i[i+1] = p0i[i]+T0i[i]; pUi[i+1] = pUi[i]+TUi[i]; } }
    /* ramps */
    double r1 = fmax(CAP, lm+4.0/3), r2 = fmax(CAP, lm+1), H1 = 2*sqrt(CAP*r1), H2 = 2*sqrt(CAP*r2);
    /* lattice */
    double dl = lm < 60 ? 1.0/32 : lm < 400 ? 1.0/16 : 1.0/8; int q1 = (int)(1/dl+0.5);
    double var = 0, tail = l1*4/(3*YMAX)/dl;
    int N = 0; static double *hb, *ha; static cd *buf; static int cap;
    double vb = 0; for (int i = 0; i < nc; i++) vb += sd[i]*(y[i] < 2 ? fmax(1-g(y[i+1]), g(y[i]))*fmax(1-g(y[i+1]), g(y[i])) : g(y[i])*g(y[i])); var = vb+l1*0.05;
    double half = 10*sqrt(var)+6; N = 64; while (N < 2*half/dl) N <<= 1;
    if (N > cap) { cap = N; free(hb); free(ha); free(buf); hb = malloc(8*N); ha = malloc(8*N); buf = malloc(sizeof(cd)*N); }
    fsetup(N); memset(hb, 0, 8*(q1+2)); memset(ha, 0, 8*(q1+2));     /* ha[k], hb[k]: masses of jumps -k dl (above w), resp. 1 - k dl (below w) */
    static int kk[YM][4]; static double mk[YM][4];
    for (int i = 0; i < nc; i++) { double g0 = g(y[i]), g1 = g(y[i+1]), gm = g(0.5*(y[i]+y[i+1])), hi = 0.5*sd[i], lo = g0 > g1 ? sd[i]*(1-(gm-g1)/(g0-g1))*(1+1e-9) : 0.5*sd[i]; double x = g0/dl; int k = (int)x; kk[i][0] = k; kk[i][1] = k+1; mk[i][0] = hi*(1-(x-k)); mk[i][1] = hi*(x-k); x = g1/dl; k = (int)x; kk[i][2] = k; kk[i][3] = k+1; mk[i][2] = lo*(1-(x-k)); mk[i][3] = lo*(x-k);
        for (int q = 0; q < 4; q++) ha[kk[i][q]] += mk[i][q]; }
    ha[1] += tail;
    double z0 = c->za/ed1, z1 = c->zb/ed0, tot = 0; int yi = 0;
    static double Ep[NW], Em[NW]; double tail2 = 0; (void)Ep; (void)Em;
    for (int j = 0; j < nw; j++) {
        while (y[yi] < w[j]) { for (int q = 0; q < 4; q++) { ha[kk[yi][q]] -= mk[yi][q]; hb[kk[yi][q]] += mk[yi][q]; } yi++; }
        double W = w[j], base = W-4.0/3-g(W), mu_s, mu_i, ts = 0, ti = 0;
        if (K) { mu_s = base+(z0 < W ? 1 : 0)-g(z1); mu_i = base+(z1 < W ? 1 : 0)-g(z0); } else mu_s = mu_i = base;
        mu_s += (W > 2 ? l1 : l0)*(W-2)-M1[yi]; mu_i += (W > 2 ? l0 : l1)*(W-2)-P1[yi];
        if (K && th > 0) { int a = 0, b = nt-1; { int lo = 0, hi = nt-1; double X = W/smax; while (lo < hi) { int m = (lo+hi+1)/2; if (yt[m] <= X) lo = m; else hi = m-1; } a = lo; lo = a; hi = nt-1; X = W/smin; while (lo < hi) { int m = (lo+hi)/2; if (yt[m] >= X) hi = m; else lo = m+1; } b = lo; }
            double tt = expm1(c->ub)*th*16.0/27/(YMAX*YMAX*YMAX)/(smin*smin); ts = p1s[a]+pUs[b]-pUs[a]+p0s[nt-1]-p0s[b]+tt; ti = p1i[a]+pUi[b]-pUi[a]+p0i[nt-1]-p0i[b]; mu_s += ts; mu_i += ti; }
        /* sides used: + needs value at right end b of a w-cell (j <= n2), - at the left end (j >= n2) */
        double rp = 0; int side = j <= n2 ? 0 : 1; 
        for (int pass = 0; pass < (j == n2 ? 2 : 1); pass++) { if (pass) side = 1; if (side == 0 && j == 0) continue;
            double sh = 0, m, len; if (side == 0) { len = W-w[j-1]; if (c->ramp) { rp = fmax(0, H1-r1*(2-w[j-1])); sh = CAP-rp; } m = mu_s+sh; } else { len = j < nw-1 ? w[j+1]-W : 0; if (c->ramp) { rp = j < nw-1 ? fmax(0, H2-r2*(w[j+1]-2)) : 0; sh = CAP+rp; } m = mu_i+sh; }
            double val;
            if (fast) { double v = 0.45*lm+0.05; val = side == 0 ? 0.5*(m+sqrt(m*m+v)) : 0.5*(-m+sqrt(m*m+v)); if (fabs(m) > 2.5*sqrt(v) && ((side == 0) == (m < 0))) val *= exp(-m*m/(2*v)+3); }
            else { memset(buf, 0, sizeof(cd)*N); double M = 0, S1 = 0; for (int k = 0; k <= q1+1; k++) { double a = ha[k] > 0 ? ha[k] : 0, b = hb[k] > 0 ? hb[k] : 0; if (k) { buf[N-k] += a; M += a; S1 -= a*k; } if (q1-k) { buf[(q1-k+N)%N] += b; M += b; S1 += b*(q1-k); } }
                fft(buf); for (int k = 0; k < N; k++) { double re = creal(buf[k])-M, im = cimag(buf[k]); double e = exp(re); buf[k] = e*cos(im)-I*e*sin(im); }   /* conj: inverse by forward fft */
                fft(buf); double ep = 0, e2 = 0; int k0 = (int)floor(S1)-N/2; for (int k = 0; k < N; k++) { int kx = k0+k; double p = creal(buf[((kx%N)+N)%N])/N, x = m+dl*(kx-S1); if (p < 0) p = 0; if (x > 0) ep += p*x; else e2 += p*x*x; }
                val = (side == 0 ? ep : ep-m+1e-12*(1+fabs(m)))+1e-11; if (val < 0) val = 0; if (j == nw-1) tail2 = 0.5*e2+1e-11; }
            tot += len*val; }
    }
    return tot+tail2; }
#ifndef NOMAIN
int main(int argc, char **v) {       /* cell KIND TT kase th ramp ua ub za zb da db nwx */
    if (argc < 13) return 1; KIND = atoi(v[1]); TT = atof(v[2]); Cell c = {atof(v[6]), atof(v[7]), atof(v[8]), atof(v[9]), atof(v[10]), atof(v[11]), atoi(v[3]), atof(v[4]), atoi(v[5])};
    double q = Qsup(&c, 0, atoi(v[12])), W = weight(&c); printf("Q %.6f fast %.6f weight %.6g product %.6g\n", q, Qsup(&c, 1, 40), W, q*W); return 0; }
#endif
