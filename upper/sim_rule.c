/* Independent check: simulates the REAL rule (true positions, true ranks) whose cuts are in pol.bin.  sim_rule K N W rho nsub steps paths seed
   Works in original coordinates: time t in [0,1), atoms (t,x) unit rate; only atoms with x(1-t) <= W are generated when needed. */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
static unsigned long long s0; static double rnd(void) { unsigned long long z = (s0 += 0x9e3779b97f4a7c15ULL); z = (z^(z>>30))*0xbf58476d1ce4e5b9ULL; z = (z^(z>>27))*0x94d049bb133111ebULL; z ^= z>>31; return ((z>>11)+0.5)/9007199254740992.0; }
static const double BB[11] = {2.0,1.6,1.7,1.8,1.9,2.1,2.2,2.3,2.45,2.6,2.8};
static int K, N; static double W, rho, g[200]; static long bin[260][40], off[40], S;
static double pb(double b, double w) { return w <= b ? 1-w/(b+1) : pow(w/b, -b)/(b+1); }
static int bn(double w) { int k = 0; while (w > g[k]) k++; return k; }
static int poi(double l) { int n = 0; double s = -log(rnd()); while (s < l) { n++; s -= log(rnd()); } return n; }
/* best chi_b given the bins: numerical mean of p_b over the bins (midpoint rule), unseen part numerically closed */
static int bestb(int m, const int *k, double D, double q) { int r = 0; double best = 1e18; for (int c = 0; c < 11; c++) { double b = BB[c]; if (q*W < b) continue; double s = 1+b/2+1/(b*b-1)+D/q*b/(b*b-1)*pow(q*W/b, 1-b);
    for (int j = 0; j < m; j++) if (!k[j]) s += 1; else { double a = g[k[j]-1], h = g[k[j]]-a, t = 0; for (int i = 0; i < 8; i++) t += pb(b, q*(a+h*(i+.5)/8)); s += t/8; } if (s < best) { best = s; r = c; } } return r; }
int main(int c, char **v) { (void)c; K = atoi(v[1]); N = atoi(v[2]); W = atof(v[3]); rho = atof(v[4]); int ns = atoi(v[5]), st = atoi(v[6]); long n = atol(v[7]); int fict = !!getenv("FICT"); s0 = atoll(v[8])*7919ULL+13;
    for (int k = 0; k <= K; k++) g[k] = W*pow(rho, k-K);
    for (int a = 0; a < 260; a++) { bin[a][0] = 1; for (int j = 1; j < 40; j++) bin[a][j] = a ? bin[a-1][j-1]+bin[a-1][j] : 0; }
    for (int m = 0; m <= N; m++) { off[m] = S; S += bin[K+m][m]; }
    long rec = S*9; char *P = malloc(rec*ns*st); FILE *f = fopen("pol.bin", "rb"); if (fread(P, rec, ns*st, f) != (size_t)(ns*st)) return 1;
    double sum = 0, sq = 0, d = (1-1/rho)/ns; long sw = 0;
    for (long p = 0; p < n; p++) {
        double a[4000]; int na = 0; double val = -1; int commit = 0;           /* a: all atoms generated so far, levels in units of the current step start */
        for (int s = 0; s < st && val < 0 && !commit; s++) { double D = pow(rho, s)-1;
            for (int u = 0; u < ns && val < 0 && !commit; u++) { char *R = P+rec*((long)(st-1-s)*ns+(ns-1-u)); double *X = (double *)R; unsigned char *w = (unsigned char *)(R+S*8);
                double t = 0, vl = u*d, vm = vl+d/2;
                #define ST int k[40], m = 0; for (int i = 0; i < na; i++) if (a[i] <= W) { if (m < 39) k[m] = bn(a[i]); m++; } for (int i = 1; i < m; i++) for (int j = i; j && k[j-1] > k[j]; j--) { int z = k[j]; k[j] = k[j-1]; k[j-1] = z; }
                { ST; if (m > N) commit = 1; else { long r = off[m]; for (int j = 0; j < m; j++) r += bin[k[j]+j][j+1]; if (w[r]) commit = 1; } if (commit) { double q = 1-vl; int b = bestb(m, k, D+vl, q); double Y = 1+BB[b]/2+1/(BB[b]*BB[b]-1)+(D+vl)/q*BB[b]/(BB[b]*BB[b]-1)*pow(q*W/BB[b], 1-BB[b]); for (int i = 0; i < na; i++) if (a[i] <= W) Y += pb(BB[b], q*a[i]); val = Y; break; } }
                while (val < 0) { t -= log(rnd())/W; if (t > d) break; double y = W*rnd(), q = 1-(vl+t); int i = bn(y); ST; double cont, qc = 1-vm; int nb = 0, ni = 0; for (int j = 0; j < m; j++) { nb += k[j] < i; ni += k[j] == i; }
                    if (m == N) { int b = bestb(m, k, D+vm, qc); double B = BB[b]; cont = 1+B/2+1/(B*B-1)+(D+vm)/qc*B/(B*B-1)*pow(qc*W/B, 1-B); k[m] = i; for (int j = 0; j <= m; j++) if (!k[j]) cont += 1; else { double l = g[k[j]-1], h = g[k[j]]-l, z = 0; for (int e = 0; e < 8; e++) z += pb(B, qc*(l+h*(e+.5)/8)); cont += z/8; } }
                    else { int e = m; while (e && k[e-1] > i) { k[e] = k[e-1]; e--; } k[e] = i; long r = off[m+1]; for (int j = 0; j <= m; j++) r += bin[k[j]+j][j+1]; cont = X[r]; }
                    double lo = i ? g[i-1] : 0, h = g[i]-lo, cut = i ? (cont-1-nb-qc*lo)/(ni/h+qc) : (cont-1-ni)/qc;
                    int rk = 1; for (int j = 0; j < na; j++) rk += a[j] < y;
                    if (y-lo < cut) { val = rk+q*y; break; }                     /* mean of the future atoms below: q y */
                    a[na++] = fict ? (i ? lo+h*rnd() : 0.0) : y;
                    if (m == N) { int b = bestb(N, k, D+vm, qc); { int kk[40]; int mm = 0; for (int j = 0; j < na-1; j++) if (a[j] <= W) kk[mm++] = bn(a[j]); b = bestb(mm, kk, D+vm, qc); } double B = BB[b], Y = 1+B/2+1/(B*B-1)+(D+vl+t)/q*B/(B*B-1)*pow(q*W/B, 1-B); for (int j = 0; j < na; j++) if (a[j] <= W) Y += pb(B, q*a[j]); val = Y; commit = 1; break; } } }
            if (val < 0) { for (int i = 0; i < na; i++) { a[i] /= rho; if (fict && a[i] <= g[0]) a[i] = 0; }          /* next step; atoms (W/rho.., W) that were unseen become seen */
                double D1 = pow(rho, s+1)-1, l0 = W/rho; int j = poi(D1*(W-l0)); while (j--) a[na++] = l0+(W-l0)*rnd(); } }
        if (val < 0) { ST; int kk[40]; int mm = m < 39 ? m : 39; memcpy(kk, k, sizeof kk); double D = pow(rho, st)-1; int b = bestb(mm, kk, D, 1); double B = BB[b]; val = 1+B/2+1/(B*B-1)+D*B/(B*B-1)*pow(W/B, 1-B); for (int i = 0; i < na; i++) if (a[i] <= W) val += pb(B, a[i]); }
        sw += commit; sum += val; sq += val*val; }
    double me = sum/n; printf("%.8f %.8f %ld commit %.4f\n", me, sqrt((sq/n-me*me)/n), n, (double)sw/n); return 0; }
