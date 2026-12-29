/* Simulation of the rule of up2 (policy file), without any formula for p_b, c_b, J_b: the exit rule is played out.
   sim_up2 LOSS K N W ratio nsub steps paths seed policy b1,b2,..   env FICT=1: fictitious model of the comparison lemma */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
static unsigned long long s0; static double rnd(void) { unsigned long long z = (s0 += 0x9e3779b97f4a7c15ULL); z = (z^(z>>30))*0xbf58476d1ce4e5b9ULL; z = (z^(z>>27))*0x94d049bb133111ebULL; z ^= z>>31; return ((z>>11)+0.5)/9007199254740992.0; }
static int poi(double l) { int n = 0; double s = -log(rnd()); while (s < l) { n++; s -= log(rnd()); } return n; }
static double p_(double b, double w) { return w <= b ? 1-w/(b+1) : pow(w/b, -b)/(b+1); }
static double c_(double b, double w) { double z = w/b; return w <= b ? b/2+1/(b*b-1)-w*w/(2*(b+2)) : b*pow(z, -b)*(1/(b+2)-1/b+z*b/(b*b-1)-log(z)/(b+1)); }
static int cmp(const void *x, const void *y) { double a = *(double *)x, b = *(double *)y; return (a > b)-(a < b); }
/* conditional mean of the exit loss given all true levels (a sorted), unseen atoms of density De above A */
static double exact(double b, int n, double *a, double q, double De, double A, double be, double ga) { qsort(a, n, 8, cmp); double B = b, L1 = b/2+1/(b*b-1), L2 = b*b/3+2*b/((b-1)*(b+2))+(6*b-4)/((b-2)*(b-1)*(b-1)*(b+1)), s = L2+(1+be)*L1+ga;
    double Z = A/B, l = log(Z), e1 = pow(Z, 1-B)/(B-1), e2 = pow(Z, 2-B)/(B-2), fp = B/(B+1)*e1, fm = 2*B*B/((B+1)*(B-1))*e2, fc = B*B*((1/(B+2)-1/B)*e1+B/(B*B-1)*e2-e1*(l+1/(B-1))/(B+1));
    s += De*((1+be)*fp+2*fc)+De*De*fm+2*De*fp*n; for (int i = 0; i < n; i++) { double w = q*a[i]; s += (1+be+2*i)*p_(b, w)+2*c_(b, w); } return s; }
static long C[80][20], off[20], S; static double g[70]; static int K;
static int bn(double w) { int k = 0; while (w > g[k]) k++; return k; }
int main(int c, char **v) { if (c < 12) return 1; int L = atoi(v[1]); K = atoi(v[2]); int N = atoi(v[3]); double W = atof(v[4]), r = atof(v[5]); int ns = atoi(v[6]), st = atoi(v[7]); long np = atol(v[8]); s0 = atoll(v[9])*7919ULL+13;
    double BB[16]; int nb = 0; for (char *t = strtok(v[11], ","); t; t = strtok(0, ",")) BB[nb++] = atof(t); int fict = !!getenv("FICT"); double be = L ? 3 : 2, ga = L ? 2 : 1;
    for (int k = 0; k <= K; k++) g[k] = W*pow(r, K-k);
    for (int a = 0; a < 80; a++) { C[a][0] = 1; for (int j = 1; j < 20; j++) C[a][j] = a ? C[a-1][j-1]+C[a-1][j] : 0; }
    for (int m = 0; m <= N; m++) { off[m] = S; S += C[K+m][m]; }
    long rec = S*(K+2)*8+S, stp = S+ns*rec; char *P = malloc(stp*st); FILE *f = fopen(v[10], "rb"); if (!f || fread(P, stp, st, f) != (size_t)st) return 2;
    double sum = 0, sq = 0, vm = 1-r, d = vm/ns; static double a[2000000];
    for (long p = 0; p < np; p++) { int na = 0, ex = -1; double val = -1, q = 1, De = 0;          /* a: levels in units of the step start, all generated atoms */
        for (int s = 0; s < st && val < 0 && ex < 0; s++) { double D = pow(r, -s)-1; char *Q = P+stp*(st-1-s);
            for (int u = 0; u < ns && val < 0 && ex < 0; u++) { double *X = (double *)(Q+S+rec*(ns-1-u)); char *sw = (char *)(X+S*(K+2)); double t = u*d, te = (u+1)*d;
                for (int first = 1; ; first = 0) { int k[64], m = 0; for (int i = 0; i < na; i++) if (a[i] <= W) { int e = m++, b = bn(a[i]); while (e && k[e-1] > b) { k[e] = k[e-1]; e--; } k[e] = b; }
                    if (m > N) abort(); long R = off[m]; for (int j = 0; j < m; j++) R += C[k[j]+j][j+1];
                    if (first && sw[R]) { ex = sw[R]-1; break; }
                    t -= log(rnd())/W; if (t > te) break; double y = W*rnd(); int i = bn(y); double lo = i ? g[i-1] : 0;
                    q = 1-t; if (y-lo < X[R*(K+2)+i]) { int j = 0; for (int z = 0; z < na; z++) j += a[z] < y; double x = j+q*y; val = x*x+q*y+be*x+ga; break; }
                    a[na++] = fict ? (i ? lo+(g[i]-lo)*rnd() : 0) : y; if (m == N) { ex = (int)X[R*(K+2)+K+1]; De = D+t; break; } }
                if (ex >= 0 && De == 0) { q = 1-u*d; De = D+u*d; } }
            if (val < 0 && ex < 0) { int k[64], m = 0; for (int i = 0; i < na; i++) { a[i] *= r; if (fict && a[i] <= g[0]) a[i] = 0; if (a[i] <= W*r) m++; }
                double D1 = pow(r, -(s+1))-1; for (int i = 0, e = 0; i < na; i++) if (a[i] <= W) { int b = bn(a[i]), w = e++; while (w && k[w-1] > b) { k[w] = k[w-1]; w--; } k[w] = b; }
                int j = poi(D1*W*(1-r)); long R = off[m]; for (int e = 0; e < m; e++) R += C[k[e]+e][e+1]; int cc = Q[R];       /* best exit of the state before the entries */
                for (int e = 0; e < j; e++) a[na++] = W*r+W*(1-r)*rnd();
                if (m+j > N) { ex = cc; q = 1; De = D1; } else if (s == st-1) { m += j; for (int e = m-j; e < m; e++) k[e] = K; R = off[m]; for (int e = 0; e < m; e++) R += C[k[e]+e][e+1]; ex = Q[R]; q = 1; De = D1; } } }
        if (val < 0 && !getenv("PLAY")) val = exact(BB[ex], na, a, q, De/q, q*W, be, ga);
        if (val < 0) { double b = BB[ex], s = -log(rnd())/b, y = b*rnd(), es = exp(-s); int j = 0; for (int z = 0; z < na; z++) j += q*a[z]*es < y;
            double l = y, M = y/es; if (M > b) l += M-b-b*(s-log(b/y)); if (M > q*W) l += De/q*(M-q*W); double x = j+l; val = x*x+l+be*x+ga; }
        sum += val; sq += val*val; }
    double me = sum/np; printf("%s: %.5f +- %.5f  (%ld paths)\n", fict ? "fictitious" : "real rule", me, sqrt((sq/np-me*me)/np), np); return 0; }
