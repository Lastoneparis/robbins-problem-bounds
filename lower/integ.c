/* integ.c -- adaptive upper sums over parameter cells.  integ TERM tol nwx [part nparts]
   TERM: R1 (case a, Q = Xi, eta < 5.7), Rc (case a, ramps, eta < 7.7), K1 (kept atom, margin kind, u < 5, t < 5.7), Kc (kept, guard kind, ramps, u < 7, t < 7.7) */
#define NOMAIN
#include "cell.c"
static double tol; static int nwx; static long ne; static double tot, totmid; static int prune;
static const double TH[] = {0, 0.35, 0.7, 1, 1.4, 2, 3, 4, 6, 8}; 
static double U(Cell *c, int full, double *best) {                    /* bound of the integrand; full: tries the two best exponents */
    ne++; if (c->kase == 0) return weight(c)*Qsup(c, 0, nwx);
    double p[10], W[10]; for (int i = 0; i < 10; i++) { c->th = TH[i]; W[i] = weight(c); p[i] = W[i] < 1e6 ? W[i]*Qsup(c, 1, 12) : 1e30; }
    double r = 1e30; for (int k = 0; k < (full ? 2 : 1); k++) { int b = 0; for (int i = 1; i < 10; i++) if (p[i] < p[b]) b = i; if (p[b] > 1e29) break; c->th = TH[b]; double q = W[b]*Qsup(c, 0, nwx); if (q < r) { r = q; *best = TH[b]; } p[b] = 1e30; }
    return r; }
static double vol(const Cell *c) { return c->kase == 0 ? c->db-c->da : (c->ub-c->ua)*(c->zb-c->za)*(c->db-c->da); }
static void rec(Cell c, int dep) {
    double b, v = vol(&c), u = U(&c, 0, &b)*v; if (u < tol*0.5 || dep > 40) { tot += u; totmid += u*0.5; return; }
    Cell m = c; m.ua = m.ub = 0.5*(c.ua+c.ub); m.za = m.zb = 0.5*(c.za+c.zb); m.da = m.db = 0.5*(c.da+c.db); if (c.kase == 0) m.ua = m.ub = 0;
    double um = U(&m, 0, &b)*v; if (u-um < tol) { u = fmin(u, U(&c, 1, &b)*v); tot += u; totmid += um; return; }
    int dim = 2; if (c.kase) { double g0 = 1e300; for (int i = 0; i < 3; i++) { Cell x = c; if (i == 0) { x.ua = m.ua; x.ub = m.ub; } if (i == 1) { x.za = m.za; x.zb = m.zb; } if (i == 2) { x.da = m.da; x.db = m.db; } double y = U(&x, 0, &b); if (y < g0) { g0 = y; dim = i; } } }
    Cell x = c, y = c; if (dim == 0) x.ub = y.ua = m.ua; if (dim == 1) x.zb = y.za = m.za; if (dim == 2) x.db = y.da = m.da; rec(x, dep+1); rec(y, dep+1); }
int main(int argc, char **v) { const char *t = v[1]; tol = atof(v[2]); nwx = atoi(v[3]); int part = argc > 4 ? atoi(v[4]) : 0, np = argc > 5 ? atoi(v[5]) : 1, i = 0;
    if (t[0] == 'R') { int rc = t[1] == 'c'; KIND = 2; TT = rc ? 7 : 5; double e1 = TT+0.7; int n = 64; for (int k = 0; k < n; k++) if (i++%np == part) { double a = k*TT/n, b = (k+1)*TT/n; Cell c = {0, 0, 0, 0, a, b, 0, 0, rc}; rec(c, 0); } if (part == 0) { Cell c = {0, 0, 0, 0, TT, e1, 0, 0, rc}; rec(c, 0); } }
    else { int rc = t[1] == 'c'; KIND = rc ? 1 : 2; TT = rc ? 7 : 5; double e1 = TT+0.7; double us = 0.25;
        for (double u = 0; u < TT-1e-9; u += us) for (int z = 0; z < 6; z++) { double za = z < 3 ? L1*z/3 : L1+(L2-L1)*(z-3)/3, zb = z < 3 ? L1*(z+1)/3 : L1+(L2-L1)*(z-2)/3;
            for (double d = 0; d < e1-u-1e-9; d += 0.5) if ((i++*7)%np == part) { Cell c = {u, u+us, za, zb, d, fmin(d+0.5, e1-u), z < 3 ? 1 : 2, 0, rc}; double s0 = tot; rec(c, 0); if (getenv("V")) printf("u %.2f z %.2f d %.2f : %.6g\n", u, za, d, tot-s0); } } }
    printf("%s part %d/%d upper %.7f  centres %.7f  evals %ld\n", t, part, np, tot, totmid, ne); return 0; }
