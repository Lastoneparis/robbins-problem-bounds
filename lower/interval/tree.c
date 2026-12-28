/* tree.c -- chooses the refinement of the cells and the exponents (ordinary doubles; nothing here needs to be right).
   tree TERM tol nwx part nparts > file.  Prints "C i" for each base cell, then S<dim> for a split and L<k> for a leaf with exponent TH[k]. */
#define NOMAIN
#include "cell_d.c"
#include "grid.h"
static const double TH[] = {0, 0.35, 0.7, 1, 1.4, 2, 3, 4, 6, 8}; static double tol, tot; static int nwx, bk; static long nl;
static double cu[10][2]; static double cz[10] = {-1,-1,-1,-1,-1,-1,-1,-1,-1,-1};
static double U(Cell *c, int full) { if (c->kase == 0) { bk = 0; return weight(c)*Qsup(c, 0, nwx); }
    double p[10], W[10]; for (int i = 0; i < 10; i++) { c->th = TH[i]; W[i] = weight(c); p[i] = W[i] < 1e6 ? W[i]*Qsup(c, 1, 12) : 1e30; }
    double r = 1e30; for (int k = 0; k < (full ? 2 : 1); k++) { int b = 0; for (int i = 1; i < 10; i++) if (p[i] < p[b]) b = i; if (p[b] > 1e29) break; c->th = TH[b]; double q = W[b]*Qsup(c, 0, nwx); if (q < r) { r = q; bk = b; } p[b] = 1e30; } return r; }
static double vol(const Cell *c) { return c->kase == 0 ? c->db-c->da : (c->ub-c->ua)*(c->zb-c->za)*(c->db-c->da); }
static void rec(Cell c, int dep) { double v = vol(&c), u = U(&c, 0)*v; int b0 = bk; if (u < tol*0.5 || dep > 40) { tot += u; nl++; printf("L%d ", b0); return; }
    Cell m = c; m.ua = m.ub = 0.5*(c.ua+c.ub); m.za = m.zb = 0.5*(c.za+c.zb); m.da = m.db = 0.5*(c.da+c.db); if (c.kase == 0) m.ua = m.ub = 0;
    double um = U(&m, 0)*v; if (u-um < tol) { double u2 = U(&c, 1)*v; if (u2 < u) { u = u2; b0 = bk; } tot += u; nl++; printf("L%d ", b0); return; }
    int dim = 2; if (c.kase) { double g0 = 1e300; for (int i = 0; i < 3; i++) { Cell x = c; if (i == 0) { x.ua = m.ua; x.ub = m.ub; } if (i == 1) { x.za = m.za; x.zb = m.zb; } if (i == 2) { x.da = m.da; x.db = m.db; } double y = U(&x, 0); if (y < g0) { g0 = y; dim = i; } } }
    printf("S%d ", dim); Cell x = c, y = c; if (dim == 0) x.ub = y.ua = m.ua; if (dim == 1) x.zb = y.za = m.za; if (dim == 2) x.db = y.da = m.da; rec(x, dep+1); rec(y, dep+1); }
int main(int argc, char **v) { (void)argc; (void)cu; (void)cz; const char *t = v[1]; tol = atof(v[2]); nwx = atoi(v[3]); int part = atoi(v[4]), np = atoi(v[5]), rc = t[1] == 'c', kept = t[0] == 'K'; KIND = kept && rc ? 1 : 2; TT = rc ? 7 : 5; Base b;
    for (int i = 0; base(kept, TT, i, &b); i++) if ((i*7)%np == part) { Cell c = {b.ua, b.ub, b.za, b.zb, b.da, b.db, b.kase, 0, rc}; printf("C %d ", i); rec(c, 0); printf("\n"); fflush(stdout); }
    fprintf(stderr, "%s part %d/%d double upper %.7f leaves %ld\n", t, part, np, tot, nl); return 0; }
