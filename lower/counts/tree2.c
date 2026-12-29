/* tree2.c -- choice of the refinement (doubles).  tree2 K1|Kc tol nwx part nparts > file */
#include "band.c"
#include "grid.h"
static double tol, tot, pt; static int nwx; static long nl, nb;
static double vol(const Cell *c) { return (c->ub-c->ua)*(c->zb-c->za)*(c->db-c->da); }
static int md; static char LK[4200]; static double U(const Cell *c, int nw) { double a = U0(c, nw, 4), b = Uband(c, nw, 4, 0); md = b < a; if (md) snprintf(LK, sizeof LK, "L1 %d %d %s ", Lm3, Lmx, LS); else snprintf(LK, sizeof LK, "L0 %d ", LT); return b < a ? b : a; }
static char LK2[4200]; static void leaf(double u) { tot += u; nl++; nb += md; fputs(LK2, stdout); }
static void rec(Cell c, int dep) { double v = vol(&c), u = U(&c, nwx)*v; int m0 = md; char keepL[4200]; strcpy(keepL, LK); if (u < tol*0.7 || dep > 40) { strcpy(LK2, keepL); leaf(u); pt += u; return; }
    Cell m = c; m.ua = m.ub = 0.5*(c.ua+c.ub); m.za = m.zb = 0.5*(c.za+c.zb); m.da = m.db = 0.5*(c.da+c.db); double um = U(&m, 12)*v; if (u-um < tol) { md = m0; strcpy(LK2, keepL); leaf(u); pt += um; return; }
    int dim = 2; double g0 = 1e300; for (int i = 0; i < 3; i++) { Cell x = c; if (i == 0) { x.ua = m.ua; x.ub = m.ub; } if (i == 1) { x.za = m.za; x.zb = m.zb; } if (i == 2) { x.da = m.da; x.db = m.db; } double y = U(&x, 10); if (y < g0) { g0 = y; dim = i; } }
    printf("S%d ", dim); Cell x = c, y = c; if (dim == 0) x.ub = y.ua = m.ua; if (dim == 1) x.zb = y.za = m.za; if (dim == 2) x.db = y.da = m.da; rec(x, dep+1); rec(y, dep+1); }
int main(int argc, char **v) { const char *t = v[1]; tol = atof(v[2]); nwx = atoi(v[3]); int part = atoi(v[4]), np = atoi(v[5]), rc = t[1] == 'c'; KIND = rc ? 1 : 2; TT = rc ? 7 : 5; Base b; double by[4] = {0};
    for (int i = 0; base(1, TT, i, &b); i++) if ((i*7)%np == part) { Cell c = {b.ua, b.ub, b.za, b.zb, b.da, b.db, b.kase, 0, rc}; printf("C %d ", i); double t0 = tot; rec(c, 0); by[b.ua < 1 ? 0 : b.ua < 2 ? 1 : b.ua < 3 ? 2 : 3] += tot-t0; printf("\n"); fflush(stdout); }
    fprintf(stderr, "%s %d/%d upper %.7f (centre values %.7f) leaves %ld (bands %ld)  by u: %.6f %.6f %.6f %.6f\n", t, part, np, tot, pt, nl, nb, by[0], by[1], by[2], by[3]); return 0; }
