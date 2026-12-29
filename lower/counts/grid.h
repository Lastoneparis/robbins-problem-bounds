/* base cells shared by tree.c (choice of the refinement, doubles) and cert.cpp (certification) */
#define UP08 0.8                      /* 0.8 as a double is above 4/5 (checked in cert.cpp) */
#define DN08 0.79999999999999993
static const double ZG[] = {0, 0.265625, 0.53125, UP08, DN08, 1.03125, 1.265625, 1.5};
static double UPE(double T) { return T == 5 ? 5.7000000000000011 : 7.7000000000000011; }    /* above 5.7, 7.7 (checked) */
typedef struct { double ua, ub, za, zb, da, db; int kase; } Base;
static int nbase(int R) { return R ? 65 : -1; }
static int base(int kept, double TT, int i, Base *b) {              /* i-th base cell; returns 0 after the last one */
    double e1 = UPE(TT);
    if (!kept) { if (i > 64) return 0; Base c = {0, 0, 0, 0, i < 64 ? i*TT/64 : TT, i < 64 ? (i+1)*TT/64 : e1, 0}; *b = c; return 1; }
    int k = 0; for (double u = 0; u < TT; u += 0.25) for (int z = 0; z < 6; z++) for (double d = 0; d < e1-u; d += 0.5) if (k++ == i) {
        double r = e1-u; r += 4e-15; Base c = {u, u+0.25, ZG[z+(z >= 3)], ZG[z+1+(z >= 3)], d, d+0.5 < r ? d+0.5 : r, z < 3 ? 1 : 2}; *b = c; return 1; }
    (void)nbase; return 0; }
