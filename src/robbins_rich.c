/* robbins_pdb.c -- paired lower and upper scores for Robbins' problem of optimal stopping
   (minimise the expected rank, full information) in the planar Poisson model; version with bounded scores.

   Coordinates.  Log-time tau = -log(1-t); an atom with score x has level w = x e^{-tau} at log-time tau.
   New atoms arrive at unit rate per unit (tau, level).  Atoms with level <= L are "near": only they are used.
   p(w) = 1 - w/3 (w <= 2), 4/(3 w^2) (w > 2).  Y = 7/3 + sum_near p(w_j) + 4 D/(3L), D = e^tau - 1, is the expected
   final rank if one switches at tau to the rule chi "take the first atom of level <= 2".

   The shift c and the offset delta may depend on the state at the start of each inter-event interval:
       c = c0 + c1 * xi, delta = delta0 + d1 * xi (both capped by cmax), xi = a gain-rate proxy (see refresh()).

   Martingale.  M = sum over near arrivals of g(z) - integral of gamma, gamma = int_0^L g dz, where for an arrival
   of level z:   g = 1 + N~(z) + z - Y + c     if z < thr     (N~ = number of the k tracked atoms below z)
                 g = p(z)                       if thr <= z <= L.
   thr is a predictable threshold, re-set at every event, in one of four modes:
     PIN  thr(u) = r0 e^{-u}                       (follows one atom)
     TRK  thr(u) = (3/4)(Y(u) - k - delta)         (exact root of 1 + k + z - Y - p(z) = -delta, z <= 2)
     DRF  thr(u) = r0 + v u                        (root above level 2, followed to first order)
     FRZ  thr(u) = r0                              (fixed level; degenerate cases)
   In each mode the integral of gamma over an inter-event interval is evaluated in closed form.

   Scores (one pair per path; path number i of a run uses its own random stream derived from (seed, i)).
     S+ = Z - M at the first arrival below thr (Z = 1 + N + z, expected final rank), or Y - M at a forced stop.
          E[S+] is the expected rank of the rule "take the first arrival below thr; at a forced stop switch to chi".
     S- = min( all candidates Z_i - M up to T*, Lambda - M at T* ), T* a bounded stopping time,
          Lambda a lower bound of the optimal continuation value (frozen-rank relaxation).  E[S-] <= V.

   Bounded scores (mcap = C > 0, psicap = B > 0; they need eta = 0, mus = 1, cmax <= 0.5, epsr <= 0.005).
     Psi = Y - M.  The path is stopped ("forced stop": terminal bound for S-, switch to chi for S+ if nothing was
     taken) at the first event time at which  tau = tmax,  or  M >= C,  or  (nothing taken yet and Psi >= B).
     Two guards shorten an inter-event interval, when needed, so that between events M rises by at most C + 1 - M
     and (before the rule has taken an atom) Psi rises by at most B + 1 - Psi (the 1 is the key gslack); they use
        -gamma <= thr (Y - 1 - c)^+     and     gamma <= thr^2/2 + k thr + 2,     Y nondecreasing between events.
     Jumps of M are at most 1.5.  Hence, for the ideal algorithm,  S- >= -(C + 1.5)  and  S+ <= B + 1.0034.
     The program counts every departure from what the proof uses (field nviol; it must be 0).

   Betting sums (lamlo, m0lo, lamup, m0up): per batch, sum log(1 + lamlo (S- - m0lo)), sum 1/(1 + lamlo (S- - m0lo)),
   sum log(1 - lamup (S+ - m0up)), sum 1/(1 - lamup (S+ - m0up)); the confidence bounds are computed from them.

   Usage: robbins_pdb key=value ...
          keys: seed first n bsize L cap c delta c1 d1 cmax eta mus tmax dgrid epsr thetaf extratio epsbin nostop
                mcap psicap gslack lamlo m0lo lamup m0up out dump dumpfile flog
*/
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>

typedef struct { uint64_t s[4]; } rng_t;
static inline uint64_t rotl(const uint64_t x, int k) { return (x << k) | (x >> (64 - k)); }
static inline uint64_t rng_next(rng_t *r) {
    uint64_t *s = r->s;
    const uint64_t result = rotl(s[0] + s[3], 23) + s[0];
    const uint64_t t = s[1] << 17;
    s[2] ^= s[0]; s[3] ^= s[1]; s[1] ^= s[2]; s[0] ^= s[3];
    s[2] ^= t; s[3] = rotl(s[3], 45);
    return result;
}
static uint64_t splitmix64(uint64_t *x) {
    uint64_t z = (*x += 0x9e3779b97f4a7c15ULL);
    z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
    z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
    return z ^ (z >> 31);
}
static void rng_seed(rng_t *r, uint64_t seed) { for (int i = 0; i < 4; i++) r->s[i] = splitmix64(&seed); }
static void rng_seed_path(rng_t *r, uint64_t seed, uint64_t ipath) {
    uint64_t h = seed ^ (0xd6e8feb86659fd93ULL * (ipath + 1));
    h ^= h >> 32; h *= 0xd6e8feb86659fd93ULL; h ^= h >> 32;
    rng_seed(r, h);
}
static inline double unif(rng_t *r) { return ((double)(rng_next(r) >> 11) + 0.5) * (1.0 / 9007199254740992.0); }
static inline double expo(rng_t *r) { return -log(unif(r)); }

static long poisson(rng_t *r, double lam) {
    if (lam <= 0.0) return 0;
    if (lam < 10.0) {
        double el = exp(-lam), p = 1.0; long k = 0;
        for (;;) { p *= unif(r); if (p <= el) return k; k++; }
    }
    double slam = sqrt(lam), loglam = log(lam);
    double b = 0.931 + 2.53 * slam, a = -0.059 + 0.02483 * b;
    double invalpha = 1.1239 + 1.1328 / (b - 3.4), vr = 0.9277 - 3.6224 / (b - 2.0);
    for (;;) {
        double U = unif(r) - 0.5, V = unif(r);
        double us = 0.5 - fabs(U);
        long k = (long)floor((2.0 * a / us + b) * U + lam + 0.43);
        if (us >= 0.07 && V <= vr) return k;
        if (k < 0 || (us < 0.013 && V > us)) continue;
        if (log(V) + log(invalpha) - log(a / (us * us) + b) <= -lam + k * loglam - lgamma(k + 1.0)) return k;
    }
}

static const double J2 = 7.0 / 3.0;
static inline double p2(double w) { return w <= 2.0 ? 1.0 - w / 3.0 : 4.0 / (3.0 * w * w); }
static inline long lower_bound(const double *a, long n, double v) {   /* number of entries < v */
    long lo = 0, hi = n;
    while (lo < hi) { long mid = (lo + hi) >> 1; if (a[mid] < v) lo = mid + 1; else hi = mid; }
    return lo;
}

enum { PIN = 0, TRK = 1, FRZ = 2, DRF = 3 };
enum { EV_ARR = 0, EV_ENT, EV_X2, EV_SOFT, EV_END };

typedef struct { double L, cap, c, delta, c1, d1, cmax, eta, mus, tmax, dgrid, epsr, thetaf, extratio, epsbin; int nostop;
                 double mcap, psicap, lamlo, m0lo, lamup, m0up, gslack; } par_t;

#define NQN 16
/* nodes of the piecewise linear response correction q(z) on [0, L]; the last node is L = 20 */
static const double ZQ[NQN] = {0.0, 0.4, 0.8, 1.2, 1.6, 2.0, 2.5, 3.0, 3.6, 4.4, 5.5, 7.0, 9.0, 12.0, 15.5, 20.0};
#define NFEAT 58
typedef struct { int on, nin, h1, h2; float mean[NFEAT], isd[NFEAT], *W1, *b1, *W2, *b2, *W3, *b3; double taumax; } net_t;
static net_t NET;
static double HOLD = 0.03;
typedef struct {
    double tau; long n, nlo; double *xs, *pre1, *pre2; long capn; double Q2, M;
    int mode; long k, nc; double r0, v, a0, a1, a2, a3, a4, b0, b1, b2, b3, b4, Wr, Yt0, Y0, tsoft, ck, dk, xi;
    int qon, qm, fresh; double teval, cnet, q[NQN], qA, qB, qT, qabs;
} st_t;

/* first u in [0, umax] with F(u) <= 0, F(u) = A0 + A1 e^{-u} + A2 e^{2u} + A3 e^{u} + A4 e^{-2u} decreasing;
   HUGE_VAL if F(umax) > 0. */
static double solve_dec(double A0, double A1, double A2, double A3, double A4, double umax) {
    double F = A0 + A1 + A2 + A3 + A4;
    if (F <= 0.0) return 0.0;
    double e = exp(umax);
    if (A0 + A1 / e + A2 * e * e + A3 * e + A4 / (e * e) > 0.0) return HUGE_VAL;
    double lo = 0.0, hi = umax, u = 0.0, eu = 1.0;
    for (int it = 0; it < 60; it++) {
        double dF = -A1 / eu + 2.0 * A2 * eu * eu + A3 * eu - 2.0 * A4 / (eu * eu);
        double un = (dF < 0.0) ? u - F / dF : 0.5 * (lo + hi);
        if (!(un > lo && un < hi)) un = 0.5 * (lo + hi);
        double step = fabs(un - u);
        u = un; eu = exp(u);
        F = A0 + A1 / eu + A2 * eu * eu + A3 * eu + A4 / (eu * eu);
        if (F > 0.0) lo = u; else hi = u;
        if (step < 1e-14 || hi - lo < 1e-14) break;
    }
    return (F > 0.0) ? u + 1e-12 : u;
}

/* next time after tau0 at which a far atom reaches level L: rate L (e^tau - 1) per unit log-time */
static double next_enter(rng_t *r, double L, double tau0) {
    double E = expo(r) / L, e0 = exp(tau0), target = e0 - tau0 + E, b = e0 - 1.0;
    double t = tau0 + (-b + sqrt(b * b + 2.0 * e0 * E)) / e0;      /* to the right of the root */
    for (int it = 0; it < 60; it++) {
        double et = exp(t), f = et - t - target, fp = et - 1.0;
        if (fp <= 0.0) break;
        double tn = t - f / fp;
        if (tn < tau0) tn = tau0;
        if (fabs(tn - t) < 1e-15 * (1.0 + fabs(t))) { t = tn; break; }
        t = tn;
    }
    return t;
}

/* Frozen-rank lower bound of the continuation value from the levels xs[j]*s (ascending), j < n, with prefix sums pre1.
   acc = part of the unit "time" already used by atoms above (0 for the near atoms alone). */
static double lam_near(const double *xs, const double *pre1, long n, double s, double acc) {
    if (n == 0) return 1.0;
    for (long m = n - 1; m >= 1; m--) {
        double w = xs[m] * s, Sm = pre1[m] * s;
        double term = log1p(w / Sm) / w;
        if (acc + term >= 1.0) return 1.0 + (double)m + ((Sm + w) * exp(-w * (1.0 - acc)) - Sm) / w;
        acc += term;
    }
    double w = xs[0] * s;
    return 1.0 + exp(-w * (1.0 - acc));
}

/* The same bound with the far atoms of levels in (L, L*extratio] added: Poisson counts in geometric bins,
   each bin placed at its upper edge (which can only lower the bound). */
static double lam_ext(const double *xs, const double *pre1, long n, double s, double L, double D,
                      double extratio, double epsbin, rng_t *rng, long *nfar, FILE *fd) {
    long B = (long)ceil(log(extratio) / log1p(epsbin));
    double *e = (double *)malloc((size_t)B * 8), *Sb = (double *)malloc((size_t)B * 8);
    long *cnt = (long *)malloc((size_t)B * sizeof(long)), *nb = (long *)malloc((size_t)B * sizeof(long));
    double prev = L, Sbelow = pre1[n] * s, lq = log1p(epsbin); long nbelow = n;
    for (long b = 0; b < B; b++) {
        double edge = L * exp((double)(b + 1) * lq);
        long c = poisson(rng, D * (edge - prev));
        e[b] = edge; cnt[b] = c; Sb[b] = Sbelow; nb[b] = nbelow;
        Sbelow += (double)c * edge; nbelow += c; prev = edge;
        if (fd && c > 0) fprintf(fd, "G %.17g %ld\n", edge, c);
    }
    *nfar = nbelow - n;
    double acc = 0.0, val = -1.0;
    for (long b = B - 1; b >= 0; b--) {
        if (cnt[b] == 0) continue;
        double ee = e[b], S0 = Sb[b], ce = (double)cnt[b] * ee;
        double term = (S0 > 0.0) ? log1p(ce / S0) / ee : HUGE_VAL;
        if (acc + term >= 1.0) {
            double X = (S0 + ce) * exp(-ee * (1.0 - acc));
            long i = (long)floor((X - S0) / ee);
            if (i < 0) i = 0;
            if (i > cnt[b] - 1) i = cnt[b] - 1;
            double accp = acc + log((S0 + ce) / (S0 + (double)(i + 1) * ee)) / ee;
            val = 1.0 + (double)nb[b] + (double)i + ((S0 + (double)(i + 1) * ee) * exp(-ee * (1.0 - accp)) - (S0 + (double)i * ee)) / ee;
            break;
        }
        acc += term;
    }
    free(e); free(Sb); free(cnt); free(nb);
    if (val >= 0.0) return val;
    return lam_near(xs, pre1, n, s, acc);
}

#include "slab.h"
static double lam_ext_slab(const double *xs, long n, double s, double L, double D, double extratio, double epsbin,
                           int nslab, rng_t *rng, long *nfar, FILE *fd) {
    long B = (long)ceil(log(extratio) / log1p(epsbin)), G = 0;
    size_t sz = (size_t)(n + B + 1) * 8;
    double *e = malloc(sz), *nb = malloc(sz), *s0 = malloc(sz), *s1 = malloc(sz);
    e[0] = nb[0] = s0[0] = s1[0] = 0.0;
    double prev = L, lq = log1p(epsbin);
    *nfar = 0;
    for (long j = 0; j < n + B; j++) {
        double w, c;
        if (j < n) { w = xs[j] * s; c = 1.0; }
        else {
            w = L * exp((double)(j - n + 1) * lq); long cc = poisson(rng, D * (w - prev)); prev = w;
            if (cc == 0) continue;
            c = (double)cc; *nfar += cc;
            if (fd) fprintf(fd, "G %.17g %ld\n", w, cc);
        }
        G++; e[G] = w; nb[G] = nb[G - 1] + c;
        s0[G] = s0[G - 1] + w * c; s1[G] = s1[G - 1] + w * (w - e[G - 1]);
    }
    double v = lam_slab(e, nb, s0, s1, G, nslab);
    free(e); free(nb); free(s0); free(s1);
    return v;
}

static double lam_near_slab(const double *xs, long n, double s, int nslab) {
    double e[401], nb[401], s0[401], s1[401];
    e[0] = nb[0] = s0[0] = s1[0] = 0.0;
    for (long g = 1; g <= n; g++) { double w = xs[g - 1] * s; e[g] = w; nb[g] = (double)g; s0[g] = s0[g - 1] + w; s1[g] = s1[g - 1] + w * (w - e[g - 1]); }
    return lam_slab(e, nb, s0, s1, n, nslab);
}

/* threshold = inf{ z in [0, cap] : 1 + #{levels < z} + z - Y0 - p(z) >= -delta }, with its mode and the count k below it */
static void root_mode(st_t *S, const par_t *P, double s, double Y0, double delta) {
    const double *xs = S->xs; long nc = S->nc;
    long lo_i = 0, hi_i = nc + 1;
    while (lo_i < hi_i) {
        long mid = (lo_i + hi_i) >> 1;
        double hi = (mid < nc) ? xs[mid] * s : P->cap;
        double g = 1.0 + (double)mid + hi - Y0 - p2(hi) + delta;
        if (g >= 0.0) hi_i = mid; else lo_i = mid + 1;
    }
    long m = lo_i;
    S->v = 0.0;
    if (m > nc) { S->mode = FRZ; S->k = nc; S->r0 = P->cap; }
    else {
        double lo = (m == 0) ? 0.0 : xs[m - 1] * s;
        double hi = (m < nc) ? xs[m] * s : P->cap;
        double glo = 1.0 + (double)m + lo - Y0 - p2(lo) + delta;
        if (m >= 1 && glo >= 0.0) { S->mode = PIN; S->k = m - 1; S->r0 = lo; }
        else {
            S->k = m;
            double z1 = 0.75 * (Y0 - delta - (double)m), h1 = hi < 2.0 ? hi : 2.0;
            if (lo < 2.0 && z1 < h1) { S->mode = TRK; S->r0 = z1; }
            else if (hi <= 2.0) { S->mode = FRZ; S->r0 = hi; }
            else {
                double z = lo > 2.0 ? lo : 2.0, rhs = Y0 - 1.0 - (double)m - delta;
                for (int it = 0; it < 60; it++) {
                    double g = z - 4.0 / (3.0 * z * z) - rhs, gp = 1.0 + 8.0 / (3.0 * z * z * z);
                    double zn = z - g / gp;
                    if (zn > hi) zn = hi;
                    if (zn < 2.0) zn = 2.0;
                    if (fabs(zn - z) < 1e-14) { z = zn; break; }
                    z = zn;
                }
                if (z >= hi) { S->mode = FRZ; S->r0 = hi; }
                else { S->mode = DRF; S->r0 = z; S->v = (-S->a1 + 2.0 * S->a2 + S->a3 - 2.0 * S->a4) / (1.0 + 8.0 / (3.0 * z * z * z)); }
            }
        }
    }
}

#include "rich_net.h"
static void refresh(st_t *S, const par_t *P) {
    double s = exp(-S->tau), es = 1.0 / s, L = P->L, c43L = 4.0 / (3.0 * L);
    double W1 = s * S->pre1[S->nlo], W2 = s * s * S->pre2[S->nlo], Qm = S->Q2 * es * es;
    S->Y0 = J2 + (double)S->nlo - W1 / 3.0 + (4.0 / 3.0) * Qm + c43L * (es - 1.0);
    S->a0 = J2 + (double)S->nlo - P->mus * c43L;
    S->a1 = -W1 * (1.0 / 3.0 + 2.0 * P->eta);
    S->a2 = P->mus * (4.0 / 3.0) * Qm;
    S->a3 = P->mus * c43L * es;
    S->a4 = P->eta * W2;
    double Y0 = S->a0 + S->a1 + S->a2 + S->a3 + S->a4;
    S->Yt0 = Y0;
    const double *xs = S->xs; long n = S->n;
    long nc = lower_bound(xs, n, P->cap * es);
    S->nc = nc;
    root_mode(S, P, s, Y0, P->delta);
    S->ck = P->c; S->dk = P->delta; S->xi = 0.0;
    if (P->c1 != 0.0 || P->d1 != 0.0) {
        /* gain-rate proxy: minus the mean drift of Y - M at shift 0 for the base threshold, per unit of threshold */
        double r0 = S->r0, Wr0 = s * S->pre1[S->k];
        double PrL = (r0 <= 2.0) ? 2.0 - c43L - r0 + r0 * r0 / 6.0 : 4.0 / (3.0 * r0) - c43L;
        double g0 = r0 * (1.0 - Y0) + 0.5 * r0 * r0 + ((double)S->k * r0 - Wr0) + PrL;
        double Ydot = -S->a1 + 2.0 * S->a2 + S->a3 - 2.0 * S->a4 + P->mus * c43L * (es - 1.0);
        double xi = -(Ydot + g0);
        if (xi < 0.0) xi = 0.0;
        S->xi = xi / r0;
        S->ck = P->c + P->c1 * S->xi; if (S->ck > P->cmax) S->ck = P->cmax;
        S->dk = P->delta + P->d1 * S->xi; if (S->dk > P->cmax) S->dk = P->cmax;
        root_mode(S, P, s, Y0, S->dk);
    }
    S->qon = 0; S->qabs = 0.0;
    if (NET.on && S->tau < NET.taumax) {
        /* the network is evaluated after an arrival, or when its last value is older than HOLD; otherwise c, q are kept */
        if (S->fresh || S->tau - S->teval > HOLD) {
            float f[NFEAT], o[1 + NQN];
            features(S, P, s, f);
            net_eval(f, o);
            double c = o[0]; if (!(c > 0.0)) c = 0.0; if (c > P->cmax) c = P->cmax;
            S->cnet = c;
            for (int i = 0; i < NQN; i++) { double q = o[1 + i]; if (!(q > -0.2)) q = -0.2; if (q > 0.2) q = 0.2; S->q[i] = q; }
            S->teval = S->tau; S->fresh = 0;
        }
        double c = S->cnet; S->ck = c; S->qon = 1;
        /* threshold: accept when Z - (Y - c) < p(z) - q(z), i.e. offset c + q(theta) */
        double th = S->r0;
        for (int it = 0; it < 4; it++) {
            int m = 0; while (m < NQN - 2 && ZQ[m + 1] <= th) m++;
            double q = S->q[m] + (S->q[m + 1] - S->q[m]) * (th - ZQ[m]) / (ZQ[m + 1] - ZQ[m]);
            double d = c + q; if (d < 0.0) d = 0.0; if (d > P->cmax) d = P->cmax;
            S->dk = d;
            root_mode(S, P, s, Y0, d);
            if (fabs(S->r0 - th) < 1e-6) break;
            th = S->r0;
        }
    }
    long k = S->k;
    S->Wr = s * S->pre1[k];
    double us = P->dgrid;
    if (S->mode == TRK) {
        S->b0 = 0.75 * (S->a0 - (double)k - S->dk); S->b1 = 0.75 * S->a1; S->b2 = 0.75 * S->a2; S->b3 = 0.75 * S->a3; S->b4 = 0.75 * S->a4;
        double u1 = solve_dec(2.0 - S->b0, -S->b1, -S->b2, -S->b3, -S->b4, us);
        if (u1 < us) us = u1;
        if (k < n) { double u2 = solve_dec(-S->b0, xs[k] * s - S->b1, -S->b2, -S->b3, -S->b4, us); if (u2 < us) us = u2; }
    } else if (S->mode == PIN) {
        double r0 = S->r0, u1;
        if (k < S->nlo) u1 = solve_dec(1.0 + (double)k + S->dk - S->a0, (4.0 / 3.0) * r0 - S->a1, -S->a2, -S->a3, -S->a4, us);
        else u1 = solve_dec(2.0 + (double)k + S->dk - S->a0, r0 - S->a1, -S->a2 - 4.0 / (3.0 * r0 * r0), -S->a3, -S->a4, us);
        if (u1 < us) us = u1;
    } else if (S->mode == DRF) {
        double r0 = S->r0, v = S->v;
        if (k < nc) {                                  /* the atom above comes down to the rising threshold */
            double wn = xs[k] * s, u = 0.0;
            for (int it = 0; it < 60; it++) {
                double eu = exp(-u), F = wn * eu - r0 - v * u, un = u + F / (wn * eu + v);
                if (fabs(un - u) < 1e-14) { u = un; break; }
                u = un;
            }
            u += 1e-12;
            if (u < us) us = u;
        } else if (v > 0.0 && (P->cap - r0) / v < us) us = (P->cap - r0) / v;
        double Yp = -S->a1 + 2.0 * S->a2 + S->a3 - 2.0 * S->a4, Ypp = fabs(S->a1) + 4.0 * S->a2 + S->a3 + 4.0 * fabs(S->a4);
        double u2 = sqrt(2.0 * P->epsr / (Ypp + 0.25 * Yp * Yp));
        if (u2 < us) us = u2;
    } else {
        if (k < n) { double wn = xs[k] * s; double u1 = (wn > S->r0) ? log(wn / S->r0) : 0.0; if (u1 < us) us = u1; }
        double Yp = -S->a1 + 2.0 * S->a2 + S->a3 - 2.0 * S->a4;
        if (Yp > 0.0 && P->epsr / Yp < us) us = P->epsr / Yp;
    }
    if (us < 1e-9) us = 1e-9;
    S->tsoft = S->tau + us;
    if (S->qon) {
        /* linear piece used at the threshold: the cell of the largest threshold possible before the next refresh,
           extended downwards; above it the piecewise linear interpolant */
        double tb;
        if (S->mode == PIN || S->mode == FRZ) tb = S->r0;
        else if (S->mode == DRF) tb = S->r0 + S->v * us;
        else { double ed = exp(us), emd = 1.0 / ed; tb = S->b0 + S->b1 * emd + S->b2 * ed * ed + S->b3 * ed + S->b4 * emd * emd; }
        int m = 0; while (m < NQN - 2 && ZQ[m + 1] <= tb + 1e-9) m++;
        S->qm = m;
        S->qB = (S->q[m + 1] - S->q[m]) / (ZQ[m + 1] - ZQ[m]);
        S->qA = S->q[m] - S->qB * ZQ[m];
        double T = 0.0, Ta = 0.0;
        for (int i = m + 1; i < NQN - 1; i++) {
            double h = ZQ[i + 1] - ZQ[i];
            T += 0.5 * h * (S->q[i] + S->q[i + 1]); Ta += 0.5 * h * (fabs(S->q[i]) + fabs(S->q[i + 1]));
        }
        S->qT = T;
        S->qabs = Ta + ZQ[m + 1] * fmax(fabs(S->qA), fabs(S->q[m + 1]));   /* >= int_theta^L |q| for every theta >= 0 */
    }
}

static void grow(st_t *S) {
    S->capn *= 2;
    S->xs = (double *)realloc(S->xs, (size_t)S->capn * 8);
    S->pre1 = (double *)realloc(S->pre1, (size_t)(S->capn + 1) * 8);
    S->pre2 = (double *)realloc(S->pre2, (size_t)(S->capn + 1) * 8);
}

/* Y after a time u under the law set at the last event, and the supremum of the threshold on [0, u] */
static inline void state_at(const st_t *S, double u, double *thmax, double *Yu) {
    double E = expm1(u), Em = expm1(-u), ed = E + 1.0, emd = Em + 1.0;
    *Yu = S->a0 + S->a1 * emd + S->a2 * ed * ed + S->a3 * ed + S->a4 * emd * emd;
    if (S->mode == PIN || S->mode == FRZ) *thmax = S->r0;
    else if (S->mode == DRF) *thmax = S->r0 + S->v * u;
    else *thmax = S->b0 + S->b1 * emd + S->b2 * ed * ed + S->b3 * ed + S->b4 * emd * emd;
}

/* Guards.  On [0, u]:  M(u) - M(0) = -int gamma <= th (Y(u) - 1 - c)^+ u   and
   Psi(u) - Psi(0) = Y(u) - Y(0) + int gamma <= Y(u) - Y(0) + u (th^2/2 + k th + 2),   th = sup of the threshold. */
static int guards_ok(const st_t *S, double u, double c, int needM, double allowM, int needP, double allowP) {
    double th, Yu;
    state_at(S, u, &th, &Yu);
    if (needM) { double ym = Yu - 1.0 - c; if (ym < 0.0) ym = 0.0; if ((th * ym + S->qabs) * u > allowM) return 0; }
    if (needP && (Yu - S->Yt0) + u * (0.5 * th * th + (double)S->k * th + 2.0 + S->qabs) > allowP) return 0;
    return 1;
}

#define NHIST 800
#define HLO 1.0
#define HHI 5.0
#define GJUMP 1.5
static const double MLEV[10] = {5, 10, 20, 40, 80, 160, 320, 640, 1280, 2560};
static const double PLEV[8] = {3.0, 3.5, 4.0, 5.0, 6.0, 8.0, 10.0, 12.0};

int main(int argc, char **argv) {
    par_t P = {20.0, 8.0, 0.06, 0.06, 0.0, 0.0, 0.5, 0.0, 1.0, 7.0, 0.1, 0.005, 1.0, 400.0, 0.002, 0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 1.0};
    uint64_t seed = 1; long npaths = 100000, bsize = 100000, ndump = 0, first = 0;
    const char *netname = NULL, *trainname = NULL; double ptrain = 0.2; int nslab = 0, ntest = 0;
    const char *outname = NULL, *dumpname = NULL, *flogname = NULL;
    for (int i = 1; i < argc; i++) {
        char *eq = strchr(argv[i], '=');
        if (!eq) { fprintf(stderr, "bad argument %s\n", argv[i]); return 2; }
        *eq = 0; const char *key = argv[i], *val = eq + 1;
        if (!strcmp(key, "seed")) seed = strtoull(val, NULL, 10);
        else if (!strcmp(key, "first")) first = atol(val);
        else if (!strcmp(key, "n")) npaths = atol(val);
        else if (!strcmp(key, "bsize")) bsize = atol(val);
        else if (!strcmp(key, "L")) P.L = atof(val);
        else if (!strcmp(key, "cap")) P.cap = atof(val);
        else if (!strcmp(key, "c")) P.c = atof(val);
        else if (!strcmp(key, "delta")) P.delta = atof(val);
        else if (!strcmp(key, "c1")) P.c1 = atof(val);
        else if (!strcmp(key, "d1")) P.d1 = atof(val);
        else if (!strcmp(key, "cmax")) P.cmax = atof(val);
        else if (!strcmp(key, "eta")) P.eta = atof(val);
        else if (!strcmp(key, "mus")) P.mus = atof(val);
        else if (!strcmp(key, "tmax")) P.tmax = atof(val);
        else if (!strcmp(key, "dgrid")) P.dgrid = atof(val);
        else if (!strcmp(key, "epsr")) P.epsr = atof(val);
        else if (!strcmp(key, "thetaf")) P.thetaf = atof(val);
        else if (!strcmp(key, "extratio")) P.extratio = atof(val);
        else if (!strcmp(key, "epsbin")) P.epsbin = atof(val);
        else if (!strcmp(key, "nostop")) P.nostop = atoi(val);
        else if (!strcmp(key, "mcap")) P.mcap = atof(val);
        else if (!strcmp(key, "psicap")) P.psicap = atof(val);
        else if (!strcmp(key, "lamlo")) P.lamlo = atof(val);
        else if (!strcmp(key, "m0lo")) P.m0lo = atof(val);
        else if (!strcmp(key, "lamup")) P.lamup = atof(val);
        else if (!strcmp(key, "m0up")) P.m0up = atof(val);
        else if (!strcmp(key, "gslack")) P.gslack = atof(val);
        else if (!strcmp(key, "out")) outname = val;
        else if (!strcmp(key, "dump")) ndump = atol(val);
        else if (!strcmp(key, "dumpfile")) dumpname = val;
        else if (!strcmp(key, "flog")) flogname = val;
        else if (!strcmp(key, "net")) netname = val;
        else if (!strcmp(key, "nslab")) nslab = atoi(val);
        else if (!strcmp(key, "hold")) HOLD = atof(val);
        else if (!strcmp(key, "ntest")) ntest = atoi(val);
        else if (!strcmp(key, "train")) trainname = val;
        else if (!strcmp(key, "ptrain")) ptrain = atof(val);
        else { fprintf(stderr, "unknown key %s\n", key); return 2; }
    }
    if (!(P.cap > 2.0 && P.cap <= P.L)) { fprintf(stderr, "need 2 < cap <= L\n"); return 2; }
    if (!(P.eta >= 0.0 && P.eta < 1.0 / 6.0 && P.mus > 0.0)) { fprintf(stderr, "need 0 <= eta < 1/6 and mus > 0\n"); return 2; }
    const int capson = (P.mcap > 0.0 || P.psicap > 0.0);
    if (capson && !(P.eta == 0.0 && P.mus == 1.0 && P.nostop == 0 && P.cmax <= 0.5 && P.epsr <= 0.005 && P.c >= 0.0 && P.delta >= 0.0 && P.c1 >= 0.0 && P.d1 >= 0.0 && P.dgrid <= 0.1 && P.gslack > 0.0 && P.gslack <= 1.0)) {
        fprintf(stderr, "bounded scores need eta=0 mus=1 nostop=0 cmax<=0.5 epsr<=0.005 dgrid<=0.1 and nonnegative c, delta, c1, d1\n"); return 2;
    }
    FILE *out = outname ? fopen(outname, "w") : stdout;
    FILE *fd = (ndump > 0 && dumpname) ? fopen(dumpname, "w") : NULL;
    FILE *ff = flogname ? fopen(flogname, "w") : NULL;
    if (!out) { fprintf(stderr, "cannot open output\n"); return 2; }
    if (ff) fprintf(ff, "# path runmin lambda M Y Splus fallback nfar n reason tau   (one line per forced stop; reason 0 tmax, 1 M >= mcap, 2 Psi >= psicap)\n");
    fprintf(out, "# robbins_pdb seed=%llu first=%ld n=%ld bsize=%ld L=%g cap=%g c=%g delta=%g c1=%g d1=%g cmax=%g eta=%g mus=%g tmax=%g dgrid=%g epsr=%g thetaf=%g extratio=%g epsbin=%g nostop=%d mcap=%g psicap=%g lamlo=%.17g m0lo=%.17g lamup=%.17g m0up=%.17g gslack=%g\n",
            (unsigned long long)seed, first, npaths, bsize, P.L, P.cap, P.c, P.delta, P.c1, P.d1, P.cmax, P.eta, P.mus, P.tmax, P.dgrid, P.epsr, P.thetaf, P.extratio, P.epsbin, P.nostop,
            P.mcap, P.psicap, P.lamlo, P.m0lo, P.lamup, P.m0up, P.gslack);
    fprintf(out, "# B batch n sumSm sumSm2 sumSp sumSp2 sumSmSp minSm maxSm minSp maxSp sumM sumM2 sumT sumRho sumEv nforced nfallback nfarbind ntest npass sumTrunc sumTrunc2 sumLoss nhitM nhitPsi nguard nviol sumL0 sumL1 sumU0 sumU1\n");
    if (netname) net_load(netname);
    if (P.L != ZQ[NQN - 1]) { fprintf(stderr, "L must be 20\n"); return 2; }
    FILE *ft = trainname ? fopen(trainname, "wb") : NULL;
    float *TB = NULL; double *TP = NULL; long tcap = 0, nst = 0, tbase = 0;     /* states waiting for their target */
    rng_t rng, rt; rng_seed(&rt, seed ^ 0x5bd1e995ULL ^ (uint64_t)first);
    st_t S; S.capn = 1024;
    S.xs = (double *)malloc((size_t)S.capn * 8); S.pre1 = (double *)malloc((size_t)(S.capn + 1) * 8); S.pre2 = (double *)malloc((size_t)(S.capn + 1) * 8);
    const double L = P.L, c43L = 4.0 / (3.0 * L);
    long histm[NHIST + 2] = {0}, histp[NHIST + 2] = {0}, mexc[10] = {0}, pexc[8] = {0};
    double g_sm = 0, g_sm2 = 0, g_sp = 0, g_sp2 = 0; long g_n = 0, g_viol = 0, g_hitM = 0, g_hitP = 0, g_guard = 0, g_forced = 0;
    double b_sm = 0, b_sm2 = 0, b_sp = 0, b_sp2 = 0, b_smp = 0, b_minm = HUGE_VAL, b_maxm = -HUGE_VAL, b_minp = HUGE_VAL, b_maxp = -HUGE_VAL;
    double b_sM = 0, b_sM2 = 0, b_sT = 0, b_srho = 0, b_sev = 0, b_str = 0, b_str2 = 0, b_sloss = 0, b_L0 = 0, b_L1 = 0, b_U0 = 0, b_U1 = 0;
    long b_n = 0, b_forced = 0, b_fallback = 0, b_far = 0, b_test = 0, b_pass = 0, ibatch = 0, b_hitM = 0, b_hitP = 0, b_guard = 0, b_viol = 0;
    double g_Mmax = -HUGE_VAL, g_Pmax = -HUGE_VAL;
    for (long ip = 0; ip < npaths; ip++) {
        int dump = (fd != NULL && ip < ndump);
        rng_seed_path(&rng, seed, (uint64_t)(first + ip));
        S.tau = 0.0; S.n = 0; S.nlo = 0; S.Q2 = 0.0; S.M = 0.0; S.pre1[0] = 0.0; S.pre2[0] = 0.0; S.fresh = 1; S.teval = 0.0;
        double runmin = HUGE_VAL, Splus = 0.0, Sminus = 0.0, rho = -1.0, Tstar = -1.0, Mmax = 0.0, need = P.thetaf, psimax = J2;
        int accepted = 0, ended = 0; double accval = 0.0; int gotA = 0, forced = 0, farb = 0, fallback = 0, reason = -1; long nev = 0, viol = 0, nguard = 0;
        double t_arr = expo(&rng) / L, t_ent = next_enter(&rng, L, 0.0);
        refresh(&S, &P);
        if (dump) fprintf(fd, "P %ld\n", first + ip);
        for (;;) {
            double t_x2 = (S.nlo < S.n) ? log(0.5 * S.xs[S.nlo]) : HUGE_VAL;
            if (t_x2 < S.tau) t_x2 = S.tau;
            double tn = t_arr; int ev = EV_ARR;
            if (t_ent < tn) { tn = t_ent; ev = EV_ENT; }
            if (t_x2 < tn) { tn = t_x2; ev = EV_X2; }
            if (S.tsoft < tn) { tn = S.tsoft; ev = EV_SOFT; }
            if (P.tmax <= tn) { tn = P.tmax; ev = EV_END; }
            double dl = tn - S.tau, c = S.ck, delta = S.dk;
            if (capson) {
                /* guards: keep the possible rise of M and (before the rule has taken an atom) of Psi within their allowances */
                double allowM = P.mcap + P.gslack - S.M, allowP = P.psicap + P.gslack - (S.Yt0 - S.M);
                int needM = (P.mcap > 0.0), needP = (P.psicap > 0.0 && !gotA);
                if (!guards_ok(&S, dl, c, needM, allowM, needP, allowP)) {
                    double lo = 0.0, hi = dl;
                    for (int it = 0; it < 60; it++) {
                        double mid = 0.5 * (lo + hi);
                        if (guards_ok(&S, mid, c, needM, allowM, needP, allowP)) lo = mid; else hi = mid;
                    }
                    if (!(lo > 0.0 && nextafter(S.tau + lo, 0.0) > S.tau)) { fprintf(stderr, "guard: no admissible step (path %ld, tau %.17g, M %.17g)\n", first + ip, S.tau, S.M); return 3; }
                    tn = S.tau + lo;
                    while (tn - S.tau > lo) tn = nextafter(tn, 0.0);
                    dl = tn - S.tau; ev = EV_SOFT; nguard++;
                    if (!guards_ok(&S, dl, c, needM, allowM, needP, allowP)) viol++;
                }
            }
            double E = expm1(dl), Em = expm1(-dl);
            double ed = E + 1.0, emd = Em + 1.0;
            /* I(k) = int_0^dl e^{k u} du */
            double I0 = dl, I1 = E, Im1 = -Em, I2 = 0.5 * E * (E + 2.0), Im2 = -0.5 * Em * (Em + 2.0);
            double Yend = S.a0 + S.a1 * emd + S.a2 * ed * ed + S.a3 * ed + S.a4 * emd * emd;
            double comp, thr_end, thr_max, iT, iT2;     /* iT, iT2: integrals of theta and theta^2 */
            if (S.mode == PIN) {
                double r0 = S.r0, Im3 = -Em * (Em * Em + 3.0 * Em + 3.0) / 3.0;
                comp = r0 * ((1.0 + c - S.a0) * Im1 - S.a1 * Im2 - S.a2 * I1 - S.a3 * I0 - S.a4 * Im3) + 0.5 * r0 * r0 * Im2 + ((double)S.k * r0 - S.Wr) * Im1;
                if (S.k < S.nlo) comp += (2.0 - c43L) * I0 - r0 * Im1 + r0 * r0 / 6.0 * Im2;
                else comp += (4.0 / (3.0 * r0)) * I1 - c43L * I0;
                thr_end = r0 * emd; thr_max = r0; iT = r0 * Im1; iT2 = r0 * r0 * Im2;
            } else if (S.mode == FRZ) {
                double r0 = S.r0;
                double PrL = (r0 <= 2.0) ? 2.0 - c43L - r0 + r0 * r0 / 6.0 : 4.0 / (3.0 * r0) - c43L;
                comp = r0 * ((1.0 + c - S.a0) * I0 - S.a1 * Im1 - S.a2 * I2 - S.a3 * I1 - S.a4 * Im2) + (0.5 * r0 * r0 + (double)S.k * r0 + PrL) * I0 - S.Wr * Im1;
                thr_end = r0; thr_max = r0; iT = r0 * I0; iT2 = r0 * r0 * I0;
            } else if (S.mode == DRF) {
                double r0 = S.r0, v = S.v;
                /* K(k) = int_0^dl u e^{k u} du */
                double K1 = dl * ed - I1, Km1 = Im1 - dl * emd, K2 = 0.5 * (dl * ed * ed - I2), Km2 = 0.5 * (Im2 - dl * emd * emd);
                double R1 = r0 * dl + 0.5 * v * dl * dl, R2 = r0 * r0 * dl + r0 * v * dl * dl + v * v * dl * dl * dl / 3.0;
                double rY = r0 * (S.a0 * I0 + S.a1 * Im1 + S.a2 * I2 + S.a3 * I1 + S.a4 * Im2)
                          + v * (0.5 * S.a0 * dl * dl + S.a1 * Km1 + S.a2 * K2 + S.a3 * K1 + S.a4 * Km2);
                double lg = (v * dl > 1e-12 * r0) ? (4.0 / (3.0 * v)) * log1p(v * dl / r0) : 4.0 * dl / (3.0 * r0);
                comp = (1.0 + c + (double)S.k) * R1 - rY + 0.5 * R2 - S.Wr * Im1 + lg - c43L * I0;
                thr_end = r0 + v * dl; thr_max = thr_end; iT = R1; iT2 = R2;
            } else {
                double I3 = E * (E * E + 3.0 * E + 3.0) / 3.0, I4 = 0.25 * E * (E + 2.0) * (ed * ed + 1.0);
                double Im3 = -Em * (Em * Em + 3.0 * Em + 3.0) / 3.0, Im4 = -0.25 * Em * (Em + 2.0) * (emd * emd + 1.0);
                double b0 = S.b0, b1 = S.b1, b2 = S.b2, b3 = S.b3, b4 = S.b4;
                double intr = b0 * I0 + b1 * Im1 + b2 * I2 + b3 * I1 + b4 * Im2;
                double intr2 = b0 * b0 * I0 + b1 * b1 * Im2 + b2 * b2 * I4 + b3 * b3 * I2 + b4 * b4 * Im4
                             + 2.0 * (b0 * b1 * Im1 + b0 * b2 * I2 + b0 * b3 * I1 + b1 * b2 * I1 + b1 * b3 * I0 + b2 * b3 * I3
                                      + b4 * (b0 * Im2 + b1 * Im3 + b2 * I0 + b3 * Im1));
                comp = (c - delta) * intr - (2.0 / 3.0) * intr2 - S.Wr * Im1 + (2.0 - c43L) * I0;
                thr_end = b0 + b1 * emd + b2 * ed * ed + b3 * ed + b4 * emd * emd; thr_max = thr_end; iT = intr; iT2 = intr2;
            }
            if (S.qon) {
                double b = ZQ[S.qm + 1];
                comp -= (S.qT + S.qA * b + 0.5 * S.qB * b * b) * I0 - S.qA * iT - 0.5 * S.qB * iT2;
            }
            /* arrivals above level L during the interval: Z >= 1 + n + L, and M <= M(start) + rise */
            double ym = Yend - 1.0 - c; if (ym < 0.0) ym = 0.0;
            double fb = 1.0 + (double)S.n + L - (S.M + (thr_max * ym + S.qabs) * dl);
            if (fb < runmin) { runmin = fb; farb = 1; }
            if (dump) { fprintf(fd, "Q %d %d", S.qon, S.qon ? S.qm : 0); for (int i = 0; i < NQN; i++) fprintf(fd, " %.17g", S.qon ? S.q[i] : 0.0); fprintf(fd, "\n"); }
            if (dump) fprintf(fd, "I %.17g %.17g %d %ld %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g %ld %ld %.17g %.17g %.17g %.17g %.17g\n",
                              S.tau, dl, S.mode, S.k, S.r0, S.v, S.a0, S.a1, S.a2, S.a3, S.a4, S.Wr, comp, S.M, S.n, S.nlo, fb, c, delta, S.xi, S.qabs);
            S.M -= comp; S.tau = tn; nev++;
            if (S.M > Mmax) Mmax = S.M;
            if (!gotA && Yend - S.M > psimax) psimax = Yend - S.M;
            int done = 0; accepted = 0;
            if (ev == EV_ARR) {
                double z = L * unif(&rng), x = z * exp(S.tau);
                long N = lower_bound(S.xs, S.n, x);
                int inA = (z < thr_end);
                double g;
                if (inA) { long Nt = N < S.k ? N : S.k; g = 1.0 + (double)Nt + z - Yend + c; if (N > S.k) viol++; } else {
                    g = p2(z);
                    if (S.qon) {
                        if (z <= ZQ[S.qm + 1]) g -= S.qA + S.qB * z;
                        else { int m = S.qm + 1; while (m < NQN - 2 && ZQ[m + 1] <= z) m++;
                               g -= S.q[m] + (S.q[m + 1] - S.q[m]) * (z - ZQ[m]) / (ZQ[m + 1] - ZQ[m]); }
                    }
                }
                if (g > GJUMP + 1e-9) viol++;
                S.M += g;
                if (S.M > Mmax) Mmax = S.M;
                double cand = 1.0 + (double)N + z - S.M;
                if (cand < runmin) { runmin = cand; farb = 0; }
                if (inA) { accepted = 1; accval = cand; }
                if (inA && !gotA) { Splus = cand; gotA = 1; rho = S.tau; }
                if (S.n + 2 > S.capn) grow(&S);
                memmove(S.xs + N + 1, S.xs + N, (size_t)(S.n - N) * 8); S.xs[N] = x;
                for (long j = S.n; j >= N; j--) { S.pre1[j + 1] = S.pre1[j] + x; S.pre2[j + 1] = S.pre2[j] + x * x; }
                S.n++;
                if (z <= 2.0) S.nlo++; else S.Q2 += 1.0 / (x * x);
                t_arr = S.tau + expo(&rng) / L; S.fresh = 1;
                refresh(&S, &P);
                if (dump) fprintf(fd, "A %.17g %.17g %.17g %ld %d %.17g %.17g %.17g %.17g %.17g\n", S.tau, z, x, N, inA, g, S.M, cand, thr_end, Yend);
                if (gotA && !P.nostop && !ended) {
                    double psi = S.Y0 - S.M;
                    if (psi - runmin >= need) {
                        b_test++;
                        double lam = (ntest > 0 && S.n < 400) ? lam_near_slab(S.xs, S.n, exp(-S.tau), ntest) : lam_near(S.xs, S.pre1, S.n, exp(-S.tau), 0.0);
                        if (dump) fprintf(fd, "C %.17g %.17g %.17g %.17g\n", S.tau, lam, psi, runmin);
                        if (lam - S.M >= runmin) { b_pass++; Sminus = runmin; Tstar = S.tau; done = 1; }
                        else need = (psi - runmin) + 0.5 * (runmin - (lam - S.M));
                    }
                }
            } else if (ev == EV_ENT) {
                double x = L * exp(S.tau);
                if (S.n + 2 > S.capn) grow(&S);
                S.xs[S.n] = x; S.pre1[S.n + 1] = S.pre1[S.n] + x; S.pre2[S.n + 1] = S.pre2[S.n] + x * x; S.n++;
                S.Q2 += 1.0 / (x * x);
                t_ent = next_enter(&rng, L, S.tau);
                refresh(&S, &P);
                if (dump) fprintf(fd, "E %.17g %.17g\n", S.tau, x);
            } else if (ev == EV_X2) {
                double x = S.xs[S.nlo];
                S.Q2 -= 1.0 / (x * x); S.nlo++;
                refresh(&S, &P);
                if (dump) fprintf(fd, "X %.17g %ld\n", S.tau, S.nlo);
            } else if (ev == EV_SOFT) {
                refresh(&S, &P);
                if (dump) fprintf(fd, "S %.17g\n", S.tau);
            } else {
                refresh(&S, &P);
            }
            if (ft) {
                if (ev == EV_ARR && accepted) {      /* all waiting states get their target Psi - S+ */
                    for (long q = tbase; q < nst; q++) TB[q * TREC + NFEAT] = (float)(TP[q] - accval);
                    tbase = nst;
                }
                if (ended == 0 && S.tau < 5.0 && unif(&rt) < ptrain) {
                    if (nst == tcap) { tcap = tcap ? 2 * tcap : 4096; TB = realloc(TB, (size_t)tcap * TREC * 4); TP = realloc(TP, (size_t)tcap * 8); }
                    train_record(&S, &P, &rt, TB + nst * TREC); TP[nst] = S.Y0 - S.M; nst++;
                }
                if (done) { ended = 1; done = 0; }
                if (ended && tbase == nst) done = 1;
            }
            if (!done) {
                /* forced stop: the horizon, or one of the two caps (checked at every event, after its update) */
                int r = -1;
                if (ev == EV_END) r = 0;
                else if (P.mcap > 0.0 && S.M >= P.mcap) r = 1;
                else if (P.psicap > 0.0 && !gotA && S.Y0 - S.M >= P.psicap) r = 2;
                if (r >= 0 && ft) { for (long q = tbase; q < nst; q++) TB[q * TREC + NFEAT] = (float)(TP[q] - (S.Y0 - S.M)); tbase = nst; }
                if (r >= 0 && ended) { done = 1; break; }
                if (r >= 0) {
                    reason = r;
                    if (!gotA) { Splus = S.Y0 - S.M; rho = S.tau; fallback = 1; }
                    long nfar = 0;
                    double lam = nslab > 0 ? lam_ext_slab(S.xs, S.n, exp(-S.tau), L, expm1(S.tau), P.extratio, P.epsbin, nslab, &rng, &nfar, dump ? fd : NULL)
                                           : lam_ext(S.xs, S.pre1, S.n, exp(-S.tau), L, expm1(S.tau), P.extratio, P.epsbin, &rng, &nfar, dump ? fd : NULL);
                    double term = lam - S.M;
                    b_str += runmin; b_str2 += runmin * runmin;
                    Sminus = runmin < term ? runmin : term; Tstar = S.tau; forced = 1; done = 1;
                    if (term < runmin) farb = 0;
                    b_sloss += runmin - Sminus;
                    if (ff) fprintf(ff, "%ld %.10g %.10g %.10g %.10g %.10g %d %ld %ld %d %.10g\n", first + ip, runmin, lam, S.M, S.Y0, Splus, fallback, nfar, S.n, reason, S.tau);
                    if (dump) fprintf(fd, "T %.17g %.17g %.17g %.17g %ld %d\n", S.tau, lam, S.Y0, runmin, nfar, reason);
                }
            }
            if (done) break;
        }
        if (dump) fprintf(fd, "F %.17g %.17g %.17g %.17g %d %d %d %.17g %ld %d\n", Sminus, Splus, Tstar, rho, forced, fallback, farb, S.M, nev, reason);
        if (P.mcap > 0.0 && !(Sminus >= -(P.mcap + P.gslack + GJUMP - 1.0) - 1e-9)) viol++;
        if (P.psicap > 0.0 && !(Splus <= P.psicap + P.gslack + 0.5 + 1e-9)) viol++;
        if (ft && nst > 0) { fwrite(TB, 4, (size_t)nst * TREC, ft); nst = tbase = 0; }
        b_n++; b_sm += Sminus; b_sm2 += Sminus * Sminus; b_sp += Splus; b_sp2 += Splus * Splus; b_smp += Sminus * Splus;
        if (Sminus < b_minm) b_minm = Sminus;
        if (Sminus > b_maxm) b_maxm = Sminus;
        if (Splus < b_minp) b_minp = Splus;
        if (Splus > b_maxp) b_maxp = Splus;
        b_sM += S.M; b_sM2 += S.M * S.M; b_sT += Tstar; b_srho += rho; b_sev += (double)nev;
        b_forced += forced; b_fallback += fallback; b_far += farb;
        b_hitM += (reason == 1); b_hitP += (reason == 2); b_guard += nguard;
        if (P.lamlo > 0.0) { double y = P.lamlo * (Sminus - P.m0lo); if (!(y > -1.0)) viol++; else { b_L0 += log1p(y); b_L1 += 1.0 / (1.0 + y); } }
        if (P.lamup > 0.0) { double y = -P.lamup * (Splus - P.m0up); if (!(y > -1.0)) viol++; else { b_U0 += log1p(y); b_U1 += 1.0 / (1.0 + y); } }
        b_viol += viol;
        if (Mmax > g_Mmax) g_Mmax = Mmax;
        if (psimax > g_Pmax) g_Pmax = psimax;
        for (int q = 0; q < 10; q++) if (Mmax > MLEV[q]) mexc[q]++;
        for (int q = 0; q < 8; q++) if (psimax > PLEV[q]) pexc[q]++;
        {
            long hm = (Sminus < HLO) ? 0 : (Sminus >= HHI) ? NHIST + 1 : 1 + (long)((Sminus - HLO) * (NHIST / (HHI - HLO)));
            long hp = (Splus < HLO) ? 0 : (Splus >= HHI) ? NHIST + 1 : 1 + (long)((Splus - HLO) * (NHIST / (HHI - HLO)));
            histm[hm]++; histp[hp]++;
        }
        if (b_n == bsize || ip == npaths - 1) {
            fprintf(out, "B %ld %ld %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g %ld %ld %ld %ld %ld %.17g %.17g %.17g %ld %ld %ld %ld %.17g %.17g %.17g %.17g\n",
                    ibatch, b_n, b_sm, b_sm2, b_sp, b_sp2, b_smp, b_minm, b_maxm, b_minp, b_maxp, b_sM, b_sM2, b_sT, b_srho, b_sev,
                    b_forced, b_fallback, b_far, b_test, b_pass, b_str, b_str2, b_sloss, b_hitM, b_hitP, b_guard, b_viol, b_L0, b_L1, b_U0, b_U1);
            fflush(out);
            g_n += b_n; g_sm += b_sm; g_sm2 += b_sm2; g_sp += b_sp; g_sp2 += b_sp2;
            g_viol += b_viol; g_hitM += b_hitM; g_hitP += b_hitP; g_guard += b_guard; g_forced += b_forced;
            b_n = 0; b_sm = b_sm2 = b_sp = b_sp2 = b_smp = 0; b_minm = b_minp = HUGE_VAL; b_maxm = b_maxp = -HUGE_VAL;
            b_sM = b_sM2 = b_sT = b_srho = b_sev = b_str = b_str2 = b_sloss = 0; b_L0 = b_L1 = b_U0 = b_U1 = 0;
            b_forced = b_fallback = b_far = b_test = b_pass = 0; b_hitM = b_hitP = b_guard = b_viol = 0; ibatch++;
        }
    }
    fprintf(out, "H lo=%g hi=%g nbins=%d\n", HLO, HHI, NHIST);
    for (int h = 0; h < NHIST + 2; h++) if (histm[h] || histp[h]) fprintf(out, "h %d %ld %ld\n", h, histm[h], histp[h]);
    fprintf(out, "Mmax %.17g", g_Mmax);
    for (int q = 0; q < 10; q++) fprintf(out, " %g:%ld", MLEV[q], mexc[q]);
    fprintf(out, "\n");
    fprintf(out, "Psimax %.17g", g_Pmax);
    for (int q = 0; q < 8; q++) fprintf(out, " %g:%ld", PLEV[q], pexc[q]);
    fprintf(out, "\n");
    fprintf(out, "CAPS forced=%ld hitM=%ld hitPsi=%ld guards=%ld nviol=%ld\n", g_forced, g_hitM, g_hitP, g_guard, g_viol);
    {
        double mm = g_sm / g_n, mp = g_sp / g_n;
        double vm = g_sm2 / g_n - mm * mm, vp = g_sp2 / g_n - mp * mp;
        fprintf(out, "TOTAL n=%ld lower=%.8f se=%.8f upper=%.8f se=%.8f\n", g_n, mm, sqrt(vm / g_n), mp, sqrt(vp / g_n));
    }
    if (out != stdout) fclose(out);
    if (fd) fclose(fd);
    if (ft) fclose(ft);
    if (ff) fclose(ff);
    free(S.xs); free(S.pre1); free(S.pre2);
    return 0;
}
