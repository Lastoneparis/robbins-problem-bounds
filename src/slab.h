/* slab.h -- lower bound of the optimal continuation value: ranks frozen at the stop, plus the expected number r x of
   atoms still to come below the selected one (r = remaining fraction of time), on time slabs.
   Atoms: distinct ascending levels e[1..G] with cumulated counts nb[0..G] (nb[0] = 0), e[0] = 0.
   On a slab r in [ri, ri + dr] the loss of an atom of level in (e[j], e[j+1]) is at least kap_j = 1 + nb[j] + ri e[j]; the
   value v solves -dv/dr = a(v) = int (v - loss)^+, piecewise linear in v, integrated exactly.  Start: v = nb[G] + 1 at r = 0. */
static double lam_slab(const double *e, const double *nb, const double *s0, const double *s1, long G, int nslab) {
    if (G == 0) return 1.0;
    double v = nb[G] + 1.0; long m = G - 1;            /* v lies in [kap_m, kap_{m+1}] */
    for (int i = 0; i < nslab; i++) {
        double ri = (double)i / nslab, t = 1.0 / nslab;
#define KAP(j) (1.0 + nb[j] + ri * e[j])
        while (m > 0 && KAP(m) > v) m--;
        if (KAP(m) > v) return v;                      /* cannot happen: kap_0 = 1 */
        while (t > 0.0) {
            double S = s0[m] + ri * s1[m], w = e[m + 1], A = S + w * (v - KAP(m));   /* a(v) */
            if (A <= 0.0) break;
            double need = (S > 0.0) ? log(A / S) / w : HUGE_VAL;
            if (need >= t) { v = KAP(m) + (A * exp(-w * t) - S) / w; t = 0.0; }
            else { t -= need; v = KAP(m); m--; }
        }
#undef KAP
    }
    return v;
}
