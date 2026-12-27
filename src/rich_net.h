/* rich_net.h -- features of the near field and the small network giving the shift c and the response correction q.
   Nothing here affects validity: the outputs are functions of the past, hence predictable. */
#define TREC (2 * NFEAT + 2)
#define NH 18
static const double ZH[NH] = {0.0, 0.25, 0.5, 0.75, 1.0, 1.25, 1.5, 1.75, 2.0, 2.4, 2.8, 3.3, 4.0, 5.0, 6.5, 9.0, 13.0, 20.0};

/* needs Y0, root (r0, k) at the base offset and xi, as set by refresh() */
static void features(const st_t *S, const par_t *P, double s, float *f) {
    const double *xs = S->xs; long n = S->n; double es = 1.0 / s; (void)P;
    int j = 0;
    f[j++] = (float)S->tau; f[j++] = (float)s; f[j++] = (float)log1p((double)n); f[j++] = (float)log(S->Y0);
    f[j++] = (float)S->r0; f[j++] = (float)log1p((double)S->k); f[j++] = (float)fmin(S->xi, 3.0); f[j++] = (float)log1p(s * S->pre1[S->k]);
    double up = (S->k < n) ? xs[S->k] * s - S->r0 : 3.0, dn = (S->k > 0) ? S->r0 - xs[S->k - 1] * s : S->r0;
    if (S->mode == PIN) up = (S->k + 1 < n) ? xs[S->k + 1] * s - S->r0 : 3.0;
    f[j++] = (float)fmin(up, 3.0); f[j++] = (float)fmin(dn, 3.0);
    for (int i = 0; i < 6; i++) f[j++] = (float)((i < n) ? fmin(xs[i] * s, 5.0) : 5.0);
    /* cumulated hats: Nsoft(z_i) = sum over atoms of a linear ramp, 1 below z_{i-1}, 0 above z_i */
    double prevN = 0.0; long lo = 0;
    for (int i = 1; i < NH; i++) {
        long hi = (i == NH - 1) ? n : lo + lower_bound(xs + lo, n - lo, ZH[i] * es);
        double h = ZH[i] - ZH[i - 1];
        double Ns = (double)lo + ((double)(hi - lo) * ZH[i] - s * (S->pre1[hi] - S->pre1[lo])) / h;
        double z = ZH[i], d = 1.0 + Ns + z - S->Y0 - p2(z);
        f[j++] = (float)(d / (1.0 + 0.2 * fabs(d)));
        f[j++] = (float)log1p(fmax(Ns - prevN, 0.0));
        prevN = Ns; lo = hi;
    }
    f[j++] = (float)(S->mode == PIN); f[j++] = (float)(1.0 / S->Y0);
    for (int i = 6; i < 12; i++) f[j++] = (float)((i < n) ? fmin(xs[i] * s, 5.0) : 5.0);
    if (j != NFEAT) { fprintf(stderr, "feature count %d\n", j); exit(4); }
}

static void net_load(const char *name) {
    FILE *fp = fopen(name, "rb"); int h[4];
    if (!fp || fread(h, 4, 4, fp) != 4 || h[0] > NFEAT || h[1] > 256 || h[2] > 256 || h[3] != 1 + NQN) { fprintf(stderr, "bad net\n"); exit(4); }
    NET.nin = h[0]; NET.h1 = h[1]; NET.h2 = h[2]; float tm;
    size_t ok = fread(&tm, 4, 1, fp); NET.taumax = tm;
    ok += fread(NET.mean, 4, (size_t)h[0], fp); ok += fread(NET.isd, 4, (size_t)h[0], fp);
    size_t sz[6] = {(size_t)h[0] * h[1], (size_t)h[1], (size_t)h[1] * h[2], (size_t)h[2], (size_t)h[2] * h[3], (size_t)h[3]};
    float **pp[6] = {&NET.W1, &NET.b1, &NET.W2, &NET.b2, &NET.W3, &NET.b3};
    for (int i = 0; i < 6; i++) { *pp[i] = malloc(sz[i] * 4); if (fread(*pp[i], 4, sz[i], fp) != sz[i]) { fprintf(stderr, "short net\n"); exit(4); } }
    (void)ok; fclose(fp); NET.on = 1;
}
/* weights stored input-major: W[i*nout + o] */
static inline void layer(const float *restrict x, int ni, const float *restrict W, const float *restrict b, int no, float *restrict y, int act) {
#pragma clang fp contract(fast)
    float t[256];
    for (int o = 0; o < no; o++) t[o] = b[o];
    int i = 0;
    for (; i + 3 < ni; i += 4) {
        const float a0 = x[i], a1 = x[i+1], a2 = x[i+2], a3 = x[i+3];
        const float *w0 = W + (size_t)i * no, *w1 = w0 + no, *w2 = w1 + no, *w3 = w2 + no;
        for (int o = 0; o < no; o++) t[o] += a0 * w0[o] + a1 * w1[o] + a2 * w2[o] + a3 * w3[o];
    }
    for (; i < ni; i++) { const float a = x[i], *w = W + (size_t)i * no; for (int o = 0; o < no; o++) t[o] += a * w[o]; }
    if (act) for (int o = 0; o < no; o++) y[o] = 0.5f * (t[o] + sqrtf(t[o] * t[o] + 1.0f));
    else for (int o = 0; o < no; o++) y[o] = t[o];
}
static void net_eval(const float *f, float *o) {
    float x[NFEAT], y1[256], y2[256];
    for (int i = 0; i < NET.nin; i++) { x[i] = (f[i] - NET.mean[i]) * NET.isd[i]; if (x[i] > 6.f) x[i] = 6.f; if (x[i] < -6.f) x[i] = -6.f; }
    layer(x, NET.nin, NET.W1, NET.b1, NET.h1, y1, 1);
    layer(y1, NET.h1, NET.W2, NET.b2, NET.h2, y2, 1);
    layer(y2, NET.h2, NET.W3, NET.b3, 1 + NQN, o, 0);
}

/* features of an arbitrary state: base quantities recomputed from the atoms */
static void base_state(st_t *S, const par_t *P) {
    double s = exp(-S->tau), es = 1.0 / s, L = P->L, c43L = 4.0 / (3.0 * L);
    double W1 = s * S->pre1[S->nlo], Qm = S->Q2 * es * es;
    S->a0 = J2 + (double)S->nlo - c43L; S->a1 = -W1 / 3.0; S->a2 = (4.0 / 3.0) * Qm; S->a3 = c43L * es; S->a4 = 0.0;
    S->Y0 = S->a0 + S->a1 + S->a2 + S->a3;
    S->nc = lower_bound(S->xs, S->n, P->cap * es);
    root_mode(S, P, s, S->Y0, P->delta);
    double r0 = S->r0, Wr0 = s * S->pre1[S->k];
    double PrL = (r0 <= 2.0) ? 2.0 - c43L - r0 + r0 * r0 / 6.0 : 4.0 / (3.0 * r0) - c43L;
    double g0 = r0 * (1.0 - S->Y0) + 0.5 * r0 * r0 + ((double)S->k * r0 - Wr0) + PrL;
    double Ydot = -S->a1 + 2.0 * S->a2 + S->a3 + c43L * (es - 1.0);
    double xi = -(Ydot + g0); if (xi < 0.0) xi = 0.0;
    S->xi = xi / r0;
}
/* record: features of the state, target (filled later), z, features of the state with an atom of level z added */
static void train_record(const st_t *S0, const par_t *P, rng_t *r, float *rec) {
    static st_t T; static long cap = 0;
    if (cap < S0->n + 2) { cap = 2 * (S0->n + 2); T.xs = realloc(T.xs, (size_t)cap * 8); T.pre1 = realloc(T.pre1, (size_t)(cap + 1) * 8); T.pre2 = realloc(T.pre2, (size_t)(cap + 1) * 8); }
    double *x = T.xs, *p1 = T.pre1, *pp2 = T.pre2; T = *S0; T.xs = x; T.pre1 = p1; T.pre2 = pp2;
    memcpy(T.xs, S0->xs, (size_t)S0->n * 8); memcpy(T.pre1, S0->pre1, (size_t)(S0->n + 1) * 8);
    double s = exp(-T.tau);
    base_state(&T, P); features(&T, P, s, rec);
    double u = unif(r), z = P->L * unif(r); if (u < 0.6) z *= 0.2;
    double xa = z / s; long N = lower_bound(T.xs, T.n, xa);
    memmove(T.xs + N + 1, T.xs + N, (size_t)(T.n - N) * 8); T.xs[N] = xa;
    for (long j = T.n; j >= N; j--) T.pre1[j + 1] = T.pre1[j] + xa;
    T.n++; if (z <= 2.0) T.nlo++; else T.Q2 += 1.0 / (xa * xa);
    base_state(&T, P); features(&T, P, s, rec + NFEAT + 2);
    rec[NFEAT] = 0.f; rec[NFEAT + 1] = (float)z;
}
