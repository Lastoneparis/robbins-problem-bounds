// cert.cpp -- certified upper bounds of R1, Rc, K1, Kc on the leaves chosen by tree.c.   cert TERM nwx treefile...
// The leaves are rebuilt by bisection from the base cells, so that they tile the domain by construction.
// Every number that enters the result is an interval end or an upward-rounded sum of nonnegative terms (rounding mode upward throughout).
#include "ia.hpp"
#include "grid.h"
#include <vector>
#include <map>
#include <string>
#include <cstring>
#include <fstream>
#pragma STDC FENV_ACCESS ON
typedef std::vector<double> V;
static const double TH[] = {0, 0.35, 0.7, 1, 1.4, 2, 3, 4, 6, 8}; static const double YMAX = 300;
static int KIND, RAMP, NWX; static double TT; static I LL, L1, CAP; static const I L2(1.5), ONE(1.0);
struct Cell { double ua, ub, za, zb, da, db; int kase; double th; };
static I g(double y) { return y <= 2 ? ONE-I(y)/I(3.0) : I(4.0)/(I(3.0)*sq(I(y))); }
static I g(I y) { return mk(-g(y.h).n, g(-y.n).h); }                                                    // decreasing
static I psi(double y) { return KIND == 1 ? exp1(-y) : g(y); }
static I rfun(I z) { return KIND == 1 ? LL+iexp(-z)-ONE-z : q_(7, 3)-q_(4, 3)*z-CAP; }
static I pos(I a) { return imax(a, I(0.0)); }
// ---- transform ----------------------------------------------------------------------------------
struct FFT { int N, t; V wr, wi; std::vector<int> rv; double eps; };
static std::map<int, FFT> ffts;
static FFT &getfft(int N) { auto it = ffts.find(N); if (it != ffts.end()) return it->second; FFT &f = ffts[N]; f.N = N; f.t = 0; while ((1<<f.t) < N) f.t++; f.wr.resize(N/2); f.wi.resize(N/2); f.rv.resize(N); double mu = 0; I pi = I(2.0)*(I(PI2H)+mk(std::nextafter(PI2L, 0.0), std::nextafter(PI2L, 1.0)));
    for (int i = 0; i < N/2; i++) { int o = i; int quad = o/(N/4); o %= N/4; bool fl = o > N/8; int e = fl ? N/4-o : o; I a = pi*(I(2.0*e)/I((double)N)), s, c; sc0(a, s, c); if (fl) std::swap(s, c); if (quad) { I x = c; c = -s; s = x; } s = -s;       // exp(-2 pi i k/N)
        double wr = 0.5*(c.h-c.n), wi = 0.5*(s.h-s.n); f.wr[i] = wr; f.wi[i] = wi; I dr = I(wr)-c, di = I(wi)-s; double a1 = mx(dr.n, dr.h), a2 = mx(di.n, di.h); mu = mx(mu, std::sqrt(a1*a1+a2*a2)); }
    for (int i = 0; i < N; i++) { int r = 0; for (int j = 0; j < f.t; j++) if (i>>j&1) r |= 1<<(f.t-1-j); f.rv[i] = r; }
    // Higham, Accuracy and Stability, Thm 24.2, with unit roundoff 2^-52 (directed rounding): |error|_2 <= t eta/(1-t eta) |result|_2
    I u(std::ldexp(1.0, -52)), g4 = I(4.0)*u/(ONE-I(4.0)*u), eta = I(mu)+g4*(isqrt(I(2.0))+I(mu)), te = I((double)f.t)*eta; f.eps = (te/(ONE-te)).h; return f; }
static void fft(const FFT &f, double *ar, double *ai) { int N = f.N; for (int i = 0; i < N; i++) if (f.rv[i] > i) { std::swap(ar[i], ar[f.rv[i]]); std::swap(ai[i], ai[f.rv[i]]); }
    for (int l = 2; l <= N; l <<= 1) { int hf = l/2, st = N/l; for (int i = 0; i < N; i += l) for (int j = 0; j < hf; j++) { double wr = f.wr[j*st], wi = f.wi[j*st], x0 = ar[i+j+hf], x1 = ai[i+j+hf], x = x0*wr-x1*wi, y = x0*wi+x1*wr, u0 = ar[i+j], u1 = ai[i+j]; ar[i+j+hf] = u0-x; ai[i+j+hf] = u1-y; ar[i+j] = u0+x; ai[i+j] = u1+y; } } }
static double nrm2(const double *a, int n) { double s = 0; for (int i = 0; i < n; i++) s += a[i]*a[i]; return std::sqrt(s); }
static double maxrel = 0, mw = 0, mf = 0;                       // statistics on the size of the error terms
// S = sum of jumps j*dl, j = -Q..Q, with Poisson masses J[j+Q] (exact doubles).  X = m + S - ES.  Upper bounds:
// side 0: E X^+ with m <= mh; side 1: E X^- with m >= -mn_.  If t2: also E (X^-)^2.
static double law(const double *J, int Q, double dl, int N, int side, I m, double *t2) {
    static V ar, ai, xs, x2; if ((int)ar.size() < N) { ar.resize(N); ai.resize(N); xs.resize(N); x2.resize(N); }
    FFT &f = getfft(N); I M(0.0), S1(0.0); double J2 = 0; std::fill(ar.begin(), ar.begin()+N, 0.0); std::fill(ai.begin(), ai.begin()+N, 0.0);
    for (int k = -Q; k <= Q; k++) { double a = J[k+Q]; if (!(a >= 0)) die("mass"); if (k == 0 || a == 0) continue; ar[(k+N)%N] = a; M = M+I(a); S1 = S1+I(a)*I((double)k); J2 += a*a; }
    fft(f, ar.data(), ai.data());
    double sN = std::sqrt((double)N), e1 = f.eps*sN*std::sqrt(J2), u4 = std::ldexp(1.0, -50), D = e1+(M.h+M.n)+u4*(2*M.h+e1)+1e-290; if (D > 1e-3) die("exponent error"); double rho = iexpm1(I(D)).h;
    double r2 = 0; static const double E60 = 9e-27;                      // e^-60 < 9e-27
    for (int k = 0; k <= N/2; k++) { double re = ar[k]-M.h, im = ai[k], pr = 0, pi = 0, w2; if (re < -60) w2 = E60*E60; else { I e = exp1(re), s, c; sincos1(im, s, c); I x = e*c, y = e*s; pr = 0.5*(x.h-x.n); pi = 0.5*(y.h-y.n); I dx = x-I(pr), dy = y-I(pi); double a = mx(dx.n, dx.h), b = mx(dy.n, dy.h); w2 = a*a+b*b; }
        ar[k] = pr; ai[k] = -pi; r2 += w2; if (k && k < N/2) { ar[N-k] = pr; ai[N-k] = pi; r2 += w2; } }       // conjugate: inverse transform by the forward one
    double np = std::sqrt(nrm2(ar.data(), N)*nrm2(ar.data(), N)+nrm2(ai.data(), N)*nrm2(ai.data(), N)), rr = std::sqrt(r2), err = ((rho*(np+rr)+rr)*sN+f.eps*sN*np)/N+1e-290;       // l2 error of the law mod N
    fft(f, ar.data(), ai.data());
    double c0 = std::floor(S1.h), k0 = c0-N/2; I mp = m-I(dl)*S1; double s = 0, s2 = 0, iN = 1.0/N; long b = (long)k0; b = ((b%N)+N)%N;
    for (int i = 0; i < N; i++) { double x = side == 0 ? mp.h+dl*(k0+i) : mp.n+(-dl)*(k0+i); if (x < 0) x = 0; double p = ar[(b+i)&(N-1)]*iN; if (p < 0) p = 0; s += p*x; xs[i] = x; if (t2) { x2[i] = x*x; s2 += p*(x*x); } }
    // outside the window |T| >= H, T = S - ES in lattice units: (|m| + dl T)^j <= (|m| + dl H)^j e^{t(T-H)} when tH >= 2
    double H = N/2-2, am = mx(m.h, m.n)+dl*H, out = 0; static std::map<double, std::vector<V>> tab; auto &tb = tab[dl]; static double tl[16]; if (tb.empty()) { tb.resize(16); for (int i = 0; i < 16; i++) { double sv = 0.1*std::pow(1.35, i); tl[i] = std::ldexp(std::floor(sv*dl*1048576), -20); tb[i].resize(2*Q+1); for (int k = -Q; k <= Q; k++) tb[i][k+Q] = (exp1(tl[i]*k)-ONE-I(tl[i])*I((double)k)).h; } }
    for (int sg = 0; sg < 2; sg++) { double best = 0; for (int i = 0; i < 16; i++) { double t = std::ldexp(std::floor(0.1*std::pow(1.35, i)*dl*1048576), -20); if (-((-t)*H) < 2) continue; double e = 0; for (int k = -Q; k <= Q; k++) e += J[k+Q]*tb[i][(sg ? -k : k)+Q]; e += -t*H; if (e < best) best = e; } if (best > -5) die("window"); out += exp1(best).h; }
    s += err*nrm2(xs.data(), N)+am*out; double ad = err*nrm2(xs.data(), N)+am*out; if (ad > maxrel) maxrel = ad; if (am*out > mw) mw = am*out; if (ad-am*out > mf) mf = ad-am*out; if (getenv("DBG")) fprintf(stderr, "N %d eps %.2g J2 %.3g e1 %.2g rho %.2g np/sN %.3g rr %.2g x %.3g fft %.2g win %.2g\n", N, f.eps, std::sqrt(J2), e1, rho, np/sN, rr, nrm2(xs.data(),N), ad-am*out, am*out); if (t2) *t2 = s2+err*nrm2(x2.data(), N)+am*am*out; return s; }
// ---- weight ---------------------------------------------------------------------------------------
static double csup(const Cell &c) {
    double th = c.th, z = c.zb; if (th == 0) return 0; static std::map<std::pair<double, double>, std::pair<double, double>> mem; auto key = std::make_pair(KIND == 1 ? th : -th, z); auto it = mem.find(key); double up, dnm; I T(th);     // up >= int_0^z (e^{th(1-psi)}-1), -dnm <= int_z^inf (1-e^{-th psi})
    if (it != mem.end()) { up = it->second.first; dnm = it->second.second; }
    else { up = 0; dnm = 0; int n = 1500; double a = 0; for (int i = 0; i < n; i++) { double b = i == n-1 ? z : z*(i+1)/n; up += (I(b)-I(a)).h*mx(0, iexpm1(T*(ONE-psi(b))).h); a = b; }
        double y = z; while (y < 400) { double y2 = y+0.004*(y+0.3); I v = (I(y2)-I(y))*(ONE-iexp(-(T*psi(y2)))); dnm += mn(0, v.n); y = y2; } mem[key] = {up, dnm}; }
    double best = -1e300; I net(up+dnm);
    for (int e = 0; e < 2; e++) { I lu = exp1(e ? c.ub : c.ua)-ONE; lu = pos(lu); I v = lu*net; double vh = v.h;
        if (c.kase == 2) { double l08 = -L1.n, lof = -(L1*iexp(-I(e ? c.ub : c.ua))).n, sm = 0; int k = 200; if (lof > l08) lof = l08; double a = 0; auto add = [&](double a, double b) { I miss = imin(lu, pos(L1/I(b)-ONE)); if (b <= lof) miss = lu; I q = (I(b)-I(a))*pos(iexpm1(T*(ONE-psi(a))))*miss; sm += mn(0, q.n); };
            for (int i = 0; i < k; i++) { double b = i == k-1 ? lof : lof*(i+1)/k; if (b > a) add(a, b); a = b; } k = 400; for (int i = 0; i < k; i++) { double b = i == k-1 ? l08 : lof+(l08-lof)*(i+1)/k; if (b > l08) b = l08; if (b > a) add(a, b); a = b; } vh += sm; }
        if (vh > best) best = vh; }
    return best; }
static double weight(const Cell &c) {                               // upper bound of exp(-A - th r + c_th)
    I d(c.da), t(TT); double am = 1e300; if (c.kase == 0) { I a = L1*d+(L2-L1)*imin(d, t); return iexp(-a).h; }      // -min A
    for (int i = 0; i < 2; i++) { I u(i ? c.ub : c.ua); I a = c.kase == 1 ? L1*d : L1*u+L1*d+(L2-L1)*imin(d, pos(t-u)); am = mn(am, -a.n); }
    double e = -am+(-(I(c.th)*rfun(I(c.zb)))).h+csup(c); return exp1(e).h; }
// ---- the mean of Q over the cell --------------------------------------------------------------------
static I lev_hi(const Cell &c) { return c.kase == 1 ? L1 : L2; }
static I lev_lo(const Cell &c) { return c.kase == 1 ? L1 : (c.ub+c.db <= TT ? L2 : L1); }
// density of the excluded atoms at (u,d), later level l; increasing in u, d, l, decreasing in y
static I Dm(const Cell &c, I eu, I ed, I l, double y) { if (y == 0) return c.kase == 2 ? eu*ed-ONE : ed-ONE; I a = pos(imin(ed, l/I(y))-ONE); if (c.kase == 2) { I b = pos(imin(eu*ed, L1/I(y))-ONE), p = I(y)*ed; if (p.h < -L1.n) return b; if (-p.n < L1.h) return hull(a, b); } return a; }
static double Qsup(const Cell &c) {
    static V y, w, sd, yt; static std::vector<V> HA, HB; const int K = c.kase; const double th = c.th; I T(th);
    I ed0 = exp1(c.da), ed1 = exp1(c.db), eu0 = exp1(c.ua), eu1 = exp1(c.ub), l0 = pos(eu0*ed0-ONE), l1 = eu1*ed1-ONE, lam = hull(l0, l1), lhi = lev_hi(c), llo = lev_lo(c);
    double lm = 0.5*(l0.h+l1.h), sg = std::sqrt(0.6*lm+0.1), un = (sg+0.35)/(1+lm);
    // nodes in w (any increasing sequence containing 0 and 2 is allowed)
    w.clear(); w.push_back(0); double lowx = 2-9*un; if (lowx > 0.1) { for (int i = 1; i < 6; i++) w.push_back(lowx*i/6); w.push_back(lowx); } else lowx = 0; for (int i = 1; i < NWX; i++) w.push_back(2-(2-lowx)*std::pow(1-(double)i/NWX, 1.6)); int n2 = w.size(); w.push_back(2);
    { double W = 2+14*un+2*(K > 0)/(1+lm)+0.2/(1+lm); for (int i = 1; i <= NWX; i++) w.push_back(2+(W-2)*std::pow((double)i/NWX, 1.6)); }
    int nw = w.size(); for (int i = 1; i < nw; i++) if (!(w[i] > w[i-1])) die("w nodes"); if (w[n2] != 2 || w[nw-1] >= YMAX) die("w nodes 2");
    y.clear(); y.push_back(0); for (double a = 0.002; a < 0.2; a *= 1.15) y.push_back(a); for (double a = 0.2; a < 4; a += 0.02) y.push_back(a); for (double a = 4; a < YMAX; a *= 1.03) y.push_back(a); y.push_back(YMAX); y.insert(y.end(), w.begin()+1, w.end()); std::sort(y.begin(), y.end()); y.erase(std::unique(y.begin(), y.end()), y.end()); int nc = y.size()-1; if (y[nc] != YMAX) die("y nodes");
    sd.assign(nc, 0); std::vector<I> gy(nc+1); for (int i = 0; i <= nc; i++) gy[i] = g(y[i]);
    // sup density of the Poisson process on each y-cell, times the width; excluded densities
    V P1(nc+1), M1(nc+1); { V a1(nc), a2(nc), b1(nc), b2(nc);          // sup Def = sum_below a1 - sum_above a2(lower), inf Def = sum_below b1(lower) - sum_above b2
        for (int i = 0; i < nc; i++) { double a = y[i], b = y[i+1]; I dd = I(b)-I(a); double s = pos(ed1-imax(ONE, llo/I(b))).h;
            if (K) { double Y0 = -(I(a)*ed0).n, Y1 = (I(b)*ed1).h; double t = Y0 < c.zb ? iexp(T*(ONE-psi(mn(Y1, c.zb)))).h : iexp(-(T*psi(Y1))).h; double o = K == 1 ? (eu1*ed1-ed1).h : pos(eu1*ed1-imax(ed1, L1/I(b))).h; s += t*o; }
            sd[i] = s*dd.h; I dh = Dm(c, eu1, ed1, lhi, a), dl = Dm(c, eu0, ed0, llo, b); a1[i] = (dd*I(dh.h)*(ONE-gy[i+1])).h; a2[i] = (dd*I(-dl.n)*gy[i+1]).n; b1[i] = (dd*I(-dl.n)*(ONE-gy[i])).n; b2[i] = (dd*I(dh.h)*gy[i]).h; }
        double s = 0, t = 0; for (int i = 0; i <= nc; i++) { P1[i] = s; M1[i] = t; if (i < nc) { s += a1[i]; t += b1[i]; } } s = t = 0; for (int i = nc; i >= 0; i--) { P1[i] += s; M1[i] += t; if (i) { s += a2[i-1]; t += b2[i-1]; } } }     // P1 >= sup Def, M1 >= -inf Def
    // change of the mean by the tilt, on the scale of time u
    std::vector<I> p1, p0, pU; int nt = 0; I smin = inv(ed1), smax = inv(ed0);
    if (K && th > 0) { yt.clear(); for (double a = 0; a < 3; a += 0.01) yt.push_back(a); for (double a = 3; a < YMAX; a *= 1.015) yt.push_back(a); yt.push_back(YMAX); yt.push_back(c.za); yt.push_back(c.zb); std::sort(yt.begin(), yt.end()); yt.erase(std::unique(yt.begin(), yt.end()), yt.end()); nt = yt.size(); p1.assign(nt, I(0.0)); p0 = pU = p1;
        for (int i = 0; i < nt-1; i++) { double a = yt[i], b = yt[i+1]; I dd = I(b)-I(a); double eh = (a < c.zb ? iexpm1(T*(ONE-psi(b))) : iexpm1(-(T*psi(b)))).h, el = -(b <= c.za ? iexpm1(T*(ONE-psi(a))) : iexpm1(-(T*psi(a)))).n; I m1 = K == 1 ? eu1-ONE : pos(eu1-imax(ONE, L1/I(b))), m0 = K == 1 ? pos(eu0-ONE) : (a > 0 ? pos(eu0-imax(ONE, L1/I(a))) : I(0.0));
            I E = mk(el, eh), M = mk(-m0.n, m1.h), G = g(hull(smin*I(a), smax*I(b))), R = dd*(E*M), t1 = R*(ONE-G), t0 = -(R*G); p1[i+1] = p1[i]+t1; p0[i] = t0; pU[i] = hull(t1, t0); }
        for (int i = nt-2; i >= 0; i--) p0[i] = p0[i]+p0[i+1]; }                                  // p1: sums below a node, p0: sums above, pU: single cells
    // ramps: any r1, r2 >= c
    double r1 = lm+4.0/3, r2 = lm+1; if (r1 < CAP.h) r1 = CAP.h; if (r2 < CAP.h) r2 = CAP.h; I H1 = I(2.0)*isqrt(CAP*I(r1)), H2 = I(2.0)*isqrt(CAP*I(r2));
    // lattice masses
    double dl = lm < 60 ? 1.0/32 : lm < 400 ? 1.0/16 : 1.0/8; int q1 = (int)(1/dl), Q = q1+2; double var = l1.h*0.05; for (int i = 0; i < nc; i++) { double x = mx(1-gy[i+1].h, gy[i].h); if (y[i] >= w[nw-1]) x = gy[i].h; var += sd[i]*x*x; } double half = 10*std::sqrt(var)+6; int N = 128; while (N < 2*half/dl) N <<= 1;
    HA.assign(nw, V()); HB.assign(nw, V()); std::vector<V> ma(nc, V(6)); std::vector<int> ka(nc), kb(nc);
    auto split = [&](I x, double mass, double *o) -> int { double mid = 0.5*(x.h-x.n), r = std::floor(mid+0.5); if (-x.n < r && x.h > r) { o[0] = mass*mx(0, r+x.n); o[1] = mass; o[2] = mass*mx(0, x.h-r); return (int)r-1; } double k = std::floor(-x.n); if (x.h > k+1) die("split"); o[0] = mass*mn(1, (k+1)+x.n); o[1] = mass*mn(1, x.h-k); o[2] = 0; return (int)k; };
    for (int i = 0; i < nc; i++) { I g0 = gy[i], g1 = gy[i+1], gm = g(I(0.5)*(I(y[i])+I(y[i+1]))); double hi = sd[i]*0.5, lo = sd[i]*mn(1, (ONE-(gm-g1)/mk(mx(1e-300, -(g0-g1).n), mx(1e-300, (g0-g1).h))).h); if (lo < hi) lo = hi; ka[i] = split(g0*I((double)q1), hi, &ma[i][0]); kb[i] = split(g1*I((double)q1), lo, &ma[i][3]); }
    double far = (l1*q_(4, 900)*I((double)q1)).h;                       // atoms above 300: jumps -g, spread to 0 and -dl
    auto put = [&](V &h, int i) { for (int q = 0; q < 3; q++) { int a = ka[i]+q, b = kb[i]+q; if (a >= 0 && a <= q1+1) h[a] += ma[i][q]; else if (ma[i][q] > 0) die("lattice"); if (b >= 0 && b <= q1+1) h[b] += ma[i][q+3]; else if (ma[i][q+3] > 0) die("lattice"); } };
    std::vector<int> yi(nw); { int i = 0; for (int j = 0; j < nw; j++) { while (y[i] < w[j]) i++; if (y[i] != w[j]) die("node"); yi[j] = i; } }
    { V h(q1+2, 0.0); int i = 0; for (int j = 0; j < nw; j++) { while (i < yi[j]) put(h, i++); HB[j] = h; } std::fill(h.begin(), h.end(), 0.0); i = nc; for (int j = nw-1; j >= 0; j--) { while (i > yi[j]) put(h, --i); HA[j] = h; } }
    I z0 = I(c.za)/ed1, z1 = I(c.zb)/ed0; V J(2*Q+1); double tot = 0;
    double tup = 0, tlo = 0; if (K && th > 0) { I e3 = I(YMAX)*sq(I(YMAX)); tup = KIND == 2 ? (eu1*T*q_(16, 27)/e3*sq(ed1)).h : (eu1*T*exp1(-YMAX)).h; tlo = KIND == 2 ? (eu1*T*q_(4, 900)).h : tup; }        // atoms above 300 at time u: upper and -(lower) part
    for (int j = 0; j < nw; j++) { double W = w[j]; I b = I(W)-q_(4, 3)-g(W)+lam*(I(W)-I(2.0)); double mu_s = b.h+M1[yi[j]], mu_n = b.n+P1[yi[j]];              // mu_s >= sup mean, mu_n >= -inf mean
        if (K) { mu_s += (-g(z1)).h+(-z0.n < W ? 1 : 0); mu_n += g(z0).h-(z1.h < W ? 1 : 0); }
        if (K && th > 0) { double X0 = -(I(W)*ed0).n, X1 = (I(W)*ed1).h; int a = std::upper_bound(yt.begin(), yt.end(), X0)-yt.begin()-1, e = std::lower_bound(yt.begin(), yt.end(), X1)-yt.begin(); if (a < 0) a = 0; if (e > nt-1) e = nt-1; if (e < a) e = a; I ts = p1[a]+p0[e]; for (int q = a; q < e; q++) ts = ts+pU[q]; mu_s += ts.h+tup; mu_n += ts.n+(X1 > YMAX ? tlo : 0); }
        std::fill(J.begin(), J.end(), 0.0); for (int k = 0; k <= q1+1; k++) { J[Q-k] += HA[j][k]; J[Q+q1-k] += HB[j][k]; } J[Q-1] += far; J[Q] = 0;
        for (int side = 0; side < 2; side++) { if (side == 0 ? (j > n2 || j == 0) : j < n2) continue; I m; double len, t2 = 0; bool last = side == 1 && j == nw-1;
            if (side == 0) { len = (I(W)-I(w[j-1])).h; double sh = 0; if (RAMP) sh = (CAP-pos(H1-I(r1)*(I(2.0)-I(w[j-1])))).h; double v = mu_s+sh; m = I(v); }
            else { len = last ? 0 : (I(w[j+1])-I(W)).h; double sh = 0; if (RAMP) sh = (CAP+(last ? I(0.0) : pos(H2-I(r2)*(I(w[j+1])-I(2.0))))).n; double v = mu_n+sh; m = I(-v); }
            double v = law(J.data(), Q, dl, N, side, m, last ? &t2 : nullptr); tot += len*v; if (last) tot += 0.5*t2; } }
    return tot; }
static double tot = 0; static long nl = 0;
static double volume(const Cell &c) { double d = (I(c.db)-I(c.da)).h; return c.kase == 0 ? d : (I(c.ub)-I(c.ua)).h*(I(c.zb)-I(c.za)).h*d; }
static void rec(Cell c, std::istream &in) { std::string s; if (!(in >> s)) die("tree ends"); int k = atoi(s.c_str()+1); if (s[0] == 'L') { if (k < 0 || k > 9) die("exponent"); c.th = c.kase ? TH[k] : 0; tot += weight(c)*Qsup(c)*volume(c); nl++; return; }
    if (s[0] != 'S') die("token"); Cell a = c, b = c; double *lo = k == 0 ? &c.ua : k == 1 ? &c.za : &c.da, *hi = k == 0 ? &c.ub : k == 1 ? &c.zb : &c.db; double m = 0.5*(*lo+*hi); if (!(*lo < m && m < *hi)) die("bisection"); if (k == 0) a.ub = b.ua = m; else if (k == 1) a.zb = b.za = m; else a.db = b.da = m; rec(a, in); rec(b, in); }
#ifndef NOMAIN
int main(int argc, char **v) { ia_init(); std::string t = v[1]; if (t == "point") {      // point KIND ramp TT kase th ua ub za zb da db nwx : one cell, for tests
        L1 = q_(4, 5); CAP = q_(3, 10); LL = q_(22202, 10000); KIND = atoi(v[2]); RAMP = atoi(v[3]); TT = atof(v[4]); Cell c = {atof(v[7]), atof(v[8]), atof(v[9]), atof(v[10]), atof(v[11]), atof(v[12]), atoi(v[5]), atof(v[6])}; NWX = atoi(v[13]); double q = Qsup(c), w = weight(c); printf("Q %.12f weight %.12g err %.2g\n", q, w, maxrel); return 0; }
    bool kept = t[0] == 'K'; bool rc = t[1] == 'c'; KIND = kept && rc ? 1 : 2; RAMP = rc; TT = rc ? 7 : 5; NWX = atoi(v[2]); L1 = q_(4, 5); CAP = q_(3, 10); LL = q_(22202, 10000);
    { I x = I(UP08)-L1, y = L1-I(DN08); if (x.lo() < 0 || y.lo() < 0) die("0.8"); I e = I(UPE(TT))-I(TT)-q_(7, 10); if (e.lo() < 0) die("end time"); I cl = q_(8, 3)-exp1(-2.0)-LL, c2 = q_(5, 3)-q_(1, 6)/(ONE-exp1(-0.5))*LL; if (cl.lo() < CAP.h || c2.lo() < CAP.h) die("cap"); }
    std::map<int, int> seen; Base b; int part = 0, np = 1; if (const char *e = getenv("PART")) sscanf(e, "%d/%d", &part, &np);
    for (int a = 3; a < argc; a++) { std::ifstream in(v[a]); std::string s; int i; while (in >> s) { if (s != "C" || !(in >> i)) die("base token"); if (!base(kept, TT, i, &b)) die("base index"); if (seen[i]++) die("base cell twice"); Cell c = {b.ua, b.ub, b.za, b.zb, b.da, b.db, b.kase, 0};
            if (i%np != part) { std::getline(in, s); continue; } double before = tot; rec(c, in); if (getenv("VERB")) printf("cell %d %.9g\n", i, tot-before); } }
    int n = 0; while (base(kept, TT, n, &b)) n++; if ((int)seen.size() != n) die("base cells missing");
    printf("%s part %d/%d certified upper %.17g (%a) leaves %ld base %d largest error terms: transform %.2g window %.2g\n", t.c_str(), part, np, tot, tot, nl, n, mf, mw); return 0; }
#endif
