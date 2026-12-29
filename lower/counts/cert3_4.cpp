// cert2.cpp -- certified upper bounds of K1' and K1^c with counts in two bands, on the leaves chosen by tree2.c.   cert2 K1|Kc nwx treefile...
// Rounding mode upward throughout; every number entering the result is an interval end or an upward-rounded sum of nonnegative terms.
#include "ia.hpp"
#include "grid.h"
#include <vector>
#include <map>
#include <string>
#include <cstring>
#include <fstream>
#include <sstream>
#pragma STDC FENV_ACCESS ON
typedef std::vector<double> V;
static const int NTH = 13, MQ = 64; static const double TH2[NTH] = {0, 0.2, 0.4, 0.7, 1, 1.4, 2, 3, 4, 6, 8, 11, 15}, YMAX = 300, B3 = 0.35;     // the doubles themselves are the exponents
static int KIND, RAMP, NWX, NS = 4, NSU = 4, NSZ = 4, NSD = 6; static double TT; static I LL, L1, CAP, D43, D13; static const I L2(1.5), ONE(1.0), ZERO(0.0), TWO(2.0);
struct Cell { double ua, ub, za, zb, da, db; int kase; };
struct Leaf { int mode, th, m3, mx; std::string s; };
static I g(double y) { return y <= 2 ? ONE-I(y)/I(3.0) : I(4.0)/(I(3.0)*sq(I(y))); }
static I g(I y) { return mk(-g(y.h).n, g(-y.n).h); }
static I psi(double y) { return KIND == 1 ? exp1(-y) : g(y); }
static I rfun(I z) { return KIND == 1 ? LL+iexp(-z)-ONE-z : q_(7, 3)-q_(4, 3)*z-CAP; }
static I pos(I a) { return imax(a, ZERO); }
static I half(I a) { return I(0.5*a.n, 0.5*a.h, 0); }
// ---- tables: f = e^{-th psi} increasing in y.  T0 = int_0^Y f, X1 = int_0^Y y f, D = int_Y^inf (1-f), G1 = int_0^Y y(1-f), G2 = int_Y^inf (1-f)/y^2 (Y>=2)
static const int N1 = 1000, N2 = 2600; static double Yn[N1+N2+1]; static std::vector<I> T0[NTH], X1[NTH], D0[NTH], G1[NTH], G2[NTH];
struct Q5 { I a[5]; };
static Q5 piece(int t, double a, double b, int what) {              // integrals over [a,b], b-a small: midpoint rule with the bound h^3/24 sup|second derivative|
    I T(TH2[t]), A(a), B(b), h = B-A, h3 = h*h*h/I(24.0); double md = 0.5*(a+b); I m(md), dev = B-m-(m-A); double dv = mx(dev.n, dev.h); if (dv > 1e-12*(1+b)) die("midpoint"); I f = iexp(-(T*psi(md))), u = ONE-f; if (u.lo() < 0) u.n = 0;
    double p0, p1, p2; if (KIND == 1) { p0 = p1 = p2 = exp1(-a).h; } else if (b <= 2) { p0 = 1; p1 = 0.3334; p2 = 0; } else { I ia = inv(A); p0 = (D43*sq(ia)).h; p1 = (I(8.0)/I(3.0)*sq(ia)*ia).h; p2 = (I(8.0)*sq(sq(ia))).h; }
    I F = iexp(-(T*psi(b))); double fm = mn(1, F.h); I f1 = T*I(p1)*I(fm), f2 = (T*T*sq(I(p1))+T*I(p2))*I(fm); auto pm = [&](I v, I s) { double e = (h3*s).h+1e-12*h.h*dv; return I(v.n+e, v.h+e, 0); }; Q5 r; for (int i = 0; i < 5; i++) r.a[i] = ZERO;
    if (what&1) r.a[0] = pm(h*f, f2); if (what&2) r.a[1] = pm(h*f*m, TWO*f1+B*f2); if (what&4) r.a[2] = pm(h*u, f2); if (what&8) r.a[3] = pm(h*u*m, TWO*f1+B*f2);
    if (what&16) { I ia = inv(A), i2 = sq(ia); r.a[4] = pm(h*u/sq(m), f2*i2+I(4.0)*f1*i2*ia+I(6.0)*T*I(p0)*i2*i2); } return r; }
static void tables() { for (int i = 0; i <= N1; i++) Yn[i] = 2.0*i/N1; Yn[N1] = 2; for (int i = 1; i <= N2; i++) Yn[N1+i] = 2*std::exp(.004*i);
    for (int t = 0; t < NTH; t++) { int n = N1+N2+1; T0[t].assign(n, ZERO); X1[t] = D0[t] = G1[t] = G2[t] = T0[t]; double Y = Yn[n-1]; if (KIND == 2) { I x = I(TH2[t])*D43/I(Y); D0[t][n-1] = mk((x*I(1-1e-6)).lo(), x.h); I x3 = x/sq(I(Y))/I(3.0); G2[t][n-1] = mk(0, x3.h); } else { D0[t][n-1] = G2[t][n-1] = mk(0, 1e-200); }
        std::vector<Q5> P(n-1); for (int i = 0; i < n-1; i++) P[i] = piece(t, Yn[i], Yn[i+1], i < N1 ? 15 : 28);
        for (int i = 0; i < n-1; i++) { T0[t][i+1] = T0[t][i]+P[i].a[0]; X1[t][i+1] = X1[t][i]+P[i].a[1]; G1[t][i+1] = G1[t][i]+P[i].a[3]; } for (int i = n-2; i >= 0; i--) { D0[t][i] = D0[t][i+1]+P[i].a[2]; G2[t][i] = G2[t][i+1]+P[i].a[4]; } } }
static int cellof(double Y) { int i; if (Y <= 2) i = (int)(Y*(N1/2)); else i = N1+(int)(std::log(Y/2)/.004); if (i > N1+N2-1) i = N1+N2-1; if (i < 0) i = 0; while (i > 0 && Yn[i] > Y) i--; while (i < N1+N2-1 && Yn[i+1] < Y) i++; if (!(Yn[i] <= Y && Y <= Yn[i+1])) die("table range"); return i; }
static I at(int t, int w, double Y) { int i = cellof(Y); if ((w < 2 && Y > 2) || (w == 4 && Y < 2)) die("table use"); I p = Y > Yn[i] ? piece(t, Yn[i], Y, 1<<w).a[w] : ZERO; switch (w) { case 0: return T0[t][i]+p; case 1: return X1[t][i]+p; case 2: return D0[t][i]-p; case 3: return G1[t][i]+p; default: return G2[t][i]-p; } }
static I at(int t, int w, I Y) { I a = at(t, w, -Y.n); if (-Y.n == Y.h) return a; return hull(a, at(t, w, Y.h)); }          // all cumulatives are monotone
static I eth[NTH];
// int_0^{4/5} e^{th h} min(e^u-1, l1/y-1) y^j dy
static I miss(int t, double u, int j) { static std::map<std::pair<double, int>, I> mem; auto k = std::make_pair(u, 2*t+j); auto it = mem.find(k); if (it != mem.end()) return it->second; I E = exp1(u), lam = pos(E-ONE); if (u <= 0) return mem[k] = ZERO; I lo = L1/E; double b0 = lo.h, a0 = lo.lo(), top = -L1.n; I s = at(t, j, a0)*lam;            // (0,lo): the minimum is lam; table
    s = s+mk(0, ((I(b0)-I(a0))*lam*(j ? I(b0) : ONE)).h); const int n = 1200; double a = b0, q = std::pow(top/b0, 1.0/n); I fa = iexp(-(I(TH2[t])*psi(a)));                    // then exact integrals of l1/y-1 or l1-y, f between its end values
    for (int i = 0; i < n && a < top; i++) { double b = i == n-1 ? top : a*q; if (b > top) b = top; if (b <= a) continue; I fb = iexp(-(I(TH2[t])*psi(b))), d = I(b)-I(a), w = pos(j ? d*(L1-half(I(a)+I(b))) : L1*ilog(I(b)/I(a))-d); s = s+hull(fa, fb)*w; a = b; fa = fb; } s.h += 1e-15; s = eth[t]*s; mem[k] = s; return s; }
// ---- transform (as in cert.cpp) ---------------------------------------------------------------------
struct FFT { int N, t; V wr, wi; std::vector<int> rv; double eps; };
static std::map<int, FFT> ffts;
static FFT &getfft(int N) { auto it = ffts.find(N); if (it != ffts.end()) return it->second; FFT &f = ffts[N]; f.N = N; f.t = 0; while ((1<<f.t) < N) f.t++; f.wr.resize(N/2); f.wi.resize(N/2); f.rv.resize(N); double mu = 0; I pi = TWO*(I(PI2H)+mk(std::nextafter(PI2L, 0.0), std::nextafter(PI2L, 1.0)));
    for (int i = 0; i < N/2; i++) { int o = i; int quad = o/(N/4); o %= N/4; bool fl = o > N/8; int e = fl ? N/4-o : o; I a = pi*(I(2.0*e)/I((double)N)), s, c; sc0(a, s, c); if (fl) std::swap(s, c); if (quad) { I x = c; c = -s; s = x; } s = -s;
        double wr = 0.5*(c.h-c.n), wi = 0.5*(s.h-s.n); f.wr[i] = wr; f.wi[i] = wi; I dr = I(wr)-c, di = I(wi)-s; double a1 = mx(dr.n, dr.h), a2 = mx(di.n, di.h); mu = mx(mu, std::sqrt(a1*a1+a2*a2)); }
    for (int i = 0; i < N; i++) { int r = 0; for (int j = 0; j < f.t; j++) if (i>>j&1) r |= 1<<(f.t-1-j); f.rv[i] = r; }
    I u(std::ldexp(1.0, -52)), g4 = I(4.0)*u/(ONE-I(4.0)*u), eta = I(mu)+g4*(isqrt(TWO)+I(mu)), te = I((double)f.t)*eta; f.eps = (te/(ONE-te)).h; return f; }
static void fft(const FFT &f, double *ar, double *ai) { int N = f.N; for (int i = 0; i < N; i++) if (f.rv[i] > i) { std::swap(ar[i], ar[f.rv[i]]); std::swap(ai[i], ai[f.rv[i]]); }
    for (int l = 2; l <= N; l <<= 1) { int hf = l/2, st = N/l; for (int i = 0; i < N; i += l) for (int j = 0; j < hf; j++) { double wr = f.wr[j*st], wi = f.wi[j*st], x0 = ar[i+j+hf], x1 = ai[i+j+hf], x = x0*wr-x1*wi, y = x0*wi+x1*wr, u0 = ar[i+j], u1 = ai[i+j]; ar[i+j+hf] = u0-x; ai[i+j+hf] = u1-y; ar[i+j] = u0+x; ai[i+j] = u1+y; } } }
static double nrm2(const double *a, int n) { double s = 0; for (int i = 0; i < n; i++) s += a[i]*a[i]; return std::sqrt(s); }
static double stF = 0, stW = 0; static int WI=-1; static const int FIX2=1; static std::vector<double> SUBV;
// ---- weights without the factor exp(-area after u) ----------------------------------------------------
struct Vec { int a, j; };
static double e3of(const Cell &c, int mode) { return mode ? mn(2, c.zb+B3) : c.zb; }
// upper bounds of the weights averaged over (u,zeta); tail: weight and first moment of the count vectors outside a <= mx, j <= m3
static void weights(const Cell &c, int t, int mode, int m3, int mxa, V &W, double *tail, int amin = 0) {      // amin: for j > m3 only a >= amin is possible
    I T(TH2[t]); int nu = c.ub > c.ua ? NS : 1, nz = c.zb > c.za ? NS : 1; W.assign(mode ? (m3+1)*(mxa+1) : 1, 0); if (tail) tail[0] = tail[1] = 0; double e3 = e3of(c, mode); I io3 = mode ? at(t, 0, e3) : ZERO; double inz = (I(1.0)/I((double)nu*nz)).h;
    for (int a = 0; a < nu; a++) { double u0 = a ? c.ua+(c.ub-c.ua)*a/nu : c.ua, u1 = a == nu-1 ? c.ub : c.ua+(c.ub-c.ua)*(a+1)/nu; I l0 = pos(exp1(u0)-ONE), l1 = pos(exp1(u1)-ONE); double fu = nu > 1 ? ((I(u1)-I(u0))/(I(c.ub)-I(c.ua))).h : 1;
        for (int b = 0; b < nz; b++) { if (WI >= 0 && a*nz+b != WI) continue; double z0 = b ? c.za+(c.zb-c.za)*b/nz : c.za, z1 = b == nz-1 ? c.zb : c.za+(c.zb-c.za)*(b+1)/nz; double fz = nz > 1 ? ((I(z1)-I(z0))/(I(c.zb)-I(c.za))).h : 1, fr = fu*fz; I er = -(T*rfun(I(z1)));
            if (!mode) { I g0 = eth[t]*at(t, 0, z1)-I(z1)-at(t, 2, z1); I e0 = l0*g0, e1 = l1*g0; if (c.kase == 2) { e0 = e0-miss(t, u0, 0); e1 = e1-miss(t, u1, 0); } W[0] += fr*exp1((er+imax(e0, e1)).h).h; continue; }
            I m = l1*eth[t]*at(t, 0, z1); if (c.kase == 2) m = m-miss(t, u1, 0); double mi = mx(0, m.h), mo = (l1*(io3-at(t, 0, z0))).h; if (mo < 0) mo = 0;
            double e = fr*exp1((er-l0*(I(e3)+at(t, 2, e3))).h).h; V pa(mxa+2), pj(m3+2); pa[0] = pj[0] = 1; for (int k = 1; k <= mxa+1; k++) pa[k] = pa[k-1]*mi/k; for (int k = 1; k <= m3+1; k++) pj[k] = pj[k-1]*mo/k;
            for (int j = 0; j <= m3; j++) for (int k = 0; k <= mxa; k++) W[j*(mxa+1)+k] += e*pa[k]*pj[j];
            if (tail) { auto geo = [&](double top, double m, int n) { I q = I(m)/I(n+2.0); if (q.h >= 0.9) die("tail of the counts"); return (I(top)*inv(ONE-q)).h; };      // sum_{k>n} m^k/k!, top = m^{n+1}/(n+1)!
                double ta = geo(pa[mxa+1], mi, mxa), tj = geo(pj[m3+1], mo, m3), ea = exp1(mi).h, ej = exp1(mo).h; double ta1 = mi*(pa[mxa]+ta), tj1 = mo*(pj[m3]+tj);   // sum_{k>n} k m^k/k! = m sum_{k>=n}
                (void)ea; double eb = ta, eb1 = ta1; for (int k = amin; k <= mxa; k++) { eb += pa[k]; eb1 += k*pa[k]; } tail[0] += e*(ta*ej+eb*tj); tail[1] += e*(ta1*ej+ta*mo*ej+eb1*tj+eb*tj1); } } } (void)inz; }
// ---- quantiles: doubles qU with P_p(Y <= qU[i]) >= i/MQ, qL with P_p(Y <= qL[i]) <= i/MQ, density ~ e^{-th psi} rho_u on (y0,y1)
static void quant(int kase, int t, double u, double y0, double y1, double *q, bool up) { const int n = 800; static double y[n+1]; static I lo[n+1], hi[n+1]; I lam = pos(exp1(u)-ONE); auto dens = [&](double x) { I r = ONE; if (kase == 2 && x < L1.h) { if (x <= 0 || u == 0) r = x < L1.lo() ? ZERO : mk(0, 1); else r = pos(ONE-pos(L1/I(x)-ONE)/lam); } return r*iexp(-(I(TH2[t])*psi(x))); };
    for (int i = 0; i <= n; i++) y[i] = i == n ? y1 : y0+(y1-y0)*i/n; I f = dens(y[0]); lo[0] = hi[0] = ZERO; for (int i = 0; i < n; i++) { I f2 = dens(y[i+1]), d = I(y[i+1])-I(y[i]); lo[i+1] = lo[i]+d*mk(mx(0, f.lo()), mx(0, f.lo())); hi[i+1] = hi[i]+d*I(mx(0, f2.h)); f = f2; }     // lower and upper masses; density increasing
    // F(y_i) in [lo_i/(lo_i+hi rest), hi_i/(hi_i+lo rest)]
    int k = up ? 0 : n; if (up) { q[0] = y0; for (int j = 1; j <= MQ; j++) { while (k < n) { double L = lo[k].lo(), R = (hi[n]-hi[k]).h; if (L > 0 && (I(L)*I((double)MQ-j)-I(j*1.0)*I(mx(R, 0))).lo() >= 0) break; k++; } q[j] = y[k]; } q[MQ] = y1; }
    else { q[MQ] = y1; for (int j = MQ-1; j >= 0; j--) { while (k > 0) { double H = hi[k].h, R = (lo[n]-lo[k]).lo(); if (R > 0 && (I(H)*I((double)MQ-j)-I(j*1.0)*I(R)).h <= 0) break; k--; } q[j] = y[k]; } q[0] = y0; } }
// range of the mean of Z_2 (banded atoms excluded, kept atom included)
static I lev_lo(const Cell &c) { return c.kase == 1 ? L1 : (c.ub+c.db <= TT ? L2 : L1); }
static I lev_hi(const Cell &c) { return c.kase == 1 ? L1 : L2; }
static I meanA(const Cell &c, int t, int mode, double e3) { int nu = c.ub > c.ua ? 2 : 1, nz = c.zb > c.za ? 2 : 1, nd = c.db > c.da ? 2 : 1; double An = -1e300, Ah = -1e300; I lh = lev_hi(c), ll = lev_lo(c); bool mid = c.kase == 2; auto sp = [](double a, double b, int i, int n) { return i == 0 ? a : i == n ? b : a+(b-a)*i/n; };
    for (int e = 0; e < nd; e++) { I E0 = exp1(sp(c.da, c.db, e, nd)), E1 = exp1(sp(c.da, c.db, e+1, nd)), s1 = inv(E0), s0 = inv(E1), X0 = TWO*E0, X1_ = TWO*E1, gb = at(t, 4, X0.lo() < 2 ? I(2.0) : X0), gc = at(t, 4, X1_), G0 = at(t, 3, X0), G11 = at(t, 3, X1_);
        for (int b = 0; b < nz; b++) { double z0 = sp(c.za, c.zb, b, nz), z1 = sp(c.za, c.zb, b+1, nz), x0 = mode ? e3 : z0, x1 = mode ? e3 : z1; I gh = G11-at(t, 3, x0), gl = pos(G0-at(t, 3, x1));
            for (int a = 0; a < nu; a++) { double u0 = sp(c.ua, c.ub, a, nu), u1 = sp(c.ua, c.ub, a+1, nu); I l0 = pos(exp1(u0)-ONE), l1 = pos(exp1(u1)-ONE), S = sq(L1), h0 = half(S)*pos(ONE-exp1(-u0)), h1 = half(S)*pos(ONE-exp1(-u1)); I six(6.0);
                I hi = D13+D13*I(z1)*s1-sq(ll)/six*pos(ONE-s1), lo = D13+D13*I(z0)*s0-sq(lh)/six*pos(ONE-s0);
                if (mode) { hi = hi-s0*l0*sq(I(x0))/six; lo = lo-s1*l1*sq(I(x1))/six; }
                else { I p1 = pos(eth[t]*at(t, 1, z1)-half(sq(I(z1)))), p0 = pos(eth[t]*at(t, 1, z0)-half(sq(I(z0)))), m1 = mid ? miss(t, u1, 1)-h1 : ZERO, m0 = mid ? miss(t, u0, 1)-h0 : ZERO; if (mid) { if (m0.n > 0) m0.n = 0; } 
                    hi = hi+s1*D13*pos(l1*p1-mk(mx(0, m0.lo()), mx(0, m0.lo()))); lo = lo+s0*D13*pos(l0*p0-I(mx(0, m1.h))); if (mid) { hi = hi-s0*h0*D13; lo = lo-s1*h1*D13; } }
                hi = hi-s0*l0*gl*D13; lo = lo-s1*l1*gh*D13; hi = hi+l1*D43*sq(E1)*gb; lo = lo+l0*D43*sq(E0)*gc; Ah = mx(Ah, hi.h); An = mx(An, lo.n); } } } return I(An, Ah, 0); }
// int_a^b (e^d - max(1,l/y))^+ dy, lower bound for the density at (ed,l); a < b
static I newint(I ed, I l, double a, double b) { I p = l/ed, A = imax(I(a), p), B(b); if (A.h >= b) return mk(0, mx(0, (ed*(B-A)).h)); I s = ed*(B-A); if (l.lo() >= b) return pos(s-l*ilog(B/A)); if (a >= l.h) return s-(B-A); I m = imin(imax(l, A), B); return pos(s-l*ilog(m/A)-(B-m)); }
struct Law { V P, F, R; double v0; double add, add2, er; };           // cumulative tables on the points v0+dl i
// sum over the vectors v (weights Wk) of the mean of Q, times the mean over d of exp(-area)
static double Qv(const Cell &c, int t, int mode, const std::vector<Vec> &vv, const V &Wk, double *C0) {
    const double th = TH2[t]; I T(th), ed0 = exp1(c.da), ed1 = exp1(c.db), eu0 = exp1(c.ua), eu1 = exp1(c.ub), l0 = pos(eu0*ed0-ONE), l1 = eu1*ed1-ONE, lhi = lev_hi(c), llo = lev_lo(c), sq0 = inv(ed1), sq1 = inv(ed0); const int K = c.kase; double e3 = e3of(c, mode); double xa = mode ? e3 : c.za; bool wide = c.db > c.da;
    double lm = 0.5*(l0.h+l1.h), sg = std::sqrt(0.6*lm+0.1), un = (sg+0.35)/(1+lm); static const double RF1 = getenv("RF1") ? atof(getenv("RF1")) : 1, RF2 = getenv("RF2") ? atof(getenv("RF2")) : 1; double r1 = RF1*(lm+4.0/3), r2 = RF2*(lm+1); if (r1 < CAP.h) r1 = CAP.h; if (r2 < CAP.h) r2 = CAP.h; I H1 = TWO*isqrt(CAP*I(r1)), H2 = TWO*isqrt(CAP*I(r2));
    double qU[2][MQ+1], qL[2][MQ+1]; if (mode) { quant(K, t, c.ua, 0, c.zb, qU[0], true); quant(K, t, c.ub, 0, c.za, qL[0], false); quant(1, t, c.ua, c.zb, e3, qU[1], true); quant(1, t, c.ub, c.za, e3, qL[1], false); }
    // nodes
    V w; w.push_back(0); double lowx = 2-9*un; if (lowx > 0.1) { w.push_back(lowx/2); w.push_back(lowx); } else lowx = 0; for (int i = 1; i < NWX; i++) w.push_back(2-(2-lowx)*std::pow(1-(double)i/NWX, 1.6)); w.push_back(2); double WE = 2+14*un+2.2/(1+lm); for (int i = 1; i <= NWX; i++) w.push_back(2+(WE-2)*std::pow((double)i/NWX, 1.6));
    static const int NR = getenv("NRA") ? atoi(getenv("NRA")) : 8; if (RAMP) for (int i = 1; i <= NR; i++) { double a = 2*std::sqrt(CAP.h/r1)*i/NR, b = 2*std::sqrt(CAP.h/r2)*i/NR; if (a < 1.99) w.push_back(2-a); if (b < WE-2.01) w.push_back(2+b); }
    double ed[2][2]; int ne = mode ? 2 : 1; ed[0][0] = (I(c.za)*sq0).lo(); ed[0][1] = (I(c.zb)*sq1).h; ed[1][0] = (I(e3)*sq0).lo(); ed[1][1] = (I(e3)*sq1).h; for (int i = 0; i < ne; i++) for (int q = 0; q < 2; q++) if (ed[i][q] > 1e-3 && ed[i][q] < 1.9999) w.push_back(ed[i][q]);
    std::sort(w.begin(), w.end()); w.erase(std::unique(w.begin(), w.end()), w.end()); int nw = w.size(), n2 = 0; while (w[n2] < 2) n2++; if (w[n2] != 2 || w[0] != 0 || w[nw-1] >= YMAX) die("w nodes");
    // shift v(w) = c - 2c varpi_1 (w<2), c + 2c varpi_2 (w>2), constant on each interval (w_{j-1},w_j): value of the ramp at the midpoint.  The ramp is convex, so the
    // step function has at most its integral, which is H^2/(2r) = 2c.  The midpoint is an interval, the lower end of t is used where t helps.
    std::vector<I> shv(nw+1, ZERO); if (RAMP) for (int j = 1; j <= nw; j++) { I t = ZERO; if (j < nw) { I m = half(I(w[j-1])+I(w[j])); t = j <= n2 ? pos(H1-I(r1)*(TWO-m)) : pos(H2-I(r2)*(m-TWO)); t = I(mx(0, t.lo())); } shv[j] = j <= n2 ? CAP-t : CAP+t; }
    V y; y.push_back(0); for (double a = 0.002; a < 0.2; a *= 1.3) y.push_back(a); for (double a = 0.2; a < 4; a += 0.02) y.push_back(a); for (double a = 4; a < YMAX; a *= 1.05) y.push_back(a); y.push_back(YMAX); y.insert(y.end(), w.begin()+1, w.end()); std::sort(y.begin(), y.end()); y.erase(std::unique(y.begin(), y.end()), y.end()); int nc = y.size()-1; if (y[nc] != YMAX) die("y nodes");
    V sd(nc); std::vector<I> gy(nc+1); for (int i = 0; i <= nc; i++) gy[i] = g(y[i]);
    for (int i = 0; i < nc; i++) { double a = y[i], b = y[i+1]; I dd = I(b)-I(a); double s = pos(ed1-imax(ONE, llo/I(b))).h, Y0 = (I(a)*ed0).lo(), Y1 = (I(b)*ed1).h, tt; if (mode) tt = Y1 <= xa ? 0 : iexp(-(T*psi(Y1))).h; else tt = Y0 < c.zb ? iexp(T*(ONE-psi(mn(Y1, c.zb)))).h : iexp(-(T*psi(Y1))).h;
        double o = K == 1 ? (eu1*ed1-ed1).h : pos(eu1*ed1-imax(ed1, L1/I(b))).h; s += tt*mx(o, 0); sd[i] = s*dd.h; }
    static const double DLF = getenv("DLF") ? atof(getenv("DLF")) : 1; double dl = (lm < 200 ? 1.0/32 : lm < 2000 ? 1.0/16 : 1.0/8)*DLF; int q1 = (int)(1/dl), Q = q1+2; double var = l1.h*0.05; for (int i = 0; i < nc; i++) { double x = mx(1-gy[i+1].h, gy[i].h); if (y[i] >= w[nw-1]) x = gy[i].h; var += sd[i]*x*x; }
    double Tw = 0, kb[2] = {0, 0}, kx = 0; int mxn[2] = {0, 0}; for (size_t k = 0; k < vv.size(); k++) { Tw += Wk[k]; kb[0] += Wk[k]*vv[k].a; kb[1] += Wk[k]*vv[k].j; kx = mx(kx, vv[k].a+vv[k].j); mxn[0] = std::max(mxn[0], vv[k].a); mxn[1] = std::max(mxn[1], vv[k].j); } kb[0] /= Tw+1e-300; kb[1] /= Tw+1e-300;
    int N = 128; { double hf = 10*std::sqrt(var)+4.5+0.3*kx; while (N < 2*hf/dl) N <<= 1; } FFT &f = getfft(N); double sN = std::sqrt((double)N);
    std::vector<V> HA(nw), HB(nw), ma(nc, V(6)); std::vector<int> ka(nc), kc(nc);
    auto split = [&](I x, double mass, double *o) -> int { double mid = 0.5*(x.h-x.n), r = std::floor(mid+0.5); if (-x.n < r && x.h > r) { o[0] = mass*mx(0, r+x.n); o[1] = mass; o[2] = mass*mx(0, x.h-r); return (int)r-1; } double k = std::floor(-x.n); if (x.h > k+1) die("split"); o[0] = mass*mn(1, (k+1)+x.n); o[1] = mass*mn(1, x.h-k); o[2] = 0; return (int)k; };
    for (int i = 0; i < nc; i++) { I g0 = gy[i], g1 = gy[i+1], gm = g(I(0.5)*(I(y[i])+I(y[i+1]))); double hi = sd[i]*0.5, lo = sd[i]*mn(1, (ONE-(gm-g1)/mk(mx(1e-300, (g0-g1).lo()), mx(1e-300, (g0-g1).h))).h); if (lo < hi) lo = hi; ka[i] = split(g0*I((double)q1), hi, &ma[i][0]); kc[i] = split(g1*I((double)q1), lo, &ma[i][3]); }
    double far = (l1*q_(4, 900)*I((double)q1)).h;
    auto put = [&](V &h, int i) { for (int q = 0; q < 3; q++) { int a = ka[i]+q, b = kc[i]+q; if (a >= 0 && a <= q1+1) h[a] += ma[i][q]; else if (ma[i][q] > 0) die("lattice"); if (b >= 0 && b <= q1+1) h[b] += ma[i][q+3]; else if (ma[i][q+3] > 0) die("lattice"); } };
    std::vector<int> yi(nw); { int i = 0; for (int j = 0; j < nw; j++) { while (y[i] < w[j]) i++; if (y[i] != w[j]) die("node"); yi[j] = i; } }
    { V h(q1+2, 0.0); int i = 0; for (int j = 0; j < nw; j++) { while (i < yi[j]) put(h, i++); HB[j] = h; } std::fill(h.begin(), h.end(), 0.0); i = nc; for (int j = nw-1; j >= 0; j--) { while (i > yi[j]) put(h, --i); HA[j] = h; } }
    // sub-cells
    int nu = c.ub > c.ua ? NSU : 1, nz = c.zb > c.za ? NSZ : 1, nd = wide ? NSD : 1, nsb = nu*nz*nd; struct Sub { I A; double l[2][2]; double z0, x; I l0; int e; double ar; }; std::vector<Sub> sb(nsb); std::vector<I> eds(nd); auto sp = [](double a, double b, int i, int n) { return i == 0 ? a : i == n ? b : a+(b-a)*i/n; }; std::vector<double> afac(nd);
    for (int e = 0; e < nd; e++) { double d = sp(c.da, c.db, e, nd), d2 = sp(c.da, c.db, e+1, nd); eds[e] = exp1(d); I a = L1*I(d); if (K == 2) a = a+(L2-L1)*imin(I(d), pos(I(TT)-I(c.ub))); afac[e] = exp1(a.n).h*(wide ? ((I(d2)-I(d))/(I(c.db)-I(c.da))).h : 1); }
    double Am = 0; for (int a = 0; a < nu; a++) for (int b = 0; b < nz; b++) for (int e = 0; e < nd; e++) { Sub &s = sb[(a*nz+b)*nd+e]; Cell x = c; x.ua = sp(c.ua, c.ub, a, nu); x.ub = sp(c.ua, c.ub, a+1, nu); x.za = sp(c.za, c.zb, b, nz); x.zb = sp(c.za, c.zb, b+1, nz); x.da = sp(c.da, c.db, e, nd); x.db = sp(c.da, c.db, e+1, nd); s.A = meanA(x, t, mode, e3); I s0 = exp1(-x.db), s1 = exp1(-x.da);
        for (int q = 0; q < 2; q++) { if (wide) { I l = imin(pos(((q ? s1 : s0)-sq0)/(sq1-sq0)), ONE); s.l[q][0] = (ONE-l).h; s.l[q][1] = l.h; } else { s.l[q][0] = 1; s.l[q][1] = 0; } } s.z0 = (I(x.za)*s0).lo(); s.x = mode ? e3 : x.zb; s.l0 = pos(exp1(x.ua)-ONE); s.e = e; s.ar = afac[e]; Am = mx(Am, mx(s.A.h, s.A.n)); }
    if (C0) { double vr = l1.h; for (int i = 0; i < nc; i++) { double x = y[i] >= 2 ? gy[i].h : mx((ONE-gy[i+1]).h, gy[i].h); vr += sd[i]*x*x; } vr = (l1*q_(16, 9)/(I(3.0)*I(YMAX)*sq(I(YMAX)))).h+vr-l1.h; double z = Am*Am+vr, ar = 0; for (double a : afac) ar += a; *C0 = ar*(2*std::sqrt(z)+2*CAP.h+0.5*z); }       // bound of the mean of Q for no banded atom: 2 E|Z_2| + 2c + E Z_2^2/2
    if (Tw == 0) return 0;
    std::vector<V> acc(nsb, V(4, 0.0)), prv(nsb, V(4, 0.0)); double mup = th > 0 ? (eu1*ed1*T*ed1).h : 0; int nr = mode && wide ? 2 : 1; V J(2*Q+1), jr(N), ji(N), pr(N/2+1), pi(N/2+1), gr(N), gi(N); V br[2][2], bi[2][2]; double kq[2][2] = {{-1, -1}, {-1, -1}}; std::vector<double> bm[2][2]; int bk0[2][2] = {{0,0},{0,0}}; double bd[2][2] = {{0,0},{0,0}}; I ise[2] = {sq0, sq1};
    std::vector<std::vector<I>> inew(nd); std::vector<I> dmj(nsb); double dv2 = Tw;
    for (int j = 0; j < nw; j++) { double W = w[j]; std::fill(J.begin(), J.end(), 0.0); for (int k = 0; k <= q1+1; k++) { J[Q-k] += HA[j][k]; J[Q+q1-k] += HB[j][k]; } J[Q-1] += far; J[Q] = 0; I M(0.0), S1(0.0); double J2 = 0; std::fill(jr.begin(), jr.end(), 0.0); std::fill(ji.begin(), ji.end(), 0.0);
        for (int k = -Q; k <= Q; k++) { double a = J[k+Q]; if (!(a >= 0)) die("mass"); if (a == 0) continue; jr[(k+N)%N] = a; M = M+I(a); S1 = S1+I(a)*I((double)k); J2 += a*a; } fft(f, jr.data(), ji.data());
        double e1 = f.eps*sN*std::sqrt(J2), u4 = std::ldexp(1.0, -50), D = e1+(M.h+M.n)+u4*(2*M.h+e1)+1e-290; if (D > 1e-3) die("exponent error"); double rho = iexpm1(I(D)).h, rr2 = 0, n2p = 0; static const double E60 = 9e-27;
        for (int k = 0; k <= N/2; k++) { double re = jr[k]-M.h, w2, a = 0, b = 0; if (re < -60) w2 = E60*E60; else { I e = exp1(re), s, cc; sincos1(ji[k], s, cc); I x = e*cc, yy = e*s; a = 0.5*(x.h-x.n); b = 0.5*(yy.h-yy.n); I dx = x-I(a), dy = yy-I(b); double q = mx(dx.n, dx.h), r = mx(dy.n, dy.h); w2 = q*q+r*r; } pr[k] = a; pi[k] = b; int m = k && k < N/2 ? 2 : 1; rr2 += m*w2; n2p += m*(a*a+b*b); }
        double np = std::sqrt(n2p), rr = std::sqrt(rr2), errP = rho*(np+rr)+rr;                       // l2 error of the transform of the Poisson part
        for (int q = 0; q < nsb; q++) { Sub &s = sb[q]; I E = eds[s.e]; if (W == 2) { dmj[q] = ZERO; continue; } I Ya = I(W < 2 ? W : 2.0)*E, Yb = I(W < 2 ? 2.0 : W)*E, old = ZERO; double ya = mx(Ya.h, s.x), yb = Yb.lo(); if (yb > ya) old = s.l0*pos((I(yb)-I(ya))+at(t, 2, yb)-at(t, 2, ya)); I in = old+newint(E, lhi, W < 2 ? W : 2, W < 2 ? 2 : W); in = I(mx(0, in.lo()));
            I cw = I(W)-g(W)-(TWO-D13); if (W < 2) { dmj[q] = cw-in-(s.z0 >= W ? ONE : ZERO); } else dmj[q] = cw+in; }                                                // for W<2 the upper end, for W>2 the lower end is used
        for (int side = j <= n2 ? 0 : 1; side <= (j >= n2 ? 1 : 0); side++) { Law L[2]; bool last = side == 1 && j == nw-1;
            for (int r = 0; r < nr; r++) { double fm[2] = {0, 0};
                if (mode) for (int b = 0; b < 2; b++) { double fv[MQ], key = side; for (int i = 0; i < MQ; i++) { I x = side == 0 ? ise[r]*I(qU[b][i+1])*D13-((sq0*I(qL[b][i])).lo() >= W ? ONE : ZERO) : ise[r]*I(qL[b][i])*D13; x = x*I((double)q1); double z = std::ldexp(1.0, 20); fv[i] = side == 0 ? std::ceil(x.h*z)/z : -std::ceil(x.n*z)/z; fm[b] += fv[i]/MQ; key = key*1.0001234+fv[i]+3*q1; }
                    if (kq[r][b] != key) { kq[r][b] = key; br[r][b].assign(N, 0.0); bi[r][b].assign(N, 0.0); bm[r][b].assign(4*q1, 0.0); double n2b = 0; for (int i = 0; i < MQ; i++) { double k = std::floor(fv[i]), t1 = fv[i]-k; if (k < -2*q1 || k+1 >= 2*q1) die("band"); bm[r][b][(int)k+2*q1] += (1-t1)/MQ; bm[r][b][(int)k+1+2*q1] += t1/MQ; }                  // exact: multiples of 2^-26
                        for (int k = 0; k < 4*q1; k++) { double x = bm[r][b][k]; if (x > 0) { br[r][b][(k-2*q1+N)&(N-1)] = x; n2b += x*x; } } fft(f, br[r][b].data(), bi[r][b].data()); bd[r][b] = f.eps*sN*std::sqrt(n2b); } }
                double dmx = 0, err; 
                if (!mode) { for (int k = 0; k <= N/2; k++) { gr[k] = Tw*pr[k]; gi[k] = Tw*pi[k]; } err = Tw*errP+Tw*np*u4; }
                else { double eta = 0; for (int k = 0; k <= N/2; k++) { double a = pr[k], b = pi[k]; if (a*a+b*b < 1e-34) { gr[k] = gi[k] = 0; continue; } double x[2][64], z[2][64]; for (int q = 0; q < 2; q++) { x[q][0] = 1; z[q][0] = 0; double c1 = br[r][q][k], c2 = bi[r][q][k]; for (int n = 1; n <= mxn[q]; n++) { x[q][n] = x[q][n-1]*c1-z[q][n-1]*c2; z[q][n] = x[q][n-1]*c2+z[q][n-1]*c1; } }
                        double A = 0, B = 0; size_t q = 0, nv = vv.size(); while (q < nv) { int jj = vv[q].j; double A1 = 0, B1 = 0; for (; q < nv && vv[q].j == jj; q++) { A1 += Wk[q]*x[0][vv[q].a]; B1 += Wk[q]*z[0][vv[q].a]; } A += A1*x[1][jj]-B1*z[1][jj]; B += A1*z[1][jj]+B1*x[1][jj]; } gr[k] = A*a-B*b; gi[k] = A*b+B*a; }
                    double nn = mxn[0]+mxn[1]+(double)vv.size()+10; eta = 1.01*(mxn[0]*bd[r][0]+mxn[1]*bd[r][1])+8*nn*u4; if (eta > 1e-3) die("band error"); err = Tw*(errP*(1+eta)+(np+errP)*eta+1.01e-17*sN+np*8*u4); }       // |phi_b| <= 1, so each power n changes by at most n delta (1+delta)^(n-1)
                double ng = 0; for (int k = 0; k <= N/2; k++) { ng += (k && k < N/2 ? 2 : 1)*(gr[k]*gr[k]+gi[k]*gi[k]); gi[k] = -gi[k]; if (k && k < N/2) { gr[N-k] = gr[k]; gi[N-k] = -gi[k]; } } ng = std::sqrt(ng); fft(f, gr.data(), gi.data()); double er2 = (err*sN+f.eps*sN*ng)/N+1e-290;               // l2 error of the law mod N
                double cen = std::floor(0.5*(S1.h-S1.n)+kb[0]*fm[0]+kb[1]*fm[1]), k0 = cen-N/2, iN = 1.0/N; long b0 = (((long)k0%N)+N)%N; Law &la = L[r]; la.v0 = k0; la.P.assign(N, 0.0); la.F.assign(N, 0.0); la.R.assign(last ? N : 0, 0.0);
                if (side == 0) { double P = 0, F = 0; for (int i = N-1; i >= 0; i--) { double p = gr[(b0+i)&(N-1)]*iN; if (p < 0) p = 0; F += dl*P; P += p; la.P[i] = P; la.F[i] = F; } } else { double P = 0, F = 0, R = 0; for (int i = 0; i < N; i++) { double p = gr[(b0+i)&(N-1)]*iN; if (p < 0) p = 0; R += 2*dl*F+dl*dl*P; F += dl*P; P += p; la.P[i] = P; la.F[i] = F; if (last) la.R[i] = R; } }
                // outside the window
                double H = N/2-2, off = mx((I(cen)-S1).h, (S1-I(cen)).h), mmax = mx(Am, 0); for (int q = 0; q < nsb; q++) mmax = mx(mmax, Am+mx(dmj[q].h, dmj[q].n)); { const I &a = shv[j], &b = shv[j+1]; mmax += mx(mx(a.h, a.n), mx(b.h, b.n)); } double am = mmax+dl*(off+H), out = 0; static std::map<double, std::vector<V>> tab; auto &tb = tab[dl]; if (tb.empty()) { tb.resize(16); for (int i = 0; i < 16; i++) { double tl = std::ldexp(std::floor(0.1*std::pow(1.35, i)*dl*1048576), -20); tb[i].resize(2*Q+1); for (int k = -Q; k <= Q; k++) tb[i][k+Q] = (exp1(tl*k)-ONE-I(tl)*I((double)k)).h; } }
                for (int s = 0; s < 2; s++) { double best = 1e300; for (int i = 0; i < 16; i++) { double tl = std::ldexp(std::floor(0.1*std::pow(1.35, i)*dl*1048576), -20); if (-((-tl)*H) < 2) continue; double e = 0; for (int k = -Q; k <= Q; k++) e += J[k+Q]*tb[i][(s ? -k : k)+Q]; e += (I(tl)*(s ? I(cen)-S1 : S1-I(cen))).h; e += -tl*H; if (e > 500 || e > best+8) continue; double G = Tw; double lg = 0;
                        if (mode) { G = 0; double mb[2]; for (int b = 0; b < 2; b++) { double x = 0; for (int k = 0; k < 4*q1; k++) if (bm[r][b][k] > 0) x += bm[r][b][k]*exp1((s ? -tl : tl)*(k-2*q1)).h; mb[b] = x; } double pw[2][64]; for (int b = 0; b < 2; b++) { pw[b][0] = 1; for (int n = 1; n <= mxn[b]; n++) pw[b][n] = pw[b][n-1]*mb[b]; } for (size_t q = 0; q < vv.size(); q++) G += Wk[q]*pw[0][vv[q].a]*pw[1][vv[q].j]; } (void)lg; double x = exp1(e).h*G; if (x < best) best = x; } out += best; }
                la.er = er2; la.add = am*out; la.add2 = am*am*out; stF = mx(stF, er2*sN*(mmax+dl*(off+N))); stW = mx(stW, am*out); (void)dmx; }
            for (int q = 0; q < nsb; q++) { if (WI >= 0 && q/nd != WI) continue; Sub &s = sb[q]; double C[2][4], tl2[4] = {0,0,0,0}; for (int g = 0; g < 2; g++) { if ((g == 0 && (side == 0 ? j == 0 : j == n2)) || (g == 1 && side == 0 && j == n2)) continue; const I sh = shv[j+g]; double *cur = C[g]; for (int a = 0; a < 2; a++) { double F[2] = {0, 0}, R[2] = {0, 0}; for (int r = 0; r < nr; r++) { Law &la = L[r]; if (side == 0) { double Aa = a ? s.A.h : -s.A.n; double m = (I(Aa)+I(dmj[q].h)+sh-I(dl)*S1).h; double zz = std::ceil(-m/dl-la.v0); if (zz < 0) zz = 0; int i = (int)mn(zz, N); while (i > 0 && dl*(la.v0+i-1)+m > 0) i--; while (i < N && -((-dl)*(la.v0+i)-m) < 0 && dl*(la.v0+i)+m < 0) i++; F[r] = i < N ? la.F[i]+la.P[i]*mx(0, dl*(la.v0+i)+m)+la.er*std::sqrt((double)(N-i))*mx(0, dl*(la.v0+N-1)+m) : 0; }
                        else { double Aa = a ? s.A.h : -s.A.n; double m = (I(dl)*S1-I(Aa)-I(-dmj[q].n)-sh).h; double zz = std::floor(m/dl-la.v0); int i = zz < 0 ? -1 : (int)mn(zz, N-1); while (i < N-1 && m-dl*(la.v0+i+1) > 0) i++; while (i >= 0 && m+(-dl)*(la.v0+i) < 0) i--; if (i >= 0) { double de = mx(0, m+(-dl)*(la.v0+i)); double D = mx(0, m+(-dl)*la.v0), ce = la.er*std::sqrt(i+1.0); F[r] = la.F[i]+la.P[i]*de+ce*D; if (last) R[r] = 0.5*(la.R[i]+2*de*la.F[i]+de*de*la.P[i])+ce*D*D; } }
                        F[r] += la.add; if (last) R[r] += la.add2; } if (nr == 1) { F[1] = F[0]; R[1] = R[0]; }
                    for (int e = 0; e < 2; e++) { cur[2*e+a] = s.l[e][0]*F[0]+s.l[e][1]*F[1]; tl2[2*e+a] = s.l[e][0]*R[0]+s.l[e][1]*R[1]; } } }
                double *cur = C[0];
                V &ac = acc[q], &pv = prv[q]; if (side == 0 && j > 0) { double h = (I(W)-I(w[j-1])).h; bool bad = false; for (int e = 0; e < ne; e++) if (ed[e][0] < W && ed[e][1] > w[j-1]) bad = true; for (int e = 0; e < 4; e++) ac[e] += bad ? h*cur[e] : h*0.5*(cur[e]+pv[e]); }
                if (side == 1 && j > n2) { double h = (I(W)-I(w[j-1])).h; double Y = (I(w[j-1])*ed0).lo(), dp = KIND == 1 ? exp1(-Y).h : (I(8.0)/(I(3.0)*I(Y)*sq(I(Y)))).h; double xx[4], zz[4], sx=0, sz=0; for (int e = 0; e < 4; e++) { double x = h*0.5*(cur[e]+pv[e])+h*h*h/12*mup*dp*dv2, z = h*pv[e]; xx[e]=x; zz[e]=z; sx+=x; sz+=z; } for (int e = 0; e < 4; e++) ac[e] += FIX2 ? (sx<sz?xx[e]:zz[e]) : mn(xx[e],zz[e]); }
                if (last) for (int e = 0; e < 4; e++) ac[e] += tl2[e]; for (int e = 0; e < 4; e++) pv[e] = C[1][e]; } } }
    SUBV.assign(nu*nz,0); double best = 0; for (int a = 0; a < nu*nz; a++) { double s = 0; for (int e = 0; e < nd; e++) { V &x = acc[a*nd+e]; s += mx(mx(x[0], x[1]), mx(x[2], x[3]))*sb[a*nd+e].ar; } SUBV[a]=s; best = mx(best, s); } return best; }
// (f) weights per sub-cell i of (u,zeta): sum over i of  f_i sum_v W_{v,i} B_v(i);  the sum over v is taken for each i separately (cert2 took max_i sum_v (sum_i' f_i' W_{v,i'}) B_v(i): not a bound)
static double bound(const Cell &c, const Leaf &lf) { std::vector<Vec> v; V W, w; const int ni = (c.ub > c.ua ? NSU : 1)*(c.zb > c.za ? NSZ : 1); if (NS != NSU || NS != NSZ) die("grids differ");
    if (!lf.mode) { if (lf.th < 0 || lf.th >= NTH) die("exponent"); v.push_back({0, 0}); WI = -1; weights(c, lf.th, 0, 0, 0, W, nullptr); double one = Qv(c, lf.th, 0, v, W, nullptr), sum = 0;      // one pair (k,j): both forms are bounds
        for (int i = 0; i < ni; i++) { WI = i; weights(c, lf.th, 0, 0, 0, W, nullptr); SUBV.clear(); Qv(c, lf.th, 0, v, W, nullptr); if ((int)SUBV.size() != ni) die("sub-cells"); sum += SUBV[i]; } WI = -1; return mn(one, sum); }
    if (lf.mx > 60 || lf.m3 > 60 || (int)lf.s.size() != (lf.m3+1)*(lf.mx+1)) die("leaf format"); I r = rfun(I(c.zb)), h1 = ONE-psi(c.zb), p3 = psi(e3of(c, 1)); double tot = 0, tail[2]; bool first = true; int amin = 0; while (amin <= lf.mx && (I((double)amin)*h1-I((double)lf.m3+1)*p3-r).h < 0) amin++; std::vector<char> done(lf.s.size(), 0);
    for (int t = 0; t < NTH; t++) { bool any = false; for (char ch : lf.s) if (ch == 'a'+t) any = true; if (!any) continue; double cheap = 0, c1 = 0, C0 = 0; std::vector<int> at_;
        WI = -1; weights(c, t, 1, lf.m3, lf.mx, W, first ? tail : nullptr, amin); v.clear();
        for (int j = 0; j <= lf.m3; j++) for (int a = 0; a <= lf.mx; a++) { int q = j*(lf.mx+1)+a; if ((I((double)a)*h1-I((double)j)*p3-r).h < 0) { done[q] = 1; continue; } char ch = lf.s[q]; if (ch == 'a'+t) { v.push_back({a, j}); at_.push_back(q); done[q] = 1; } else if (first && !(ch >= 'a' && ch < 'a'+NTH)) { cheap += W[q]; c1 += W[q]*(a+j); done[q] = 1; } }
        bool got = !first; for (int i = 0; i < ni; i++) { WI = i; weights(c, t, 1, lf.m3, lf.mx, W, nullptr, amin); w.clear(); for (int q : at_) w.push_back(W[q]); double sw = 0; for (double x : w) sw += x; if (sw == 0 && got) continue; SUBV.clear(); Qv(c, t, 1, v, w, got ? nullptr : &C0); got = true; if (sw == 0) continue; if ((int)SUBV.size() != ni) die("sub-cells"); tot += SUBV[i]; } WI = -1;
        if (first) { tot += C0*(cheap+tail[0])+(4.0/3+1e-15)*(c1+tail[1]); first = false; } }
    for (char d : done) if (!d) die("vector missing"); if (first) die("empty leaf"); return tot; }
static double tot = 0; static long nl = 0;
static void rec(Cell c, std::istream &in) { std::string s; if (!(in >> s)) die("tree ends"); int k = atoi(s.c_str()+1); if (s[0] == 'L') { Leaf l; l.mode = k; if (k == 0) { in >> l.th; } else if (k == 1) { in >> l.m3 >> l.mx >> l.s; } else die("mode"); double vol = (I(c.ub)-I(c.ua)).h*(I(c.zb)-I(c.za)).h*(I(c.db)-I(c.da)).h, x = bound(c, l); tot += x*vol; nl++; return; }
    if (s[0] != 'S') die("token"); Cell a = c, b = c; double *lo = k == 0 ? &c.ua : k == 1 ? &c.za : &c.da, *hi = k == 0 ? &c.ub : k == 1 ? &c.zb : &c.db; double m = 0.5*(*lo+*hi); if (!(*lo < m && m < *hi)) die("bisection"); if (k == 0) a.ub = b.ua = m; else if (k == 1) a.zb = b.za = m; else a.db = b.da = m; rec(a, in); rec(b, in); }
static void setup(bool rc) { KIND = rc ? 1 : 2; RAMP = rc; TT = rc ? 7 : 5; L1 = q_(4, 5); CAP = q_(3, 10); LL = q_(22202, 10000); D43 = q_(4, 3); D13 = q_(1, 3); for (int t = 0; t < NTH; t++) eth[t] = exp1(TH2[t]); tables(); }
#ifndef NOMAIN
int main(int argc, char **v) { ia_init(); std::string t = v[1]; bool rc = t[1] == 'c'; if (t[0] != 'K') die("term"); setup(rc); NWX = atoi(v[2]);
    if (argc > 3 && !strcmp(v[3], "point")) { Cell c = {atof(v[5]), atof(v[6]), atof(v[7]), atof(v[8]), atof(v[9]), atof(v[10]), atoi(v[4])}; Leaf l; l.mode = atoi(v[11]); if (!l.mode) l.th = atoi(v[12]); else { l.m3 = atoi(v[12]); l.mx = atoi(v[13]); l.s = v[14]; } printf("%.12g  err %.2g %.2g\n", bound(c, l), stF, stW); return 0; }
    { I x = I(UP08)-L1, y = L1-I(DN08); if (x.lo() < 0 || y.lo() < 0) die("0.8"); I e = I(UPE(TT))-I(TT)-q_(7, 10); if (e.lo() < 0) die("end time"); I cl = q_(8, 3)-exp1(-2.0)-LL, c2 = q_(5, 3)-q_(1, 6)/(ONE-exp1(-0.5))*LL; if (cl.lo() < CAP.h || c2.lo() < CAP.h) die("cap"); }
    std::map<int, int> seen; Base b; int part = 0, np = 1; if (const char *e = getenv("PART")) sscanf(e, "%d/%d", &part, &np);
    for (int a = 3; a < argc; a++) { std::ifstream in(v[a]); std::string line; while (std::getline(in, line)) { std::istringstream ls(line); std::string s; int i; if (!(ls >> s)) continue; if (s != "C" || !(ls >> i)) die("base token"); if (!base(1, TT, i, &b)) die("base index"); if (seen[i]++) die("base cell twice"); if (i%np != part) continue; Cell c = {b.ua, b.ub, b.za, b.zb, b.da, b.db, b.kase}; rec(c, ls); if (ls >> s) die("extra token"); } }
    int n = 0; while (base(1, TT, n, &b)) n++; if ((int)seen.size() != n) die("base cells missing");
    printf("%s part %d/%d certified upper %.17g (%a) leaves %ld base %d largest error terms: transform %.2g window %.2g\n", t.c_str(), part, np, tot, tot, nl, n, stF, stW); return 0; }
#endif
