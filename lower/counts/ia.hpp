// ia.hpp -- interval arithmetic: an interval is stored as (-lo, hi) and all operations run with rounding towards +infinity.
#pragma once
#include <cmath>
#include <cfenv>
#include <cstdio>
#include <cstdlib>
#include <algorithm>
#pragma STDC FENV_ACCESS ON
struct I { double n, h; I() : n(0), h(0) {} I(double x) : n(-x), h(x) {} I(double nn, double hh, int) : n(nn), h(hh) {} double lo() const { return -n; } };
static inline I mk(double lo, double hi) { return I(-lo, hi, 0); }
static inline I operator+(I a, I b) { return I(a.n+b.n, a.h+b.h, 0); }
static inline I operator-(I a) { return I(a.h, a.n, 0); }
static inline I operator-(I a, I b) { return I(a.n+b.h, a.h+b.n, 0); }
static inline double mx(double a, double b) { return a > b ? a : b; }
static inline double mn(double a, double b) { return a < b ? a : b; }
static inline I operator*(I x, I y) { double a = -x.n, b = x.h, c = -y.n, d = y.h; if (a >= 0 && c >= 0) return I(x.n*c, b*d, 0);
    return I(mx(mx(x.n*c, x.n*d), mx((-b)*c, (-b)*d)), mx(mx(a*c, a*d), mx(b*c, b*d)), 0); }
static inline void die(const char *s) { fprintf(stderr, "FATAL %s\n", s); exit(3); }
static inline I inv(I y) { double c = -y.n, d = y.h; if (!(c > 0)) die("division"); return I(-1.0/d, 1.0/c, 0); }      // (-1)/d rounded up = -(1/d rounded down)
static inline I operator/(I x, I y) { return x*inv(y); }
static inline I imax(I a, I b) { return I(mn(a.n, b.n), mx(a.h, b.h), 0); }
static inline I imin(I a, I b) { return I(mx(a.n, b.n), mn(a.h, b.h), 0); }
static inline I hull(I a, I b) { return I(mx(a.n, b.n), mx(a.h, b.h), 0); }
static inline I sq(I a) { I r = a*a; if (-r.n < 0) r.n = 0; return r; }
static inline I q_(double p, double q) { return I(p)/I(q); }                                           // exact integers
static inline I isqrt(I a) { double l = -a.n; if (l < 0) l = 0; double s = std::sqrt(l); return mk(l == 0 ? 0 : std::nextafter(s, 0.0), std::sqrt(mx(a.h, 0))); }
static const double LN2H = 6.93147180369123816490e-01, LN2L = 1.90821492927058770002e-10;                       // LN2H has 21 trailing zero bits
static const double PI2H = 1.57079632673412561417e+00, PI2L = 6.07710050650619224932e-11;                       // pi/2, idem
static I cE[24], cS[12], cC[12]; static bool ia_ok = false;
static void ia_init() { if (fesetround(FE_UPWARD)) die("rounding mode"); volatile double a = 1, b = 3, c = -1; if (!(a/b > -(c/b))) die("rounding inactive"); I f = I(1.0); for (int i = 0; i < 24; i++) { if (i) f = f*I((double)i); cE[i] = inv(f); if (i%2) { if (i/2 < 12) cS[i/2] = (i/2)%2 ? -cE[i] : cE[i]; } else if (i/2 < 12) cC[i/2] = (i/2)%2 ? -cE[i] : cE[i]; } ia_ok = true; }
// exp at a double.  k ln2: k LN2H is exact for |k| < 2^21.  |r| < 0.36, remainder after degree 14: r^15/15! e^|r| < 1.7e-19*1.5
static inline I exp1(double x) {
    if (x > 700) die("exp overflow"); if (x < -700) return mk(0, 1e-300);
    double k = std::floor(x*1.4426950408889634+0.5); I r = (I(x)-I(k*LN2H))-I(k)*mk(std::nextafter(LN2L, 0.0), std::nextafter(LN2L, 1.0));
    if (mx(r.n, r.h) > 0.36) die("exp reduction"); I s = cE[14]; for (int i = 13; i >= 0; i--) s = s*r+cE[i]; s.n += 3e-19; s.h += 3e-19;
    double p = std::ldexp(1.0, (int)k); return I(s.n*p, s.h*p, 0); }
static inline I iexp(I a) { if (a.n == -a.h) return exp1(a.h); return I(exp1(-a.n).n, exp1(a.h).h, 0); }
static inline I iexpm1(I a) { return iexp(a)-I(1.0); }
// sin, cos of an interval inside [-0.8,0.8]: remainder x^19/19! < 1.2e-19, x^18/18! < 3e-18
static inline void sc0(I r, I &s, I &c) { I z = sq(r); I a = cS[8]; for (int i = 7; i >= 0; i--) a = a*z+cS[i]; s = a*r; s.n += 2e-19; s.h += 2e-19; a = cC[8]; for (int i = 7; i >= 0; i--) a = a*z+cC[i]; c = a; c.n += 4e-18; c.h += 4e-18; }
static inline void sincos1(double x, I &s, I &c) { double k = std::floor(x*0.63661977236758138+0.5); if (std::fabs(k) > 1048576) die("sin range"); I r = (I(x)-I(k*PI2H))-I(k)*mk(std::nextafter(PI2L, 0.0), std::nextafter(PI2L, 1.0));
    if (mx(r.n, r.h) > 0.8) die("sin reduction"); I a, b; sc0(r, a, b); switch (((long)k)&3) { case 0: s = a; c = b; break; case 1: s = b; c = -a; break; case 2: s = -a; c = -b; break; default: s = -b; c = a; } }
static inline I ilog1(double x) { double y = std::log(x); I d = I(x)*exp1(-y)-I(1.0); if (mx(d.n, d.h) > 1e-6) die("log"); return I(y)+hull(d/(I(1.0)+d), d); }        // t/(1+t) <= log(1+t) <= t
static inline I ilog(I a) { return I(ilog1(-a.n).n, ilog1(a.h).h, 0); }
static inline I iasinh(I z) { return ilog(z+isqrt(sq(z)+I(1.0))); }                                     // z >= 0
static inline I E1() { return exp1(1.0); }
