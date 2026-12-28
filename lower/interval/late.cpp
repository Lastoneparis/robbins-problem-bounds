// late.cpp -- the late terms R2, R2~, K2', K2*, D3', D3 in interval arithmetic (closed formulas; upper sums over cells in (u,zeta)).
#define NOMAIN
#include "cert.cpp"
static I fi(I w) { return iexp(w)-ONE-w; }
static const I cs(2.0), w0(0.25), w1(0.25); static I p1_, ls;                      // the four parameters of [GC]: 2, 1/4, 1/5, 1/4
static I af(I z, I e0) { return q_(1, 8)*(ONE+I(2.0)*iasinh(z+cs*isqrt(e0)))+e0/(E1()*sq(cs))*iexp(-(sq(cs)/I(2.0))); }
struct G { I g0, g1, g2, le; };                                                    // le = log epsilon
static G consts(I e1, I cl, I cu, I Vp, I P0, I rho) { I tc = iexp(-e1), lam1 = iexp(e1)-ONE, b1 = I(2.0)*e1+q_(1, 3), d1 = p1_*(w1-fi(w1))-q_(10, 27)*fi(w1), e0 = I(2.0)*fi(w0)/sq(w0); if (!((d1-I(2.0)*w1*tc).lo() >= 0)) die("parameters");
    I q2 = q_(10, 27)+Vp*tc, qp2 = q2+p1_, q = isqrt(q2), qp = isqrt(qp2), q1 = isqrt(q_(10, 27)*lam1), s1 = isqrt((q_(10, 27)+p1_)*lam1), B = b1+cl, C = b1+cu; G r;
    r.g0 = I(0.5)*(sq(B)+sq(C))*tc+I(0.5)*(q*B+qp*C)*isqrt(tc)+q2*af(B/q1, e0)+qp2*af(C/s1, e0)+I(2.0)*tc/(E1()*sq(w0))*(iexp(-(fi(w0)*sq(q1)))+iexp(-(fi(w0)*sq(s1))))+iexp(-(d1*lam1)+I(2.0)*w1*e1+w1*cu+fi(w1)*Vp)/(E1()*w1*(w1-fi(w1))*lam1);
    r.g1 = B*tc/I(3.0)+q*isqrt(tc)/I(6.0)+q2/(I(12.0)*q1); r.g2 = tc/I(18.0); r.le = ilog(I(2.0))-ONE-q_(31, 90)*lam1+e1-I(0.5)+I(0.5)*(cl+rho)+fi(I(0.5))*P0; return r; }
static I m1, m2;
static I R2(double T, I e1) { G k = consts(e1, 0.0, 0.0, 0.0, 0.0, 0.0); I A = L2*I(T)+L1*(e1-I(T)), M1(0.0), M2(0.0), a[2] = {I(0.0), I(T)}, b[2] = {I(T), e1}, l[2] = {L2, L1};
    for (int i = 0; i < 2; i++) { M1 = M1+(I(4.0)-sq(l[i]))/I(2.0)*(iexp(b[i]-e1)-iexp(a[i]-e1)); M2 = M2+(I(8.0)-l[i]*sq(l[i]))/I(3.0)*(iexp(I(2.0)*(b[i]-e1))-iexp(I(2.0)*(a[i]-e1)))/I(2.0); }
    I p0 = iexp(-A); return p0*(k.g0+k.g1*m1+I(2.0)*k.g2*m2)/ls+k.g1*p0*M1/(ONE+ls)+I(2.0)*k.g2*p0*(M2+sq(M1))/(I(2.0)+ls)+iexp(I(0.5)+k.le)/ls; }
static I D3(double T) { I e0(T), lam = exp1(T)-ONE; return iexp(q_(7, 5)-LL)*iexp(-(lam/I(12.0)))/(exp1(T)/I(12.0)-I(4.0))*(I(5.0)/(I(16.0)*ls)*iexp(I(2.0)*sq(E1())+I(2.0)*e0)+I(60.0)*iexp(q_(19, 30)+q_(7, 3)*iexp(q_(7, 3)))*iexp(I(4.0)*e0)); }
static I D3p(double T) { I e0(T), lam = exp1(T)-ONE; return iexp(-q_(19, 15))*iexp(-(q_(19, 20)*lam))/(q_(19, 20)*exp1(T)-I(4.0))*(I(5.0)/(I(16.0)*ls)*iexp(q_(2, 3)*iexp(q_(2, 3)))*iexp(I(2.0)*e0)+I(60.0)*iexp(q_(2, 15)+E1()+I(0.5))*iexp(I(4.0)*e0)); }
static double K2(int kind, double T, I e1, int nu, int nz) { KIND = kind; TT = T; double tot = 0; std::map<std::pair<double, double>, std::pair<double, double>> mem; if (iexp(I(T)-e1).h > 0.5) die("t1");
    for (int i = 0; i < nu; i++) for (int j = 0; j < 2*nz; j++) { Cell c; memset(&c, 0, sizeof c); c.ua = T*i/nu; c.ub = i == nu-1 ? T : T*(i+1)/nu; bool mid = j >= nz; int jj = j%nz; double za = mid ? DN08 : 0, zb = mid ? 1.5 : UP08; c.za = za+(zb-za)*jj/nz; c.zb = jj == nz-1 ? zb : za+(zb-za)*(jj+1)/nz; c.kase = mid ? 2 : 1;
        I u(c.ub), za_(c.za), z(c.zb), A = mid ? L1*u+L2*(I(T)-u)+L1*(e1-I(T)) : L1*(e1-u), s = iexp(u-e1), lu = pos(exp1(c.ub)-ONE); double best = 1e300;
        for (int k = 0; k < 10; k++) { c.th = TH[k]; I th(c.th); double W = (-A-th*rfun(z)).h+csup(c); auto key = std::make_pair(c.th, c.zb); double P0, P1; auto it = mem.find(key); if (it != mem.end()) { P0 = it->second.first; P1 = it->second.second; } else { P0 = P1 = 0; double a = 0; for (int q = 0; q < 400; q++) { double y = q == 399 ? c.zb : c.zb*(q+1)/400, e = ((I(y)-I(a))*pos(kind == 1 ? iexpm1(th*(ONE-exp1(-y))) : iexpm1(th*I(y)/I(3.0)))).h; P0 += e; P1 += y*e; a = y; } mem[key] = {P0, P1}; }
            I p0 = lu*I(P0), p1 = lu*I(P1), rho, cl, cu; if (kind == 1) { rho = th*lu*iexp(-za_); cl = s*p1/I(3.0)+th*lu*iexp(-inv(s)); cu = s*th*lu*(ONE+za_)*iexp(-za_)/I(3.0); } else { rho = th*lu*(I(2.0)-za_+sq(za_)/I(6.0)); cl = s*p1/I(3.0)+q_(4, 3)*th*lu*s; cu = th*lu*s*(ONE+q_(4, 9)*(e1-u)); }
            I Vp = sq(z*s/I(3.0))*p0; G g_ = consts(e1, cl, cu, Vp, p0, rho); I E = iexp(th*(ONE-psi(c.zb))), M1 = I(2.0)*E*s+m1, M2 = q_(4, 3)*E*sq(s)+m2-sq(m1), I6 = (I(2.0)*E*s*iexp(s/I(3.0))+m1*iexp(q_(1, 3)))/I(6.0), zz = z*s;
            I X = (g_.g0+g_.g1*m1+I(2.0)*g_.g2*m2)/ls+g_.g1*(zz+M1)/(ONE+ls)+I(2.0)*g_.g2*(sq(zz+M1)+M2)/(I(2.0)+ls); I ex = I(W+0.5)+g_.le+zz/I(6.0)+I6; if (ex.h > 600 || W > 600) continue; double r = (exp1(W)*X+exp1(ex.h)/ls).h; if (r < best) best = r; }
        if (best > 1e299) die("no exponent"); tot += best*(I(c.ub)-I(c.ua)).h*(I(c.zb)-I(c.za)).h; }
    return tot; }
int main() { ia_init(); L1 = q_(4, 5); CAP = q_(3, 10); LL = q_(22202, 10000); ls = L1; p1_ = q_(1, 5); m1 = (I(4.0)-sq(ls))/I(2.0); m2 = (I(8.0)-ls*sq(ls))/I(6.0)+sq(m1); I e5 = q_(57, 10), e7 = q_(77, 10);
    I a = R2(5, e5), b = R2(7, e7), d = iexp(CAP)*D3p(5), e = D3(7); printf("R2 [%.15g, %.15g]\nR2~ [%.15g, %.15g]\ne^c D3' <= %.4g\nD3 <= %.4g\n", a.lo(), a.h, b.lo(), b.h, d.h, e.h);
    double k2 = K2(2, 5, e5, 200, 32), k1 = K2(1, 7, e7, 280, 32); printf("K2' <= %.12g\nK2* <= %.12g\n", k2, k1); printf("LATE1 %.17g\nLATE2 %.17g\n", (a+d+I(k2)).h, (b+e+I(k1)).h); return 0; }
