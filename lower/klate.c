/* klate.c -- upper sums over (u,zeta) cells for K2* (KIND 1) and K2' (KIND 2), Prop. ap-P:K2 with constants of ap-P:beyond, ap-L:Hkept.
   klate KIND n_u n_z */
#define NOMAIN
#include "cell.c"
static double fi(double w) { return exp(w)-1-w; }
static const double cs = 2, w0 = 0.25, p1 = 0.2, w1 = 0.25, ls = 0.8;
static double af(double z, double e0) { return 0.125*(1+2*asinh(z+cs*sqrt(e0)))+e0/(M_E*cs*cs)*exp(-cs*cs/2); }
int main(int argc, char **v) { (void)argc; KIND = atoi(v[1]); int nu = atoi(v[2]), nz = atoi(v[3]); TT = KIND == 1 ? 7 : 5; double e1 = TT+0.7, tc = exp(-e1), lam1 = expm1(e1), b1 = 2*e1+1.0/3;
    double d1 = p1*(w1-fi(w1))-10.0/27*fi(w1), e0 = 2*fi(w0)/(w0*w0); if (!(d1 >= 2*w1*tc)) return 2;
    double m1 = 0.5*(4-ls*ls), m2 = (8-ls*ls*ls)/6+m1*m1, tot = 0; const double TH[] = {0, 0.35, 0.7, 1, 1.4, 2, 3, 4, 6, 8};
    for (int i = 0; i < nu; i++) for (int j = 0; j < 2*nz; j++) { Cell c = {0}; c.ua = TT*i/nu; c.ub = TT*(i+1)/nu; int mid = j >= nz; int jj = j%nz; c.za = mid ? L1+(L2-L1)*jj/nz : L1*jj/nz; c.zb = mid ? L1+(L2-L1)*(jj+1)/nz : L1*(jj+1)/nz; c.kase = mid ? 2 : 1;
        double A = mid ? L1*c.ub+L2*(TT-c.ub)+L1*(e1-TT) : L1*(e1-c.ub), best = 1e300, s = exp(-(e1-c.ub)), lu = expm1(c.ub), z = c.zb;
        for (int k = 0; k < 10; k++) { double th = TH[k]; c.th = th; double W = -A-th*rfun(z)+csup(&c);
            double P0 = 0, P1_ = 0; int n = 400; double h = z/n; for (int q = 0; q < n; q++) { double y = (q+1)*h, e = expm1(KIND == 1 ? th*(1-exp(-y)) : th*y/3); P0 += h*e; P1_ += h*y*e; } P0 *= lu; P1_ *= lu;
            double rho, cl, cu; if (KIND == 1) { rho = th*lu*exp(-c.za); cl = s*P1_/3+th*lu*exp(-1/s); cu = s*th*lu*(1+c.za)*exp(-c.za)/3; } else { rho = th*lu*(2-c.za+c.za*c.za/6); cl = s*P1_/3+4.0/3*th*lu*s; cu = th*lu*s*(1+4.0/9*log(1/s)); }
            double Vp = pow(z*s/3, 2)*P0, q2 = 10.0/27+Vp*tc, qp2 = q2+p1, q = sqrt(q2), qp = sqrt(qp2), q1 = sqrt(10.0/27*lam1), s1 = sqrt((10.0/27+p1)*lam1);
            double g0 = 0.5*(pow(b1+cl, 2)+pow(b1+cu, 2))*tc+0.5*(q*(b1+cl)+qp*(b1+cu))*sqrt(tc)+q2*af((b1+cl)/q1, e0)+qp2*af((b1+cu)/s1, e0)+2*tc/(M_E*w0*w0)*(exp(-fi(w0)*q1*q1)+exp(-fi(w0)*s1*s1))+exp(-d1*lam1+2*w1*e1+w1*cu+fi(w1)*Vp)/(M_E*w1*(w1-fi(w1))*lam1);
            double g1 = (b1+cl)*tc/3+q*sqrt(tc)/6+q2/(12*q1), g2 = tc/18, le = log(2)-1-31.0/90*lam1+e1-0.5+0.5*(cl+rho)+fi(0.5)*P0;
            double E = exp(th*(1-psi(z))), M1 = 2*E*s+m1, M2 = 4.0/3*E*s*s+(8-ls*ls*ls)/6, I6 = (2*E*s*exp(s/3)+m1*exp(1.0/3))/6, zz = z*s;
            double T = (g0+g1*m1+2*g2*m2)/ls+g1*(zz+M1)/(1+ls)+2*g2*(pow(zz+M1, 2)+M2)/(2+ls);
            double r = exp(W)*T+exp(W+0.5+le+zz/6+I6)/ls; if (r < best) best = r; }
        tot += best*(c.ub-c.ua)*(c.zb-c.za); }
    printf("K2 kind %d  %dx%d : %.7g\n", KIND, nu, nz, tot); return 0; }
