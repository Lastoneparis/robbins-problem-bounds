"""Closed formulas R2, D3, D3' of Gnedin-Carreira (late times), for the parameters of the note."""
import numpy as np
def area_lv(a, b, levels):
    """int_a^b ell(eta) d eta for piecewise-constant levels [(s,e,l)]"""
    if b<=a: return 0.0
    return sum(l*max(0.0, min(e,b)-max(s,a)) for s,e,l in levels)

E=np.e
phi=lambda w: np.exp(w)-1-w
def a_fun(z,cs,eps0): return 0.125*(1+2*np.arcsinh(z+cs*np.sqrt(eps0)))+eps0/(E*cs**2)*np.exp(-cs**2/2)

def consts(eta1, Clow, Cup, Vp, pi0, rho, prm=(2,0.25,0.2,0.25)):
    cs,w0,p1,w1=prm
    t1c=np.exp(-eta1)          # 1-t1
    lam1=np.expm1(eta1); b1=2*eta1+1/3
    d1=p1*(w1-phi(w1))-10/27*phi(w1)
    assert d1>0 and d1>=2*w1*t1c, "A.7 fails"
    eps0=2*phi(w0)/w0**2
    q2=10/27+Vp*t1c; qp2=q2+p1; q=np.sqrt(q2); qp=np.sqrt(qp2)
    q1=np.sqrt(10/27*lam1); s1=np.sqrt((10/27+p1)*lam1)
    g0=0.5*((b1+Clow)**2+(b1+Cup)**2)*t1c+0.5*(q*(b1+Clow)+qp*(b1+Cup))*np.sqrt(t1c) \
       +q2*a_fun((b1+Clow)/q1,cs,eps0)+qp2*a_fun((b1+Cup)/s1,cs,eps0) \
       +2*t1c/(E*w0**2)*(np.exp(-phi(w0)*q1**2)+np.exp(-phi(w0)*s1**2)) \
       +1/(E*w1*(w1-phi(w1))*lam1)*np.exp(-d1*lam1+2*w1*eta1+w1*Cup+phi(w1)*Vp)
    g1=(b1+Clow)*t1c/3+q*np.sqrt(t1c)/6+q2/(12*q1)
    g2=t1c/18
    eps=2/E*np.exp(-31/90*lam1+eta1-0.5+0.5*(Clow+rho)+phi(0.5)*pi0)
    return g0,g1,g2,eps

def M_moments(eta1, lv, lstar_from=None):
    """M_j = int_0^eta1 int_{l2(s)}^2 (zeta e^{-(eta1-s)})^j dzeta ds"""
    M=[0,0,0]
    for s_,e_,l in lv:
        a,b=s_,min(e_,eta1)
        if b<=a: continue
        for j in (1,2):
            M[j]+= (2**(j+1)-l**(j+1))/(j+1)*(np.exp(-j*(eta1-b))-np.exp(-j*(eta1-a)))/j
    return M[1],M[2]

def R2(eta1, lv, lstar, prm=(2,0.25,0.2,0.25)):
    g0,g1,g2,eps=consts(eta1,0,0,0,0,0,prm)
    m1=0.5*(4-lstar**2); m2=(8-lstar**3)/6+m1**2
    p0=np.exp(-area_lv(0,eta1,lv)); M1,M2=M_moments(eta1,lv)
    p1=p0*M1; p2=p0*(M2+M1**2)
    return p0*(g0+g1*m1+2*g2*m2)/lstar+g1*p1/(1+lstar)+2*g2*p2/(2+lstar)+np.exp(0.5)*eps/lstar

def D3(eta0, lstar, L):
    lam0=np.expm1(eta0)
    return np.exp(7/5-L)*np.exp(-lam0/12)/(np.exp(eta0)/12-4)*(5/(16*lstar)*np.exp(2*E**2+2*eta0)+60*np.exp(19/30+7/3*np.exp(7/3))*np.exp(4*eta0))
def D3p(eta0, lstar):
    lam0=np.expm1(eta0)
    return np.exp(-19/15)*np.exp(-19/20*lam0)/(19/20*np.exp(eta0)-4)*(5/(16*lstar)*np.exp(2/3*np.exp(2/3))*np.exp(2*eta0)+60*np.exp(2/15+E+0.5)*np.exp(4*eta0))


r1=R2(5.7,[(0,5,1.5),(5,1e9,0.8)],0.8); r2=R2(7.7,[(0,7,1.5),(7,1e9,0.8)],0.8)
print("R2 first bracket %.9g   R2 second bracket %.9g"%(r1,r2))
print("e^c D3' %.3g   D3 %.3g"%(np.exp(0.3)*D3p(5,0.8),D3(7,0.8,2.2202)))
