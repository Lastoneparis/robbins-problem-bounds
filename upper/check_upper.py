"""Second implementation of the bound of upper.c, written independently: dictionary of states, RK4 in log-time,
cuts re-optimised at every stage (so it converges to the limit nsub -> infinity).  usage: check_upper.py K N W rho nsteps rk"""
import sys, itertools, math
import numpy as np
from scipy.integrate import quad
K, N = int(sys.argv[1]), int(sys.argv[2]); W, rho = float(sys.argv[3]), float(sys.argv[4]); steps, rk = int(sys.argv[5]), int(sys.argv[6])
BS = [2.0, 1.6, 1.7, 1.8, 1.9, 2.1, 2.2, 2.3, 2.45, 2.6, 2.8]
g = np.array([W/rho**(K-k) for k in range(K+1)]); lo = np.r_[0.0, g[:-1]]; h = g-lo
st = [c for m in range(N+1) for c in itertools.combinations_with_replacement(range(K+1), m)]; ix = {c: i for i, c in enumerate(st)}
cnt = np.array([[c.count(k) for k in range(K+1)] for c in st], float); below = np.cumsum(cnt, 1)-cnt; m = cnt.sum(1).astype(int)
up = np.array([[ix.get(tuple(sorted(c+(k,))), -1) for k in range(K+1)] for c in st]); full = m == N
p = lambda b, w: 1-w/(b+1) if w <= b else (w/b)**-b/(b+1)
def Y(q, D):                                   # value of chi_b, best b: states, and states plus one atom of bin k
    A = []
    for b in BS:
        if q*W < b: continue
        pb = np.array([1.0]+[quad(lambda y: p(b, q*y), lo[k], g[k], points=[b/q] if lo[k] < b/q < g[k] else None, epsabs=1e-12)[0]/h[k] for k in range(1, K+1)])
        far = D*quad(lambda y: p(b, q*y), W, np.inf, epsabs=1e-12)[0]
        A.append((1+b/2+1/(b*b-1)+far+cnt@pb, pb))
    V = np.array([a[0] for a in A]); j = V.argmin(0); return V.min(0), np.array([a[1] for a in A])[j]
def F(q, D, u):
    y, pb = Y(q, D); nxt = np.where(full[:, None], y[:, None]+pb, u[up])
    a = 1+below; s = cnt/h; a = a+np.where(np.arange(K+1) == 0, cnt, 0); s = np.where(np.arange(K+1) == 0, 0, s)
    x = np.clip((nxt-a-q*lo)/(s+q), 0, h)
    return (x*(a+q*lo)+x*x/2*(s+q)+(h-x)*nxt-h*u[:, None]).sum(1)
D0 = rho**steps-1; u = Y(1.0, D0)[0]; vmax = 1-1/rho; d = vmax/rk
for s in range(steps-1, -1, -1):
    lam = D0*h[K]; y, pb = Y(1.0, D0); new = np.zeros(len(st)); pj = [math.exp(-lam)*lam**j/math.factorial(j) for j in range(N+1)]
    for i, c in enumerate(st):
        cc = tuple(max(k-1, 0) for k in c); i0 = ix[cc]; J = N-len(c); t = 0
        for j in range(J+1): t += pj[j]*u[ix[tuple(sorted(cc+(K,)*j))]]
        new[i] = t+(1-sum(pj[:J+1]))*y[i0]+(lam-sum(j*pj[j] for j in range(J+1)))*pb[i0, K]
    u = new; D0 = rho**s-1
    for r in range(rk):
        v = vmax-r*d; k1 = F(1-v, D0+v, u); k2 = F(1-v+d/2, D0+v-d/2, u+d/2*k1); k3 = F(1-v+d/2, D0+v-d/2, u+d/2*k2); k4 = F(1-v+d, D0+v-d, u+d*k3)
        u = np.minimum(u+d/6*(k1+2*k2+2*k3+k4), Y(1-v+d, D0+v-d)[0])
print("python RK4: %.7f  (%d states)" % (u[0], len(st)))
