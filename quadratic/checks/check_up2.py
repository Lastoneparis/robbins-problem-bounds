"""Independent check of up2.c: dictionary of states, RK4 in time with cuts re-optimised at every stage, p_b and c_b and all bin means by
numerical quadrature from the DEFINITION (expectation over the stopping time s and the selected level y), not from the closed forms.
usage: check_up2.py LOSS K N W ratio steps rk b1,b2,..."""
import sys, itertools, math
import numpy as np
LOSS, K, N = map(int, sys.argv[1:4]); W, r = float(sys.argv[4]), float(sys.argv[5]); steps, rk = map(int, sys.argv[6:8]); BS = [float(x) for x in sys.argv[8].split(',')]
be, ga = (3, 2) if LOSS else (2, 1)
g = np.array([W*r**(K-k) for k in range(K+1)]); lo = np.r_[0., g[:-1]]; h = g-lo
gx, gw = np.polynomial.legendre.leggauss(40)
def GL(a, b): return (a+b)/2+(b-a)/2*gx, (b-a)/2*gw
def Lam(s, y, b): return y+np.where(y*np.exp(s) > b, y*np.exp(s)-b-b*(s-np.log(b/y)), 0.)
def grid(b, w):                                       # nodes (s,y,weight) on {w e^-s < y < b}, split at y e^s = b
    out = []; s0 = max(0., math.log(w/b)) if w > 0 else 0.
    e = s0+np.r_[0, np.geomspace(.02, 1, 12)]*60/b
    for sa, sb in zip(e[:-1], e[1:]):
        for s, ws in zip(*GL(sa, sb)):
            a = w*math.exp(-s); m = min(b, max(a, b*math.exp(-s)))
            for ya, yb in ((a, m), (m, b)):
                if yb > ya: y, wy = GL(ya, yb); out.append((np.full(40, s), y, ws*wy*math.exp(-b*s)))
    return [np.concatenate(z) for z in zip(*out)]
class Rule:
    def __init__(R, b):
        R.b = b; s, y, w = grid(b, 0.); L = Lam(s, y, b); R.J = (w*(L*L+L+be*L+ga)).sum()
        z = np.unique(np.r_[np.linspace(0, b, 13), np.geomspace(b, 200*b, 90)]); R.ps = []           # tabulate p and c on Gauss nodes of panels
        R.z = z; X = []; P = []; C = []
        for a, c in zip(z[:-1], z[1:]):
            x, _ = np.polynomial.legendre.leggauss(8); x = (a+c)/2+(c-a)/2*x
            for t in x: s, y, w = grid(b, t); X.append(t); P.append(w.sum()); C.append((w*Lam(s, y, b)).sum())
        R.X = np.array(X).reshape(-1, 8); R.P = np.array(P).reshape(-1, 8); R.C = np.array(C).reshape(-1, 8)
        x, _ = np.polynomial.legendre.leggauss(8); R.V = np.linalg.inv(np.polynomial.legendre.legvander(x, 7))
    def ev(R, T, w):
        w = np.asarray(w, float); i = np.clip(np.searchsorted(R.z, w)-1, 0, len(R.z)-2); a, c = R.z[i], R.z[i+1]; t = (2*w-a-c)/(c-a)
        return (np.polynomial.legendre.legvander(t, 7)*(T@R.V.T)[i]).sum(-1)
RR = [Rule(b) for b in BS]
def means(R, q, D):
    b = R.b; P, S, G = [1.], [1.], [(1+be)+2*R.ev(R.C, [0.]).item()]
    def integ(f, a, c):
        pts = [a]+([b] if a < b < c else [])+[c]; return sum((f(x)*w).sum() for x, w in (GL(u, v) for u, v in zip(pts[:-1], pts[1:])))
    for k in range(1, K+1):
        a, c = q*lo[k], q*g[k]; p = lambda x: R.ev(R.P, x)
        P.append(integ(p, a, c)/(c-a)); S.append(integ(lambda x: 2*(x-a)*p(x), a, c)/(c-a)**2); G.append(integ(lambda x: (1+be)*p(x)+2*R.ev(R.C, x), a, c)/(c-a))
    # far part: panels up to 200 b, then power tail fitted by p ~ w^-b, c ~ w^(1-b)
    a = q*W; T = 200*b*.999; e = np.geomspace(a, T, 60); f1 = f2 = f3 = 0
    for u, v in zip(e[:-1], e[1:]): x, w = GL(u, v); p = R.ev(R.P, x); c = R.ev(R.C, x); f1 += (w*p).sum(); f2 += (w*c).sum(); f3 += (w*2*(x-a)*p).sum()
    pT, cT = R.ev(R.P, [T]).item(), R.ev(R.C, [T]).item(); f1 += pT*T/(b-1); f2 += cT*T/(b-2); f3 += 2*pT*T*T/(b-2)-2*a*pT*T/(b-1)
    d = D/q; return np.array(P), np.array(S), np.array(G), R.J+d*((1+be)*f1+2*f2)+d*d*f3, 2*d*f1
st = [c for m in range(N+1) for c in itertools.combinations_with_replacement(range(K+1), m)]; ix = {c: i for i, c in enumerate(st)}
cnt = np.array([[c.count(k) for k in range(K+1)] for c in st], float); below = np.cumsum(cnt, 1)-cnt; m = cnt.sum(1); up = np.array([[ix.get(tuple(sorted(c+(k,))), -1) for k in range(K+1)] for c in st]); full = m == N
def Yall(n, tab):                                      # n: array of count vectors
    P, S, G, F, X = tab; be_ = np.cumsum(n, 1)-n; return F+X*n.sum(1)+n@G+(2*n*be_)@P+(n*(n-1))@S
def Y(q, D):
    T = [means(R, q, D) for R in RR if q*W > R.b]; A = np.array([Yall(cnt, t) for t in T]); j = A.argmin(0); y = A.min(0); nx = np.zeros((len(st), K+1))
    for k in range(K+1):
        c2 = cnt.copy(); c2[:, k] += 1; B = np.array([Yall(c2, t) for t in T]); nx[:, k] = B[j, np.arange(len(st))]
    return y, nx, j, T
nd = np.arange(K+1) > 0
def cost(q, e, j):                                     # E c(rank) by summing over the binomial number in the same bin; e = distance / width
    a = below[:, [j]]+(0 if nd[j] else cnt[:, [j]]); z = q*(lo[j]+e*h[j]); nn = cnt[:, [j]]*nd[j]; t = np.zeros(np.broadcast(a, e).shape)
    for i in range(N+1):
        pr = np.array([math.comb(int(v), i) if i <= v else 0 for v in nn[:, 0]])[:, None]*e**i*(1-e)**np.maximum(nn-i, 0); X = a+i; t = t+pr*((X+z)**2+z+be*(X+z)+ga)
    return t
memo = {}
def F(q, D, u):
    kq = (round(q, 14), round(D, 12))
    if kq not in memo: memo.clear(); memo[kq] = Y(q, D)
    y, nx, _, _ = memo[kq]; nxt = np.where(full[:, None], nx, u[up]); s = 0
    for j in range(K+1):                                  # integral of min(cost, continuation): root by bisection
        a, b = np.zeros((len(st), 1)), np.ones((len(st), 1)); t = nxt[:, [j]]
        for _ in range(40): c = (a+b)/2; f = cost(q, c, j) < t; a = np.where(f, c, a); b = np.where(f, b, c)
        s = s+h[j]*((a*cost(q, a*gl6x, j)*gl6w).sum(1)+(1-a[:, 0])*nxt[:, j]-u)
    return s
x6, w6 = np.polynomial.legendre.leggauss(6); gl6x, gl6w = (x6+1)/2, w6/2
D0 = r**-steps-1; u = Y(1., D0)[0]; vm = 1-r; d = vm/rk
for s in range(steps-1, -1, -1):
    lam = D0*h[K]; y, _, jb, T = Y(1., D0); new = np.zeros(len(st))
    for i, c in enumerate(st):
        cc = tuple(max(k-1, 0) for k in c); base = np.array([cc.count(k) for k in range(K+1)], float); t = 0; p = math.exp(-lam); tb = T[jb[ix[cc]]]
        for j in range(80):
            if len(c)+j <= N: t += p*u[ix[tuple(sorted(cc+(K,)*j))]]
            else: n2 = base.copy(); n2[K] += j; t += p*Yall(n2[None], tb)[0]
            p *= lam/(j+1)
        new[i] = t
    u = new; D0 = r**-s-1
    for q_ in range(rk):
        v = vm-q_*d; k1 = F(1-v, D0+v, u); k2 = F(1-v+d/2, D0+v-d/2, u+d/2*k1); k3 = F(1-v+d/2, D0+v-d/2, u+d/2*k2); k4 = F(1-v+d, D0+v-d, u+d*k3)
        u = np.minimum(u+d/6*(k1+2*k2+2*k3+k4), Y(1-v+d, D0+v-d)[0])
print("independent: %.7f (%d states)" % (u[0], len(st)))
