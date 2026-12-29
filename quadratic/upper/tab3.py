"""Constants of up2.c in ball arithmetic, rounded outwards to doubles (hex).
usage: tab_up.py LOSS K N W rnum rden nsub steps b1,b2,... > file    LOSS: 1 -> r(r+1), 0 -> r^2"""
import sys, math
from fractions import Fraction as Q
from flint import arb, fmpq, ctx
ctx.prec = 200
LOSS, K, N = map(int, sys.argv[1:4]); Wd = float(sys.argv[4]); rn, rd, nsub, steps = map(int, sys.argv[5:9])
BB = [float(x) for x in sys.argv[9].split(',')]
RI = [tuple(map(float, x.split(':'))) for x in sys.argv[10].split(',')] if len(sys.argv) > 10 else []   # rising exits  start:end:rate[:mm]
import types, exits
be, ga = (3, 2) if LOSS else (2, 1)                  # E c(1+X) = E X^2 + be E X + ga
fq = lambda x: arb(fmpq(x.numerator, x.denominator)); ex = lambda x: fq(Q(float(x)))
def hi(a):
    x = float(a.mid())
    while not (ex(x) >= a): x = math.nextafter(x, math.inf)
    return x
def low(a): return -hi(-a)
H = lambda *v: print(' '.join(float.hex(float(x)) for x in v))
r = fq(Q(rn, rd)); W = ex(Wd); assert Q(rn/rd) == Q(rn, rd) and Wd*rn/rd > max(BB)+1e-9 and min(BB) > 2
g = [W*r**(K-k) for k in range(K+1)]; g[K] = W; lo = [arb(0)]+g[:-1]; h = [g[k]-lo[k] for k in range(K+1)]
print(LOSS, K, N, nsub, steps, len(BB)+len(RI), len(BB)); H(Wd)
for k in range(K+1): H(hi(lo[k]), low(h[k]), hi(h[k]), hi(1/h[k]), hi(g[k]**2))
vm = Q(rd-rn, rd); node = [Q(round(vm*j/nsub*2**24), 2**24) for j in range(nsub)]+[vm]
n2 = []
for a, b in zip(node, node[1:]): n2 += [a, (a+b)/2]
n2.append(vm); assert all(Q(float(x)) == x and Q(float(1-x)) == 1-x for x in n2) and all(Q(float(b-a)) == b-a for a, b in zip(node, node[1:]))
H(*[float(x) for x in n2])
class R:                                             # the rule chi_b: p_b, c_b and their integrals
    def __init__(s, b):
        B = s.B = ex(b); s.L1 = B/2+1/(B*B-1); s.L2 = B*B/3+2*B/((B-1)*(B+2))+(6*B-4)/((B-2)*(B-1)**2*(B+1))
        s.J = s.L2+(1+be)*s.L1+ga                    # E X^2 = E L^2 + E L
        s.A, s.b1, s.C = 1/(B+2)-1/B, B/(B*B-1), 1/(B+1)
    def Ip(s, w):                                    # int_0^w p
        B = s.B
        if w < B: return w-w*w/(2*(B+1))
        assert w > B; return B-B*B/(2*(B+1))+B/((B+1)*(B-1))*(1-((1-B)*(w/B).log()).exp())
    def Iwp(s, w):                                   # int_0^w x p(x) dx
        B = s.B
        if w < B: return w*w/2-w**3/(3*(B+1))
        assert w > B; return B*B/2-B**3/(3*(B+1))+B*B/((B+1)*(B-2))*(1-((2-B)*(w/B).log()).exp())
    def farc(s, w):                                  # int_w^oo c, w > B
        B = s.B; Z = w/B; l = Z.log(); a = ((1-B)*l).exp()/(B-1); return B*B*(s.A*a+s.b1*((2-B)*l).exp()/(B-2)-s.C*a*(l+1/(B-1)))
    def Ic(s, w):                                    # int_0^w c
        B = s.B
        if w < B: return s.L1*w-w**3/(6*(B+2))
        assert w > B; return s.L1*B-B**3/(6*(B+2))+s.farc(B*(1+arb(0)))-s.farc(w)
    def farp(s, w): B = s.B; return B/((B+1)*(B-1))*((1-B)*(w/B).log()).exp()
    def farm(s, w): B = s.B; return 2*B*B/((B+1)*(B-1)*(B-2))*((2-B)*(w/B).log()).exp()
RR = [R(b) for b in BB]; NS = types.SimpleNamespace(R=R, be=be, ga=ga); RT = {}
def rising(e):                                       # tables of the rising exits at node e (even nodes only)
    if e not in RT:
        RT[e] = []
        for s0, s1, rt in RI:
            u1 = max(0.5, math.log(max(1.0001, abs(s1-s0)/0.02))/rt); mm = 2; n = int(math.ceil(u1*mm/-math.log(rn/rd)))
            RT[e].append(exits.func(NS, r, W, K, fq(1-n2[e]), mm, n, 1, lambda u: s1-(s1-s0)*math.exp(-rt*u), s1))
    return RT[e]
H(*[hi(2/(R_.B+2)) for R_ in RR])
if __name__ == '__main__':
  for e, v in enumerate(n2):
    q = fq(1-v)
    for R_ in RR:
        P = [arb(1)]; S = [arb(1)]; G = [(1+be)*1+2*R_.L1]
        for k in range(1, K+1):
            a, b = q*lo[k], q*g[k]; w = b-a; i0 = R_.Ip(b)-R_.Ip(a)
            P.append(i0/w); S.append(2*(R_.Iwp(b)-R_.Iwp(a)-a*i0)/(w*w)); G.append((1+be)*i0/w+2*(R_.Ic(b)-R_.Ic(a))/w)
        H(*[hi(2*x) for x in P]); H(*[hi(2*x) for x in S]); H(*[hi(x) for x in G])
    for j in range(len(RI)):
        if e % 2: H(*[1e300]*(3*K+3))
        else: o = rising(e)[j]; H(*[hi(2*x) for x in o[1]]); H(*[hi(2*x) for x in o[2]]); H(*[hi(x) for x in o[3]])
  for s in range(steps+1):
    D = 1/r**s-1 if s else arb(0)
    for e, v in enumerate(n2):
        q = fq(1-v); De = (D+fq(v))/q; a = q*W; o = []
        for R_ in RR: o += [hi(R_.J+De*((1+be)*R_.farp(a)+2*R_.farc(a))+De*De*R_.farm(a)), hi(2*De*R_.farp(a))]
        for j in range(len(RI)):
            if e % 2: o += [1e300, 1e300]
            else: z = rising(e)[j]; o += [hi(z[0]+De*z[5]+De*De*z[6]), hi(2*De*z[4])]
        H(*o)
    lam = D*h[K]; p = [(-lam).exp()]
    for j in range(1, N+1): p.append(p[-1]*lam/j)
    H(*[hi(x) for x in p]); c0 = c1 = c2 = arb(0); T = [[], [], []]
    for j in range(N+1):
        c0 += p[j]; c1 += j*p[j]; c2 += j*(j-1)*p[j]
        for t, x in zip(T, (1-c0, lam-c1, lam*lam-c2)): t.append(max(0.0, hi(x)))
    for t in T: H(*t)
