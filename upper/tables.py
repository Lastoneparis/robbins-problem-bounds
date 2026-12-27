"""Constants of upper_ivl.c, enclosed in ball arithmetic (Arb) and written as doubles rounded outwards (hexadecimal).
usage: tables.py K N W rnum rden nsub steps > file      (levels are multiplied by r = rnum/rden, a dyadic number, in one step)"""
import sys
from fractions import Fraction as Q
from flint import arb, fmpq, ctx
import math
ctx.prec = 160
K, N = int(sys.argv[1]), int(sys.argv[2]); Wd = float(sys.argv[3]); rn, rd, nsub, steps = map(int, sys.argv[4:8])
BB = [2.0, 1.6, 1.7, 1.8, 1.9, 2.1, 2.2, 2.3, 2.45, 2.6, 2.8]
ex = lambda x: arb(fmpq(*float(x).as_integer_ratio()))
def hi(a):
    x = float(a.mid()); 
    while not (ex(x) >= a): x = math.nextafter(x, math.inf)
    return x
def low(a): return -hi(-a)
H = lambda *v: print(' '.join(float.hex(float(x)) for x in v))
W, r = ex(Wd), arb(fmpq(rn, rd)); assert Q(rn, rd) == Q(rn/rd) and float(W*r) > 2
g = [W*r**(K-k) for k in range(K+1)]; g[K] = W; lo = [arb(0)]+g[:-1]; h = [g[k]-lo[k] for k in range(K+1)]
print(K, N, nsub, steps, len(BB)); H(Wd)
for k in range(K+1): H(hi(lo[k]), low(h[k]), hi(h[k]), hi(1/h[k]))
vm = Q(rd-rn, rd); node = [Q(round(vm*j/nsub*2**24), 2**24) for j in range(nsub)]+[vm]
assert all(Q(float(x)) == x and Q(float(1-x)) == 1-x and Q(float(b-a)) == b-a for a, b in zip(node, node[1:]) for x in (a, b))
node2 = []                                    # nodes and middles (the middles only serve to choose the cuts)
for a, b in zip(node, node[1:]): node2 += [a, (a+b)/2]
node2.append(vm)
def P(b, w):                                  # int_0^w p_b
    B = ex(b)
    if w < B: return w-w*w/(2*(B+1))
    assert w > B; return B-B*B/(2*(B+1))+B/((B+1)*(B-1))*(1-((1-B)*(w/B).log()).exp())
H(*[float(x) for x in node2])
for v in node2:
    q = arb(fmpq((1-v).numerator, (1-v).denominator))
    for b in BB: H(1.0, *[hi((P(b, q*g[k])-P(b, q*lo[k]) if k > 0 else arb(1))/(q*h[k])) for k in range(1, K+1)])
def far(b, D, v):
    B, q = ex(b), arb(fmpq((1-v).numerator, (1-v).denominator))
    if not q*W > B: return arb(10**9)          # b not available there
    return 1+B/2+1/(B*B-1)+(D+arb(fmpq(v.numerator, v.denominator)))/q*B/((B+1)*(B-1))*((1-B)*(q*W/B).log()).exp()
for s in range(steps+1):
    D = r**(-s)-1 if s else arb(0)
    for v in node2: H(*[hi(far(b, D, v)) for b in BB])
    lam = D*h[K]; p = [(-lam).exp()]
    for j in range(1, N+1): p.append(p[-1]*lam/j)
    H(*[hi(x) for x in p])
    c = d = arb(0); t0 = []; t1 = []
    for j in range(N+1): c += p[j]; d += j*p[j]; t0.append(max(0.0, hi(1-c))); t1.append(max(0.0, hi(lam-d)))
    H(*t0); H(*t1)
