"""Exact cost functionals of rising-level exit rules, in ball arithmetic.  The rule accepts levels <= b(u), u = time since the exit, b piecewise constant in the coordinate y
on pieces of a fine grid (edges on sub-bins), then the constant level bT.  Returns means over the bins of up2 at the exit time.
P(w) = J + sum g(w_j) + 2 sum_{i<j} p(max(w_i,w_j)).  Same recursion as tab_lo.py: y' = forcing - beta y, solved exactly as A(t)+exp(-beta t)B(t)."""
import math
from flint import arb
def func(tab_up, r, W, K, q_exit, mm, steps, sub, lev, bT):
    """r: ball ratio of the bins, mm sub-bins per bin, step = one sub-bin; q_exit: levels at the exit are q_exit*y; lev(u): wanted level"""
    R, be, ga = tab_up.R, tab_up.be, tab_up.ga; rs = (r.log()/mm).exp(); L = K*mm; B0 = q_exit*W                       # sub-bin edges at the exit: B0 rs^(L-i)
    NX = int(math.ceil(math.log(max(6.0, 1.2*bT/float(B0.mid())))/-math.log(float(rs.mid()))))+1; top = L+NX; LOW = steps+1
    E = {i: B0*rs**(L-i) for i in range(-LOW-1, top+1)}; h = {i: E[i]-E[i-1] for i in range(-LOW, top+1)}; R_ = R(bT); B = R_.B; assert E[top] > B
    p = {}; ph = {}; g = {}
    def IP(w): return R_.Ip(w)
    for i in range(-LOW, top+1):
        a, b = E[i-1], E[i]; w = h[i]; i0 = IP(b)-IP(a); p[i] = i0/w; ph[i] = 2*(R_.Iwp(b)-R_.Iwp(a)-a*i0)/(w*w); g[i] = (1+be)*i0/w+2*(R_.Ic(b)-R_.Ic(a))/w
    Yf = E[top]; P0 = R_.farp(Yf); P1 = R_.farm(Yf)/2+Yf*P0; G0 = (1+be)*P0+2*R_.farc(Yf); J = R_.J; g0 = (1+be)+2*R_.L1
    def sol(y0, a, b, beta, d, x):                    # value at d of y' = a+exp(-beta t)b - beta y; also the polynomials
        n = len(a); A = [None]*n
        for i in range(n-1, -1, -1): A[i] = (a[i]-((i+1)*A[i+1] if i+1 < n else 0))/beta
        Bp = [y0-A[0]]+[b[i]/(i+1) for i in range(len(b))]; u = v = arb(0)
        for c in reversed(A): u = u*d+c
        for c in reversed(Bp): v = v*d+c
        return u+x*v, A, Bp
    for st in range(steps-1, -1, -1):
        P1 = (P1+h[top]*(E[top-1]*p[top]+h[top]*ph[top]/2))/rs**2; G0 = (G0+h[top]*g[top])/rs; P0 = (P0+h[top]*p[top])/rs
        lo = -LOW+(steps-st); p, ph, g = [{i: f[i-1] for i in range(lo, top+1)} for f in (p, ph, g)]
        for sb in range(sub-1, -1, -1):
            v0 = (1-rs)*(sb+1)/sub; v1 = (1-rs)*sb/sub; d = v0-v1; q0 = 1-v0; mid = 1-(v0+v1)/2; u = st*-math.log(float(rs.mid()))-math.log(float(mid.mid()))
            t = lev(u)/float(mid.mid()); kb = min(range(lo+1, top-1), key=lambda k: abs(float(E[k].mid())-t)); beta = E[kb]; x = (-beta*d).exp()
            np_, nh, ng, TA, TB, SA, SB = {}, {}, {}, arb(0), P0, [arb(0)]*3, [arb(0)]*3
            n0, a_, b_ = sol(G0, [arb(0)], [2*(2*P1-(beta+Yf)*P0)], beta, d, x); SB = [b_[0], b_[1], arb(0)]; nG0 = n0
            inc = lambda y2, y1: [q0*(beta**2-y2)+(1+be)*(beta-y1), beta**2-y2]
            for i in range(top, lo-1, -1):
                acc = i <= kb; np_[i], a1, b1 = sol(p[i], [beta-(E[i-1]+h[i]/2)] if acc else [arb(0)], [], beta, d, x); nh[i], a2, b2 = sol(ph[i], [beta-(E[i-1]+2*h[i]/3)] if acc else [arb(0)], [], beta, d, x)
                if acc: m1 = E[i-1]+h[i]/2; m2 = E[i-1]**2+E[i-1]*h[i]+h[i]**2/3; a = inc(m2, m1); a[0] = a[0]+2*TA; b = [2*TB]
                else: a = [2*((E[i-1]-beta)*a1[0]+h[i]*a2[0]+TA)]; b = [2*((E[i-1]-beta)*b1[0]+h[i]*b2[0]+TB)]
                ng[i], a3, b3 = sol(g[i], a, b, beta, d, x)
                if not acc:
                    TA = TA+h[i]*a1[0]; TB = TB+h[i]*b1[0]
                    for j in range(len(a3)): SA[j] = SA[j]+h[i]*a3[j]
                    for j in range(len(b3)): SB[j] = SB[j]+h[i]*b3[j]
            a = inc(arb(0), arb(0)); a[0] = a[0]+2*TA; g0 = sol(g0, a, [2*TB], beta, d, x)[0]
            J = sol(J, [q0**2*beta**3/3+(1+be)*q0*beta**2/2+ga*beta+SA[0], 2*q0*beta**3/3+(1+be)*beta**2/2+SA[1], beta**3/3+SA[2]], SB, beta, d, x)[0]
            p, ph, g, G0, P0, P1 = np_, nh, ng, nG0, P0*x, P1*x
    # merge the sub-bins; lengths in units of y of up2 are levels/q_exit
    PM = [arb(1)]; PS = [arb(1)]; G = [g0]
    for k in range(1, K+1):
        s = range((k-1)*mm+1, k*mm+1); H = sum((h[i] for i in s), arb(0)); PM.append(sum((h[i]*p[i] for i in s), arb(0))/H); G.append(sum((h[i]*g[i] for i in s), arb(0))/H)
        t = arb(0); pre = arb(0)
        for i in s: t = t+h[i]**2*ph[i]+2*pre*h[i]*p[i]; pre = pre+h[i]
        PS.append(t/H**2)
    out = range(L+1, top+1); Sp = sum((h[i]*p[i] for i in out), P0); Sg = sum((h[i]*g[i] for i in out), G0); Spp = sum((h[i]**2*ph[i]+2*h[i]*p[i]*(E[i-1]-B0) for i in out), 2*(P1-B0*P0))
    return J, PM, PS, G, Sp, Sg, Spp                    # unseen atoms of level density D_: F0 = J+D_ Sg+D_^2 Spp, FX = 2 D_ Sp
if __name__ == '__main__':
    import sys, io, contextlib; sys.argv = ['x', sys.argv[1] if len(sys.argv) > 1 else '1', '1', '1', '16.0', '896', '1024', '1', '1', '3.1']
    with contextlib.redirect_stdout(io.StringIO()): import tab_up
    import time
    for mm, st in ((2, 60), (3, 90)):
        t = time.time(); o = func(tab_up, arb(942)/1024, arb(4.4), 17, arb(1), mm, st, 1, lambda u: 3.104-.922*math.exp(-1.5*u), 3.1); print(mm, o[0].str(12), 'mean p, g bin 17:', o[1][17].str(8), o[3][17].str(8), 'unseen', o[4].str(8), o[5].str(8), o[6].str(8), 'sec', round(time.time()-t, 1))
    o = func(tab_up, arb(942)/1024, arb(4.4), 17, arb(1), 2, 40, 1, lambda u: 3.1, 3.1); c = tab_up.R(3.1); print('sawtooth constant', o[0].str(10), 'exact constant', c.J.str(10))
