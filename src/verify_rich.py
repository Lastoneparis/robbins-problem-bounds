"""Independent recomputation of the paths dumped by robbins_pdb (bounded-score version of robbins_pd).
Everything is recomputed from the atoms alone: the compensator by numerical quadrature of its definition, thresholds
against brute-force roots, ranks, jumps, candidates, the frozen-rank bound from its integral definition (also with the
grouped far atoms), the two scores; and, for the caps: the stopping rule, the two guards, the inequalities that the
proof of the almost sure bounds uses, and the bounds themselves."""
import math, bisect, sys, json, warnings
import numpy as np
from scipy.optimize import brentq
from scipy.integrate import quad

def verify(path, L=20.0, CAP=8.0, C=0.06, DELTA=0.06, ETA=0.0, MUS=1.0, TMAX=7.0, C0=None, C1=0.0, D0=None, D1=0.0, CMAX=0.5,
           MCAP=0.0, PSICAP=0.0, GSLACK=1.0, NSLAB=0, NTEST=0, NQ=5, GJUMP=1.5, EXTMAX=6000):
    J = 7.0/3.0; warnings.filterwarnings("ignore", message="The maximum number of subdivisions")
    def p2(w): return 1.0 - w/3.0 if w <= 2.0 else 4.0/(3.0*w*w)
    def pt(w): return (1.0 - w/3.0 - ETA*w*(2.0 - w)) if w <= 2.0 else MUS*4.0/(3.0*w*w)
    def pint_to_L(r): return (2.0 - 4.0/(3*L) - r + r*r/6.0) if r <= 2.0 else (4.0/(3*r) - 4.0/(3*L))
    GLx, GLw = np.polynomial.legendre.leggauss(16)
    def Ytrue(xs, tau):
        s = math.exp(-tau); return J + sum(p2(x*s) for x in xs) + 4.0*math.expm1(tau)/(3*L)
    def Ytil(xs, tau):
        s = math.exp(-tau); return J + sum(pt(x*s) for x in xs) + MUS*4.0*math.expm1(tau)/(3*L)
    def ideal_root(xs, tau, DELTA):
        s = math.exp(-tau); Y = Ytil(xs, tau)
        lev = [x*s for x in xs if x*s < CAP]; edges = [0.0] + lev + [CAP]
        for m in range(len(edges) - 1):
            lo, hi = edges[m], edges[m+1]
            f = lambda z: 1.0 + m + z - Y - p2(z) + DELTA
            if f(lo) >= 0.0: return lo
            if f(hi) >= 0.0: return brentq(f, lo, hi, xtol=1e-15, rtol=1e-15)
        return CAP
    def lam_groups(levels, counts):
        """1 = int_phi^{n+1} du / a(u),  a(u) = int_0^inf (u - k(x))^+ dx,  k(x) = 1 + #{atoms below x}; atoms given as
        ascending distinct levels with multiplicities."""
        e = np.asarray(levels, float); nb = np.concatenate(([0], np.cumsum(np.asarray(counts, np.int64)))).astype(float)
        if len(e) == 0: return 1.0
        gaps = np.diff(np.concatenate(([0.0], e)))
        a = lambda u: float(np.sum(gaps*np.maximum(u - 1.0 - nb[:-1], 0.0)))
        acc = 0.0
        for g in range(len(e) - 1, -1, -1):
            lo_u, hi_u = 1.0 + nb[g], 1.0 + nb[g+1]
            seg = quad(lambda u: 1.0/a(u), lo_u, hi_u, epsabs=1e-13, epsrel=1e-13)[0] if g >= 1 else float("inf")
            if acc + seg >= 1.0:
                need = 1.0 - acc
                return brentq(lambda u0: quad(lambda u: 1.0/a(u), u0, hi_u, epsabs=1e-13, epsrel=1e-13)[0] - need, lo_u + 1e-12*(hi_u - lo_u), hi_u, xtol=1e-13)
            acc += seg
    def lam_slabs(levels, counts, ns):
        """bound with loss 1 + #{atoms below} + r x on ns slabs; a(v) from its definition as a sum over the cells"""
        ns = int(ns); e = np.r_[0.0, np.asarray(levels, float)]; nb = np.r_[0.0, np.cumsum(np.asarray(counts, float))]; gaps = np.diff(e)
        if len(gaps) == 0: return 1.0
        v = nb[-1] + 1.0
        for i in range(ns):
            kap = 1.0 + nb + (i/ns)*e; left = 1.0/ns; j = int(np.searchsorted(kap[:-1], v, side="left")) - 1
            while left > 0.0 and j >= 0:
                av = float(np.sum(gaps[:j+1]*(v - kap[:j+1]))); ak = float(np.sum(gaps[:j]*(kap[j] - kap[:j]))) if j else 0.0; sl = e[j+1]
                need = math.log(av/ak)/sl if ak > 0.0 else float("inf")
                if need >= left: v -= av*(-math.expm1(-sl*left))/sl; left = 0.0
                else: v = float(kap[j]); left -= need; j -= 1
        return v
    keys = ["xi", "alpha", "root0", "comp", "M", "fb", "thr_end", "g", "cand", "lam", "lam_ext", "psi", "Sminus", "Splus"]
    maxerr = {k: 0.0 for k in keys}
    cnt = dict(paths=0, intervals=0, arrivals=0, enter=0, x2=0, soft=0, ctests=0, forced=0, fallback=0, modes=[0, 0, 0, 0], N_mismatch=0, inA_mismatch=0,
               lam_ext_checked=0, inA=0, reasons=[0, 0, 0], short_intervals=0)
    bad = dict(stop_missed=0, guardM=0, guardPsi=0, supM=0, supPsi=0, gamma_lo=0, gamma_hi=0, G_bound=0, jump=0, rank=0, reason=0, score_bound=0, Y_monotone=0, q_bound=0, theta_above_cell=0, qabs=0)
    ext = dict(maxM=-1e300, maxPsi_before=-1e300, max_jump=-1e300, max_G=-1e300, minSm=1e300, maxSp=-1e300, max_riseM_used=0.0, max_risePsi_used=0.0)
    track = [0.0, 0.0, 0.0, 0.0]; tsum = [0.0, 0.0, 0.0, 0.0]
    def upd(k, v):
        if v > maxerr[k]: maxerr[k] = v
    ZQ = np.array([0.0,0.4,0.8,1.2,1.6,2.0,2.5,3.0,3.6,4.4,5.5,7.0,9.0,12.0,15.5,20.0]); qon = 0; qm = 0; qA = qB = 0.0; qv = np.zeros(16)
    def qfun(z):                               # the response correction: the piece at the threshold extended downwards
        if not qon: return 0.0
        return qA + qB*z if z <= ZQ[qm+1] else float(np.interp(z, ZQ, qv))
    def qint(th, absval=False):                # its integral from th to L, cell by cell
        if not qon: return 0.0
        pts = [th] + [y for y in ZQ[qm+1:] if y > th]; tot = 0.0
        for lo, hi in zip(pts[:-1], pts[1:]):
            tot += 0.5*(hi-lo)*((abs(qfun(lo)) + abs(qfun(hi))) if absval else (qfun(lo) + qfun(hi)))   # linear on each cell
        return tot
    xs = []; M = 0.0; runmin = float("inf"); splus = None; cur = None; groups = []; last_lam = None; t_forced = None
    for ln in open(path):
        f = ln.split(); t = f[0]
        if t == "P":
            xs = []; M = 0.0; runmin = float("inf"); splus = None; cur = None; groups = []; last_lam = None; t_forced = None; cnt["paths"] += 1
        elif t == "Q":
            qon = int(f[1]); qm = int(f[2]); qv = np.array([float(x) for x in f[3:19]])
            qB = (qv[qm+1] - qv[qm])/(ZQ[qm+1] - ZQ[qm]); qA = qv[qm] - qB*ZQ[qm]
            if np.max(np.abs(qv)) > 0.2 + 1e-12: bad["q_bound"] += 1
        elif t == "I":
            a, dl = float(f[1]), float(f[2]); mode, k = int(f[3]), int(f[4]); r0, v = float(f[5]), float(f[6])
            al = [float(x) for x in f[7:12]]; Wr_d, comp_d, Mb_d = float(f[12]), float(f[13]), float(f[14]); n_d, nlo_d, fb_d = int(f[15]), int(f[16]), float(f[17]); C, DELTA, xi_d = float(f[18]), float(f[19]), float(f[20])
            cnt["intervals"] += 1; cnt["modes"][mode] += 1; tsum[mode] += dl
            s = math.exp(-a); lev = [x*s for x in xs]; xa = np.asarray(xs, float); levk = xa[:k]*s
            def Yt(tau):
                w = xa*math.exp(-tau)
                return J + float(np.sum(np.where(w <= 2.0, 1.0 - w/3.0 - ETA*w*(2.0 - w), MUS*4.0/(3.0*np.maximum(w, 1e-300)**2)))) + MUS*4.0*math.expm1(tau)/(3*L)
            assert len(xs) == n_d
            assert all(lev[j] <= 2.0 + 1e-9 for j in range(nlo_d)) and all(lev[j] >= 2.0 - 1e-9 for j in range(nlo_d, n_d))
            a0 = J + nlo_d - MUS*4.0/(3*L); a1 = -sum(lev[:nlo_d])*(1.0/3.0 + 2*ETA); a2 = MUS*(4.0/3.0)*sum(1.0/(w*w) for w in lev[nlo_d:])
            a3 = MUS*4.0*math.exp(a)/(3*L); a4 = ETA*sum(w*w for w in lev[:nlo_d])
            for u_, v_ in zip(al, (a0, a1, a2, a3, a4)): upd("alpha", abs(u_ - v_)/(1.0 + abs(v_)))
            upd("alpha", abs(sum(lev[:k]) - Wr_d)/(1.0 + abs(Wr_d)))
            upd("root0", abs(ideal_root(xs, a, DELTA) - r0))
            if C1 != 0.0 or D1 != 0.0:
                rb = ideal_root(xs, a, D0); kb = sum(1 for w in lev if w < rb)
                g0 = rb*(1.0 - Ytil(xs, a)) + 0.5*rb*rb + sum(rb - w for w in lev[:kb]) + pint_to_L(rb)
                hh = 1e-6; Ydot = (Ytil(xs, a + hh) - Ytil(xs, a))/hh + MUS*4.0*math.expm1(a)/(3*L)
                xi = max(0.0, -(Ydot + g0))/rb
                upd("xi", abs(xi - xi_d)); upd("xi", abs(min(C0 + C1*xi_d, CMAX) - C)); upd("xi", abs(min(D0 + D1*xi_d, CMAX) - DELTA))
            def thr(u):
                if mode == 0: return r0*math.exp(-u)
                if mode == 2: return r0
                if mode == 3: return r0 + v*u
                return 0.75*(Yt(a + u) - k - DELTA)
            def gamma(u):
                th = thr(u); Yu = Yt(a + u); eu = math.exp(-u)
                return th*(1.0 + C - Yu) + 0.5*th*th + float(np.sum(np.maximum(th - levk*eu, 0.0))) + pint_to_L(th) - qint(th)
            def integ(u): return 0.5*u*sum(wg*gamma(0.5*u*(xg + 1.0)) for xg, wg in zip(GLx, GLw))
            comp = integ(dl); qab = float(f[21])
            if qon and max(thr(0.0), thr(dl)) > ZQ[qm+1] + 1e-9 and qm < 14: bad["theta_above_cell"] += 1
            if qint(min(thr(0.0), thr(dl)), True) > qab + 1e-9: bad["qabs"] += 1
            upd("comp", abs(comp - comp_d)); upd("M", abs(M - Mb_d))
            Ystart = Yt(a); Yend = Yt(a + dl); thr_end = thr(dl); thr_max = r0 if mode in (0, 2) else thr_end
            fb = 1.0 + n_d + L - (M + (thr_max*max(Yend - 1.0 - C, 0.0) + qab)*dl)
            upd("fb", abs(fb - fb_d)/(1.0 + abs(fb))); runmin = min(runmin, fb)
            track[mode] = max(track[mode], abs(ideal_root(xs, a + dl*(1 - 1e-12), DELTA) - thr_end))
            # ---- caps: the path was not stopped, so the caps were not reached at the last event; guards; what the proof uses
            psi0 = Ystart - M; before = splus is None
            if MCAP > 0.0 and not (M < MCAP): bad["stop_missed"] += 1
            if PSICAP > 0.0 and before and not (psi0 < PSICAP): bad["stop_missed"] += 1
            riseM_ub = (thr_max*max(Yend - 1.0 - C, 0.0) + qab)*dl; risePsi_ub = (Yend - Ystart) + dl*(0.5*thr_max*thr_max + k*thr_max + 2.0 + qab)
            if MCAP > 0.0:
                ext["max_riseM_used"] = max(ext["max_riseM_used"], riseM_ub/(MCAP + GSLACK - M))
                if riseM_ub > (MCAP + GSLACK - M)*(1 + 1e-9) + 1e-12: bad["guardM"] += 1
            if PSICAP > 0.0 and before:
                ext["max_risePsi_used"] = max(ext["max_risePsi_used"], risePsi_ub/(PSICAP + GSLACK - psi0))
                if risePsi_ub > (PSICAP + GSLACK - psi0)*(1 + 1e-9) + 1e-12: bad["guardPsi"] += 1
            if Yend < Ystart - 1e-12: bad["Y_monotone"] += 1
            for q in range(1, NQ + 1):
                u = dl*q/NQ; Mu = M - integ(u); Yu = Yt(a + u); th = thr(u); gm = gamma(u)
                ext["maxM"] = max(ext["maxM"], Mu)
                if MCAP > 0.0 and Mu > MCAP + GSLACK + 1e-9: bad["supM"] += 1
                if before:
                    ext["maxPsi_before"] = max(ext["maxPsi_before"], Yu - Mu)
                    if PSICAP > 0.0 and Yu - Mu > PSICAP + GSLACK + 1e-9: bad["supPsi"] += 1
                if -gm > th*max(Yu - 1.0 - C, 0.0) + qab + 1e-9: bad["gamma_lo"] += 1
                if gm > 0.5*th*th + k*th + 2.0 + qab + 1e-9: bad["gamma_hi"] += 1
                G = 1.0 + k + th - Yu + C; ext["max_G"] = max(ext["max_G"], G)
                if G > GJUMP + 1e-9: bad["G_bound"] += 1
                if th > thr_max + 1e-12: bad["G_bound"] += 1
            M -= comp; cur = dict(a=a, dl=dl, k=k, Yend=Yend, thr_end=thr_end, C=C)
        elif t == "A":
            tt, z, x, N_d, inA_d, g_d, Ma_d, cand_d, thr_d, Yend_d = float(f[1]), float(f[2]), float(f[3]), int(f[4]), int(f[5]), float(f[6]), float(f[7]), float(f[8]), float(f[9]), float(f[10])
            cnt["arrivals"] += 1
            assert abs(tt - (cur["a"] + cur["dl"])) < 1e-12 and abs(x - z*math.exp(tt)) < 1e-9*(1 + x) and 0.0 < z < L
            N = bisect.bisect_left(xs, x)
            if N != N_d: cnt["N_mismatch"] += 1
            upd("thr_end", abs(cur["thr_end"] - thr_d)); upd("thr_end", abs(cur["Yend"] - Yend_d))
            inA = z < cur["thr_end"]; cnt["inA"] += int(inA)
            if int(inA) != inA_d: cnt["inA_mismatch"] += 1
            if inA and N > cur["k"]: bad["rank"] += 1
            g = (1.0 + min(N, cur["k"]) + z - cur["Yend"] + cur["C"]) if inA else p2(z) - qfun(z)
            ext["max_jump"] = max(ext["max_jump"], g)
            if g > GJUMP + 1e-9: bad["jump"] += 1
            upd("g", abs(g - g_d)); M += g; upd("M", abs(M - Ma_d))
            cand = 1.0 + N + z - M; upd("cand", abs(cand - cand_d)); runmin = min(runmin, cand)
            if inA and splus is None: splus = cand
            xs.insert(N, x)
        elif t == "E":
            tt, x = float(f[1]), float(f[2]); cnt["enter"] += 1
            assert abs(x - L*math.exp(tt)) < 1e-9*(1 + x) and (not xs or x > xs[-1]); xs.append(x)
        elif t == "X": cnt["x2"] += 1
        elif t == "S": cnt["soft"] += 1
        elif t == "G": groups.append((float(f[1]), int(f[2])))
        elif t == "C":
            tt, lam_d, psi_d, rm_d = float(f[1]), float(f[2]), float(f[3]), float(f[4]); cnt["ctests"] += 1
            s = math.exp(-tt); last_lam = lam_slabs([x*s for x in xs], [1]*len(xs), NTEST) if NTEST and len(xs) < 400 else lam_groups([x*s for x in xs], [1]*len(xs))
            upd("lam", abs(last_lam - lam_d)); upd("Sminus", abs(runmin - rm_d)); upd("psi", abs((Ytrue(xs, tt) - M) - psi_d))
        elif t == "T":
            tt, lam_d, Y0_d, rm_d, nfar, reason = float(f[1]), float(f[2]), float(f[3]), float(f[4]), int(f[5]), int(f[6])
            assert sum(c_ for _, c_ in groups) == nfar and abs(tt - (cur["a"] + cur["dl"])) < 1e-12
            psi_now = Ytrue(xs, tt) - M; before = splus is None
            want = 0 if abs(tt - TMAX) < 1e-12 else 1 if (MCAP > 0.0 and M >= MCAP) else 2 if (PSICAP > 0.0 and before and psi_now >= PSICAP) else -1
            if want != reason: bad["reason"] += 1
            cnt["reasons"][reason] += 1
            s = math.exp(-tt); lv = [x*s for x in xs] + [e_ for e_, _ in groups]; ct = [1]*len(xs) + [c_ for _, c_ in groups]
            assert all(lv[i] < lv[i+1] for i in range(len(lv) - 1))
            if len(lv) <= EXTMAX:
                last_lam = lam_slabs(lv, ct, NSLAB) if NSLAB else lam_groups(lv, ct); upd("lam_ext", abs(last_lam - lam_d)/(1.0 + abs(lam_d))); cnt["lam_ext_checked"] += 1
            else: last_lam = lam_d
            upd("psi", abs(Ytrue(xs, tt) - Y0_d)/(1.0 + abs(Y0_d))); upd("Sminus", abs(runmin - rm_d)); t_forced = tt
        elif t == "F":
            Sm_d, Sp_d, Tst, rho, forced, fallback = float(f[1]), float(f[2]), float(f[3]), float(f[4]), int(f[5]), int(f[6])
            cnt["forced"] += forced; cnt["fallback"] += fallback
            ext["minSm"] = min(ext["minSm"], Sm_d); ext["maxSp"] = max(ext["maxSp"], Sp_d)
            if MCAP > 0.0 and Sm_d < -(MCAP + GSLACK + GJUMP - 1.0) - 1e-9: bad["score_bound"] += 1
            if PSICAP > 0.0 and Sp_d > PSICAP + GSLACK + 0.5 + 1e-9: bad["score_bound"] += 1
            if forced:
                upd("Sminus", abs(min(runmin, last_lam - M) - Sm_d)/(1.0 + abs(Sm_d)))
                if fallback: assert splus is None; upd("Splus", abs((Ytrue(xs, t_forced) - M) - Sp_d)/(1.0 + abs(Sp_d)))
                else: upd("Splus", abs(splus - Sp_d))
            else:
                assert last_lam - M >= runmin - 1e-9
                upd("Sminus", abs(runmin - Sm_d)); upd("Splus", abs(splus - Sp_d))
    return dict(counts=cnt, maxerr=maxerr, bad=bad, extremes=ext, track=track, time_by_mode=tsum)

if __name__ == "__main__":
    kw = {}
    for a in sys.argv[2:]:
        k, v = a.split("="); kw[k] = float(v)
    print(json.dumps(verify(sys.argv[1], **kw)))
