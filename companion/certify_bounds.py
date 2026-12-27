"""Confidence bounds for V from the batch sums written by robbins_pdb (bounded scores): betting with a fixed bet.

Lower side.  The scores S- are independent and identically distributed, S- >= a surely, and mu- = E S- <= V <= 7/3.
For 0 < lam <= 1/(7/3 - a) the factors 1 + lam (S- - m) are nonnegative for every m <= 7/3, their product K(m) over the
sample is nonincreasing in m, and E K(mu-) = 1.  By Markov's inequality P(K(mu-) >= 1/alpha) <= alpha, so
        l = sup{ m <= 7/3 : K(m) >= 1/alpha }      satisfies      P(l > mu-) <= alpha :
V >= l with confidence 1 - alpha at this sample size (no limit theorem is used).
Upper side, in the same way: S+ <= b surely, mu+ = E S+ >= V >= 1, K+(m) = prod (1 - lam (S+ - m)), 0 < lam <= 1/(b - 1),
        u = inf{ m >= 1 : K+(m) >= 1/alpha }       satisfies      P(u < mu+) <= alpha.

The program writes, for the bet lam and a reference point m0 fixed before the run,
        A0 = sum log(1 + lam (S - m0)),   A1 = sum 1 / (1 + lam (S - m0))          (lower side; signs changed on the upper side).
log K is concave in m; its derivative at m0 is -lam A1 and its second derivative is at least
-lam^2 n / (1 + lam (Smin - mm))^2 between m and m0 (mm the larger of the two, Smin the smallest score of the sample), so
        log K(m) >= A0 - lam A1 (m - m0) - (lam^2 n / 2) (m - m0)^2 / (1 + lam (Smin - max(m, m0)))^2 ,
and likewise on the upper side with the largest score.  The bounds returned are the best m on a grid of step 1e-7 for which
this lower estimate of log K(m) reaches log(1/alpha).  Rational arithmetic; the sums in the file are taken as given.

Usage: python certify_bounds.py batches.csv plan.json
"""
import csv, json, math, sys
from fractions import Fraction as Fr

def certify(rows, plan, alpha=None):
    alpha = Fr(str(plan["alpha_per_side"])) if alpha is None else Fr(str(alpha))
    thr = Fr(math.log(1.0/float(alpha))) + Fr(1, 10**12)            # an upper bound of log(1/alpha)
    n = sum(int(r["n"]) for r in rows)
    A0 = sum(Fr(float(r["sumL0"])) for r in rows); A1 = sum(Fr(float(r["sumL1"])) for r in rows)
    B0 = sum(Fr(float(r["sumU0"])) for r in rows); B1 = sum(Fr(float(r["sumU1"])) for r in rows)
    smin = Fr(min(float(r["minSm"]) for r in rows)); smax = Fr(max(float(r["maxSp"]) for r in rows))
    nviol = sum(int(r["nviol"]) for r in rows)
    mean_lo = sum(Fr(float(r["sumSm"])) for r in rows)/n; mean_up = sum(Fr(float(r["sumSp"])) for r in rows)/n
    C, B, gs, L = (Fr(str(plan[k])) for k in ("mcap", "psicap", "gslack", "L"))
    a = -(C + gs + Fr(1, 2)); b = B + gs + Fr(4, 3)/(L*L)             # sure bounds: S- >= a, S+ <= b
    lamlo, m0lo, lamup, m0up = (Fr(float(plan[k])) for k in ("lamlo", "m0lo", "lamup", "m0up"))
    checks = {
        "no departure counted by the program (nviol = 0)": nviol == 0,
        "smallest lower score >= a": smin >= a,
        "largest upper score <= b": smax <= b,
        "bet of the lower side admissible: lam <= 1/(7/3 - a)": 0 < lamlo <= 1/(Fr(7, 3) - a),
        "bet of the upper side admissible: lam <= 1/(b - 1)": 0 < lamup <= 1/(b - 1),
    }
    step = Fr(1, 10**7)
    def low(m):
        den = 1 + lamlo*(smin - max(m, m0lo)); assert den > 0
        return A0 - lamlo*A1*(m - m0lo) - lamlo*lamlo*n/2*(m - m0lo)**2/(den*den)
    def upp(m):
        den = 1 - lamup*(smax - min(m, m0up)); assert den > 0
        return B0 + lamup*B1*(m - m0up) - lamup*lamup*n/2*(m - m0up)**2/(den*den)
    l = Fr(math.floor(mean_lo/step))*step
    while low(l) < thr: l -= step
    while l + step <= Fr(7, 3) and low(l + step) >= thr: l += step
    u = Fr(math.ceil(mean_up/step))*step
    while upp(u) < thr: u += step
    while u - step >= 1 and upp(u - step) >= thr: u -= step
    return dict(n=n, alpha_per_side=float(alpha), lower_bound=float(l), upper_bound=float(u), width=float(u - l),
                mean_lower_score=float(mean_lo), mean_upper_score=float(mean_up), a=float(a), b=float(b),
                min_lower_score=float(smin), max_upper_score=float(smax), log_wealth_at_lower=float(low(l)), log_wealth_at_upper=float(upp(u)),
                threshold=float(thr), checks=checks, valid=all(checks.values()))

if __name__ == "__main__":
    rows = list(csv.DictReader(open(sys.argv[1]))); plan = json.load(open(sys.argv[2]))
    out = certify(rows, plan)
    for k, v in out.items(): print(f"{k}: {v}")
