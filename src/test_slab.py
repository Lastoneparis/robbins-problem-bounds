"""Independent check of lam_slab: (1) equals the ODE of its own definition, (2) never exceeds the value of the exact relaxed
problem (loss k(w) + r w), (3) converges to it as slabs are refined and is >= the frozen-rank bound (one slab)."""
import numpy as np, subprocess
from scipy.integrate import solve_ivp
rng = np.random.default_rng(3); worst = dict(def_err=0., above=-9., conv=0., mono=9.)
def cval(ns, e, c): return float(subprocess.run(['src/slab_test'], input=f'{ns} {len(e)}\n' + '\n'.join(f'{x!r} {int(k)}' for x, k in zip(e.tolist(), c)), capture_output=True, text=True).stdout)
for trial in range(60):
    G = int(rng.integers(1, 40)); e = np.sort(rng.uniform(0, rng.choice([3., 10., 30.]), G)); c = np.where(rng.random(G) < .2, rng.integers(2, 6, G), 1)
    E = np.r_[0., e]; nb = np.r_[0, np.cumsum(c)].astype(float)
    def solve(a):                                     # -dv/dr = a(r, v)
        v = nb[-1] + 1.; 
        for lo, hi in zip(np.linspace(0, 1, 9)[:-1], np.linspace(0, 1, 9)[1:]):
            v = solve_ivp(lambda r, y: [-a(min(r, hi - 1e-12), y[0], lo)], (lo, hi), [v], rtol=1e-10, atol=1e-11, max_step=.01, method='DOP853').y[0, -1]
        return v
    gaps = np.diff(E)
    vdef = solve(lambda r, v, lo: np.sum(gaps*np.maximum(v - 1 - nb[:-1] - lo*E[:-1], 0)))       # 8 slabs, own definition (losses kap_j, nothing above the last atom)
    def exact(r, v, lo):                              # int over each cell of (v - 1 - nb - r w)^+, last cell unbounded
        A = np.maximum(v - 1 - nb - r*E, 0); 
        if r < 1e-9: return np.sum(A[:-1]*gaps)
        B = np.r_[np.maximum(v - 1 - nb[:-1] - r*E[1:], 0), 0.]
        return np.sum(A*A - B*B)/(2*r)
    vex = solve(exact); v8, v1, vf = cval(8, e, c), cval(1, e, c), cval(4096, e, c)
    worst['def_err'] = max(worst['def_err'], abs(v8 - vdef)); worst['above'] = max(worst['above'], v8 - vex, vf - vex, v1 - vex); worst['conv'] = max(worst['conv'], vex - vf); worst['mono'] = min(worst['mono'], v8 - v1)
print(worst)
