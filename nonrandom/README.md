# Best nonrandom threshold curves (numerical, not proved)

A nonrandom rule accepts the first observation (t,x) of the planar Poisson model with x <= b(t)/(1-t), b(.) fixed in advance. A constant b gives the hyperbolic thresholds of Gnedin (2007). We know of no earlier computation of the best curves for the last three losses.

| loss | best constant b | best curve found |
|---|---|---|
| r | 2.3318 | 2.3266 (2.32659 in Gnedin & Carreira) |
| (r-1)(r-2) | 4.4716 | 4.349 |
| r(r+1) | 12.7409 | 12.398 |
| r^2 | 10.1995 | 9.914 |

The curves have 13 nodes in the time -log(1-t) and are found by a local minimisation, so the last column is a numerical estimate, neither a proved bound nor a proved minimum.

- `python3 curve.py a` (`r`: r, `f`: (r-1)(r-2), `a`: r(r+1), `b`: r^2); numpy and scipy; about a minute.
- Check with one curve close to the best for r(r+1): `python3 check_curve.py` gives 12.3978; `simulate.cpp` (importance sampling, argument: seed, 30 s) gave 12.3985 +- 0.0010. It prints N, the sum and the sum of squares of the weighted losses, and the same for the weights.
