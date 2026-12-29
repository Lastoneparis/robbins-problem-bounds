# Finite computations that converge to V

[convergence.pdf](convergence.pdf): for every loss of at most power growth, V is the common limit of two values L <= U, each given by a finite dynamic program on lists of counts. L is a lower bound of V; U is an upper bound up to an error of order sqrt(log n / n), with a constant that is not computed. Also: rules with finite memory come arbitrarily close to V, and the family of rules behind our upper bounds has infimum V.

Not covered: the efficient lower bounds in `../quadratic/`, for which we have no proof of convergence. The programs of the theorem are too slow to give good numbers.

Credits: the rate and the construction for the loss r are due to Gnedin & Carreira (arXiv:2612.20230, Theorem 5.2), the lower cell value for r is essentially Prellberg's discretisation, and Brice, Bruss, Majumdar & Raskin (arXiv:2608.27419) proved convergence of a related upper cell value for fixed n.

`python3 cells.py 'r(r+1)' 3 10 40 100` prints L and U for n = 3 with 10, 40 and 100 cells (losses `r`, `r2`, `r(r+1)`; rational arithmetic).
