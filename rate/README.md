# The rate of convergence in Robbins' problem is (log n)/n

[rate.pdf](rate.pdf) (8 pages). Let v_n be the least expected rank with n observations and V its limit. Gnedin & Carreira (arXiv:2612.20230) proved c/n <= V - v_n <= C sqrt(log n / n) and asked for the true order (Section 9, problem 1). The paper proves

    c (log n)/n <= V - v_n <= C (log n)/n     (n >= 2).

It also proves, for the optimal rule of the limiting Poisson model:
- the threshold satisfies (1-t) H_t -> 2 in probability (the asymptotics suggested in their problem 5);
- the rule is still running at time t with a probability of exact order (1-t)^2;
- the selected rank has infinite variance.

The proof does not use a computer. Two scripts illustrate the result:
- `python3 table.py`: n (V - v_n)/log n from the values of v_n published by Gnedin & Carreira, with V = 2.3065;
- `python3 memoryless.py`: the same quotient for the best rule with thresholds fixed in advance, up to n = 800 (numpy, scipy; about a minute).

Checked by several separate readings with the AI system that helped to write it (Claude, Anthropic). Not peer reviewed.
