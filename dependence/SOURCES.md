# Background and scope

The main paper treats two models of random subsets. It leaves the deterministic Erdős–Turán problem open. The [pinned Formal Conjectures statement](https://github.com/google-deepmind/formal-conjectures/blob/1e83955247b4c9412e4bd6d6185f8ae467ef0070/FormalConjectures/ErdosProblems/28.lean) uses ordered counts, with the diagonal once.

## What was already available

* [J. Lopez, Sharp upper envelopes for independent random additive bases of order two, revision 1c08016](https://github.com/Javilop/erdos-28-random-bases/tree/1c08016c9534c83cc12da4474d4c190679ccc0a8) and the [EPAD review](https://erdosproblemaday.com/submission/z95j9r). The independent case at zero floor, the second coefficient there, the balancing point for nondecreasing ceilings and the summability test are from that paper. We reuse its dyadic weighting, balancing and reference-weight construction. For independent power-decaying profiles its Proposition 4 already controls rare positive levels, and the same optimization of rates is available in that setting. We make no separate claim for that special case.
* [A. Dubickas, A basis of finite and infinite sets with small representation function, Theorem 1](https://doi.org/10.37236/13), [full text](https://emis.de/ft/5943#page=3). An independent construction gives a positive logarithmic floor with peak coefficient $2e+\varepsilon$. The elementary optimization of the two exponential tails in such constructions should be distinguished from a converse for arbitrary profiles and joint laws.
* [P. Erdős and A. Rényi, Additive properties of random sequences of positive integers](https://www.renyi.hu/~p_erdos/1960-02.pdf#page=11). See Theorems 4–5 for fixed-level and central estimates, and [Theorem 9 and equation (9.6)](https://www.renyi.hu/~p_erdos/1960-02.pdf#page=16) for a rare-event second moment at the scale $p_i=c/\sqrt i$. Its peak has order $\log n/\log\log n$ in the absence of an eventual coverage demand.
* [C. Táfula, Representation functions with prescribed rates of growth](https://arxiv.org/abs/2405.01530), [Theorems 1.3–1.5](https://arxiv.org/pdf/2405.01530#page=3), and [A. Godbole, C. Lim, V. Lyzinski and N. Triantafillou, Sharp threshold asymptotics for the emergence of additive bases](https://arxiv.org/abs/1110.1745). These address prescribed growth, omissions and finite random interval thresholds under different hypotheses.
* [R. Fernández and A. Procacci, Cluster expansion for abstract polymer models](https://arxiv.org/abs/math-ph/0605041). The deletion argument in the main paper belongs to the standard theory of compatible families with small complex weights. We include all estimates needed here. We make no originality claim for that general method.

## What the dependence assumptions change

For bounded-degree dependency graphs, the events that different representations of a given sum occur can coincide exactly. The paper derives a finite compound Poisson expansion with nonnegative intensities from active clique components. A bounded interval of adjacent levels avoids lattice obstructions. For pairs of sums some correlations remain large, and charging their total cost separately is essential.

For independent blocks with at most one selected integer each, the dependency degrees can be unbounded. The two-target expansion uses alternating paths and a weight estimate for each block. This gives a sharp example with one uniform choice in each growing interval. Under the product law with those same marginals, almost surely infinitely many of these intervals are empty. Conditioning that product law on one success throughout does not transfer an almost sure theorem.

The positive-floor curve concerns a converse over both classes with only $p_i\to0$. The exact envelope result uses the respective additional decay assumptions. [The supplement](positive.pdf) gives the second-order tradeoff at a positive floor using the main estimates.

## Scope of the comparison

The recent preprints [A. Astronage, Theorem L and Corollary T](https://hexagonmath.org/pdf/2612.00888v1#page=1) and [C. Fang, Theorem 1](https://hexagonmath.org/pdf/2612.01527v1#page=1) describe deterministic constructions with sublogarithmic counts and with prescribed positive logarithmic limits. Neither result is used in the proof. Our hypotheses are on a sampling law, and conclusions hold up to null events for that law.

The [EPAD tracker for problem 28](https://erdosproblemaday.com/problem/28) also records finite examples and prefix obstructions by [D. Balsa](https://erdosproblemaday.com/submission/80b3eo), [D. Balsa](https://erdosproblemaday.com/submission/9bct35) and [I. Ameztoy](https://erdosproblemaday.com/submission/qtnmkj), and deterministic statements by [I. Rosales](https://erdosproblemaday.com/submission/9qaxdp) and [a subsequent submission](https://erdosproblemaday.com/submission/tpvhm6). These concern different criteria. Comparison as of 28 December 2026 UTC. A search cannot establish priority or exclude concurrent work.


For the earlier deterministic limit $1/4$ in problem 66, see [EPAD's independent rebuild of the Epoch AI release](https://erdosproblemaday.com/day/66-representation-counts-log-n-limit-lean-proof-rebuilt). This deterministic contribution is separate from the probabilistic converse here.
