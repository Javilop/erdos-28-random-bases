# Sources and scope of comparison

The proofs in [the paper](paper.pdf) use elementary estimates, including Stirling's formula, elementary moment bounds and the first Borel–Cantelli lemma. The papers below locate the problem and compare statements. None is needed as an unproved assertion about random additive bases.

## Closest antecedents

* [Artūras Dubickas (2012), Theorem 1 and its proof](https://emis.de/ft/5943#page=3), [journal DOI](https://doi.org/10.37236/13). In the ordered convention, for fixed $0<\varepsilon<1/2$ he constructs a basis with $0.1\varepsilon^2\log n\le r(n)\le(2e+\varepsilon)\log n+O_\varepsilon(1)$. His proof exploits independent random trials and a summable upper-tail bound. In particular the appearance of $2e$ in a probabilistic construction predates this note. We ask for a lower obstruction across arbitrary decaying profiles and a sharp characterization at the endpoint with no prescribed positive logarithmic floor.
* [P. Erdős and A. Rényi (1960), Theorems 4 and 5](https://www.renyi.hu/~p_erdos/1960-02.pdf#page=11). Fixed-level frequencies with a limiting Poisson mean and normal approximation in a growing-mean regime serve as background. Central-limit estimates alone do not control the rare positive levels used in our argument.
* [C. Táfula, Representation functions with prescribed rates of growth, Theorems 1.3–1.5](https://arxiv.org/pdf/2405.01530#page=3). Theorem 1.5 gives infinitely many omissions almost surely for a specified independent model with subcritical expected count. See also [An extension of the Erdős–Tetali theorem](https://arxiv.org/abs/1807.10200), including the correction notice. We do not rely on an earlier version of its main theorem.
* [A. Godbole, C. M. Lim, V. Lyzinski and N. Triantafillou](https://arxiv.org/abs/1110.1745) study a finite random subset of an interval with a homogeneous parameter depending on the interval. Our probability space uses one infinite sequence of independent variables.

## Scope of problem 28

* [P. Erdős and P. Turán (1941)](https://doi.org/10.1112/jlms/s1-16.4.212) and [the problem statement in Formal Conjectures](https://github.com/google-deepmind/formal-conjectures/blob/1e83955247b4c9412e4bd6d6185f8ae467ef0070/FormalConjectures/ErdosProblems/28.lean). The ordered convolution counts the diagonal once.
* [P. Erdős (1954)](https://www.renyi.hu/~p_erdos/1954-04.pdf) constructed a basis with a logarithmic upper bound.
* [A. Astronage (2026), Theorem L and Corollary T](https://hexagonmath.org/pdf/2612.00888v1#page=1), [Palomar entry](https://palomar-registry.org/entry.html?id=PALOMAR-2026-12-03-000117&version=1). This preprint gives a thin basis with sublogarithmic ordered counts. Our result concerns probabilities over the sampling law and supplies no deterministic lower bound on this scale.
* The [problem tracker](https://erdosproblemaday.com/problem/28) includes finite examples by [D. Balsa](https://erdosproblemaday.com/submission/9bct35) and [I. Ameztoy](https://erdosproblemaday.com/submission/qtnmkj). [I. Rosales's first submission](https://erdosproblemaday.com/submission/9qaxdp) and [subsequent submission](https://erdosproblemaday.com/submission/tpvhm6) concern deterministic restrictions and constructions. His [logarithmic tests](https://github.com/Iro007/erdos-problem-28/blob/main/log-tests.md) also concern deterministic subsets. We do not use any priority claim in these submissions.
* Our project on problem 338 already studies omissions under power decay. In the two-summand case the ordinary convolution of the probabilities divided by two differs from the mean of the distinct unordered pairs by $p_{n/2}^2/2$ for even $n$. Here we use the off-diagonal mean directly and treat the random diagonal separately. The proof of the positive-level law is included in full.

These comparisons reflect the sources consulted on 27 December 2026. A search cannot establish priority or exclude concurrent work.
