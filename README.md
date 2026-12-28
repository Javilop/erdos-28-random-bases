# Sharp upper envelopes for independent random additive bases of order two

**28 December 2026. [How close to one must the inclusion probabilities be?](deletion/thinning.pdf)** Necessary summability conditions for a fixed floor and cap under independent sampling, with a sharp finite scale for dense target families at cap four. [Proof guide and checks](deletion/README.md) · [Earlier revision](https://github.com/Javilop/erdos-28-random-bases/tree/f6728417f5cccb310b9cf7626eb4f180315910cf).

**Follow-up on dependent sampling, 28 December 2026.** [The new paper](dependence/paper.pdf) determines the sharp tradeoff between lower and upper logarithmic limits for two classes of dependent laws. It includes a model with exactly one uniform point in each growing interval. [Proof guide and checks](dependence/README.md) · [Second-order boundary](dependence/positive.pdf). The original independent result below remains available at [the reviewed revision](https://github.com/Javilop/erdos-28-random-bases/tree/1c08016c9534c83cc12da4474d4c190679ccc0a8).

[Paper, eight pages](paper.pdf) · [LaTeX source](paper.tex) · [Finite checks](check.py) · [Sources and related work](SOURCES.md)

**Partial result for [Erdős problem 28](https://erdosproblemaday.com/problem/28).** Include each nonnegative integer $i$ independently with a fixed probability $p_i$. Write $r(n)$ for the number of ordered pairs in the resulting set with sum $n$. An equal pair contributes once. The basis event is eventual coverage, $r(n)>0$ for all sufficiently large $n$.

## What is sharp

For every profile with $p_i\to0$, almost surely on the basis event,

$$
\limsup_{n\to\infty}\frac{r(n)}{\log n}\ge 2e.
$$

If $p_i=O((\log i)^{-1/2})$, then almost surely on the basis event,

$$
\limsup_{n\to\infty}\frac{r(n)-2e\log n}{\log\log n}\ge 2e-1.
$$

One profile with $p_i=O(\sqrt{\log i/i})$ gives a basis and equality in both displays almost surely. All logarithms are natural. The assertions hold for each fixed profile, and the exceptional null set may depend on the input. They impose no smoothness or monotonicity on the probabilities.

Theorem 2 gives the **exact test for nondecreasing ceilings**. For positive, nondecreasing integers $k_n$, a profile with $p_i=O((\log i)^{-1/2})$ achieves the eventual bounds $1\le r(n)<2k_n$ with positive probability if and only if

$$
\sum_{n\ge1}\exp\big(-(k_n!)^{1/k_n}\big)<\infty .
$$

In the convergent case the construction achieves the bounds with probability one. In the divergent case the necessity argument holds for a particular model class even without monotonicity, namely $p_i=O(i^{-\delta})$ for some fixed $\delta>0$.

## Relation to the original question

The Erdős–Turán conjecture concerns **every** asymptotic basis of order two. This paper gives an almost-sure implication for independent sampling with decaying probabilities. It leaves the deterministic conjecture open. Allowing arbitrary deterministic zero-one probabilities would encode every set and would violate the decay hypothesis for infinite sets.

[Dubickas, Theorem 1](https://doi.org/10.37236/13) already obtained a basis with upper coefficient $2e+\varepsilon$ for each fixed small $\varepsilon>0$, together with a positive logarithmic lower bound. Our lower obstruction only assumes eventual coverage. The proposed advances are the universal obstruction in the model, attainment with a single profile, and the finer envelope test. The sharp profile is not claimed to have Dubickas's additional logarithmic floor.

## Review route

1. **Pages 2–3, Lemma 3.** Count unordered distinct pairs as occupied edges of a matching. For two targets, merge independent copies of their common vertices one at a time. The resulting covariance bound is relative to the product of the event probabilities, including at rare positive levels.
2. **Pages 4–5.** Average this error over odd targets in dyadic blocks. Reweight by the inverse of each event probability times a common lower bound. This forces infinitely many failures even at slow divergence. The Poisson masses at zero and at $k$ coincide at mean $(k!)^{1/k}$.
3. **Pages 5–6.** The attaining profile follows the prescribed ceiling. Subtracting $\log i$ before Jensen's inequality introduces a summable kernel, which handles arbitrary upward jumps.
4. **Pages 6–8.** Proposition 4 and Corollary 5 give a separate fixed-profile test for arbitrary deterministic target sets under power decay. Corollary 6 gives the sharp exponent for the frequency of large counts subject to the stated mass bound.

Pages 2–5 suffice to check the first-order lower obstruction. The matching construction requires §4. None of the numerical checks below is a premise of the proof.

## Reproduction

From the repository root, run the following with Python 3.9 or newer and the standard library.

```sh
python3 -IB check.py
```

The program checks 22,528 ordered counts with diagonal and ceiling conventions, 3,597 symmetric-polynomial identities, 1,744 coefficient changes and 5,800 generating-function inequalities. It uses exact integer and rational arithmetic. The final line should read `All checks passed.` These are finite checks of proof steps. The asymptotic conclusions rely on the written argument.

Verify the deposited files with `sha256sum --check SHA256SUMS` or `shasum -a 256 -c SHA256SUMS`. To typeset the note separately, run `mkdir -p build` and `tectonic --untrusted --outdir build paper.tex`. The deposited PDF used Tectonic 0.17.0. PDF metadata can change between builds.

## Credits

Javi Lopez coordinated the work. Astra (OpenAI Codex, GPT-6) developed and drafted the mathematics and prepared the finite checks. Another Codex agent reviewed the argument, located the antecedent by Dubickas, clarified proof details and added the ordered-count check. The omission-only part of the power-decay analysis overlaps our earlier work on random bases for problem 338. We make no claim of formal proof, independent human review or bibliographic priority.
