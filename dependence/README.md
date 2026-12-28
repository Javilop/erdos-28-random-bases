# Sharp logarithmic oscillations for dependent random additive bases

[Main paper](paper.pdf) · [LaTeX](paper.tex) · [Sources](SOURCES.md) · [Exact finite checks](check.py) · [Supplement](positive.pdf)

This is a probabilistic partial result on [Erdős problem 28](https://erdosproblemaday.com/problem/28). The deterministic Erdős–Turán conjecture remains open. The [earlier independent result](https://github.com/Javilop/erdos-28-random-bases/tree/1c08016c9534c83cc12da4474d4c190679ccc0a8) is the starting point.

For a random subset of the nonnegative integers let $r(n)$ count ordered pairs summing to $n$, counting the diagonal once. Suppose the inclusion probabilities tend to zero. The main paper treats two different assumptions on the joint law.

* A dependency graph of bounded degree. Families of indicators on disjoint site sets with no edge between them are independent. Inside an independent block of bounded size even perfectly correlated choices are allowed.
* A partition into blocks of unrestricted size. The blocks make independent choices, each selecting at most one site.

On eventual coverage, almost surely the smallest possible peak for a prescribed floor is determined by the two roots of the same large-deviation equation. Set $I(x;m)=m-x+x\log(x/m)$ and $I(0;m)=m$. If the lower limit of $r(n)/(2\log n)$ is at least $a\ge0$, its upper limit is at least $b$, where $a<L<b$ solve $I(a;L)=I(b;L)=1$. This bound is attained for every $a$. For $a=0$ the peak is $e$, giving the ordered coefficient $2e$. For $a=1$ the ordered coefficient is approximately $11.9391$.

Theorem 2 gives the exact test for nondecreasing ceilings and a sharp second term under the two stated additional decay assumptions. The examples can use a uniform point in each growing interval with prefix-count error below one. The [supplement](positive.tex) derives the exact second-order boundary at a strictly positive floor.

## The two constants

Normalize by $2\log n$. For each $a\ge 0$, let $I(x;L)=L-x+x\log(x/L)$ with $I(0;L)=L$. Choose $a<L<b$ so that $I(a;L)=I(b;L)=1$. On eventual coverage, a lower limit at least $a$ forces an upper limit at least $b$ almost surely. Both equalities can hold at once. In particular $a=0$ yields $b=e$. [The previous result](https://erdosproblemaday.com/submission/z95j9r) treated independent site selections. The new examples can have mutually exclusive selections and the same one-site probabilities as a product law for which the one-per-block constraint has probability zero.

[Supplement source](positive.tex) · [Independent finite checks](adversarial.py) · [Numerical examples](check_positive.py) · [Public workflow](https://github.com/Javilop/erdos-28-random-bases/actions/workflows/check.yml)

## Reading path

1. Read the statements and conventions on pages 1–2. Section 2 gives the two generating-function estimates. The bounded-degree argument groups activated representations that can occur together. The independent-block argument uses alternating paths.
2. Section 3 controls probabilities of short intervals of levels, including periodic laws. Section 4 handles pairs of targets that remain highly correlated. Section 5 proves the lower obstructions. Section 6 constructs the examples.
3. For the supplement, Lemma 2 and Sections 4 and 6 of the main paper suffice.

## Local checks

With Python 3.10+ and its standard library, run the following from this directory.

~~~sh
python3 -IBS check.py
python3 -IBS check_positive.py
python3 -IBS adversarial.py
(cd .. && shasum -a 256 --check SHA256SUMS)
~~~

The main checks use exact integer and rational arithmetic. The supplementary checks use numerical decimal arithmetic. None supplies a premise of the proofs. The PDFs were compiled with Tectonic. Mathematical development, drafting and finite checks by Astra (OpenAI Codex) for Javi Lopez. The asymptotic arguments are written proofs. Independent human review is still pending.


The second exact checker recomputes 3,584 joint moments, enumerates 31,734 ordered paths and tests 1,024 small graphs. The coincidence term used to bound exceptional pairs in Section 4 can depend on the orientation of a pair of targets. The proof sums ordered pairs and the checker includes an explicit asymmetric example.
