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

## Three details of the proof

The [revised article](paper.pdf) now incorporates these details in Sections 2, 3 and 6. The prefix argument gives the almost sure interval of subsequential limits for the uniform interval construction.

**Independence in Section 2.** Class $\mathcal G$ assumes independence of the *vectors* on any two disjoint finite site sets with no edge between them. In the graph $H$ on matching edges, two vertices are adjacent when their endpoints overlap or are linked by a site edge. Hence disjoint groups with no edges between them use disjoint endpoint sets with no site edges across groups. The site vector for one group is therefore independent of the vector on the union of all remaining groups. Repeating this argument gives mutual independence of the groups, also after taking the products $U_e$. This proves factorization over components of any induced subgraph. For the greedy independent set $I$ outside the closed neighborhood of $T$, it gives $q(T\cup I)=q(T)\prod_{e\in I}q_e$ even if the variables in $T$ are dependent.

Pairwise independence alone would be insufficient. Two independent fair bits and their sum modulo two are pairwise independent, yet all three cannot equal one.

**The index in Lemma 2.** Choose $j_0(n)$ maximizing $\lambda_{nj}$, breaking ties by the smallest index. Under the hypothesis $Q_n=O(1)$ we have $\sum_{j=1}^J j\lambda_{nj}=\mu_n+O(1)$. Since $\sum_{j=1}^J j=J(J+1)/2$ and $\mu_n\to\infty$, eventually $\lambda_{n j_0(n)}\ge\mu_n/[J(J+1)]$. Split the sequence into the finitely many subsequences with fixed $j_0$. On each infinite subsequence the window length $h=\operatorname{lcm}(1,\ldots,J)$ is divisible by $j_0$. The window sum vanishes at each nontrivial $j_0$-th root of unity. At angular distance $u$ from such a root the integrand is $O(|u|e^{-c\mu_n u^2})$, giving $O(\mu_n^{-1})$ on each such arc. The arc at zero gives the same normalized limit on every subsequence,

$$
\sqrt{2\pi K''(t)}\,\Pr_t(s\le Y_n<s+h)\longrightarrow h.
$$

This proves convergence along the full sequence even if $j_0(n)$ keeps changing.

**The strict prefix bound in Section 6.** The [EPAD review](https://erdosproblemaday.com/submission/tuwcxb) reports a near equality in a finite test. In the uniform interval construction put $F(N)=\sum_{i=1}^N w_i$ using the prescribed reference weights. Set $d_0=0$ and $d_j=\min\{N:F(N)\ge j\}$ for $j\ge1$. Write $R(N)=|A\cap[1,N]|-F(N)$.

For $d_{j-1}\le N<d_j$ the count is $j-1$ or $j$ and $j-1\le F(N)<j$. Since all weights are positive, $F(N)=j-1$ forces $N=d_{j-1}$, when the count is $j-1$. Thus every sample satisfies $|R(N)|<1$ at every $N$. Almost surely,

$$
\limsup_{N\to\infty} R(N)=1,\qquad \liminf_{N\to\infty} R(N)=-1.
$$

Indeed, write $\ell_j=d_j-d_{j-1}$ for the block lengths and $\delta_j=F(d_j)-j$. We have $0\le\delta_j<w_{d_j}\to0$. Since $w_i\asymp\sqrt{\log i/i}$ at infinity, $m\sim F(d_m)\asymp\sqrt{d_m\log d_m}$. Cauchy–Schwarz gives

$$
\sum_{j=1}^m\frac1{\ell_j}\ge\frac{m^2}{d_m}\longrightarrow\infty.
$$

Each block selects its first site with probability $1/\ell_j$, independently across blocks. By Borel–Cantelli this happens infinitely often almost surely, and the same holds for the last site. A first-site choice gives $R(d_{j-1}+1)=1-\delta_{j-1}-w_{d_{j-1}+1}$, tending to $1$ along those blocks. A last-site choice gives $R(d_j-1)=-1+w_{d_j}-\delta_j$, tending to $-1$. Thus the strict bound has no uniform positive margin for this law.

In fact the set of subsequential limits is almost surely $[-1,1]$. On blocks with a first-site choice the error decreases from $1+o(1)$ to $-\delta_j$. On blocks with a last-site choice, up to just before the last site, it decreases from $-\delta_{j-1}$ to $-1+o(1)$. The largest downward step on either stretch tends to zero, since it is at most the largest site weight in that block. Both families of stretches occur on the same event of probability one.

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
