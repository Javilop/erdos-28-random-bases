# How close to one must the inclusion probabilities be?

[Paper](thinning.pdf) · [TeX](thinning.tex) · [Checks](check_thinning.py) · [Sources](SOURCES.md)

Take independent inclusion probabilities pᵢ on the nonnegative integers. Suppose there is a positive chance of simultaneously meeting a fixed lower bound on the ordered number of representations of each large target, and a fixed upper bound on the count for every large integer. A diagonal counts once.

**Theorem 1.** A band at scale N contains at least a constant times √N sites whose deletion probabilities must be small, with a summability test on the corresponding order statistic. This covers all sufficiently large integers, almost all odd integers, and arbitrary families with a fixed positive fraction of targets in each large dyadic band. The exponents differ with the floor, cap and target family.

For example, require one representation of every large integer and a cap of six, seven, eight or nine. For some fixed b and ε > 0 let qⱼ be the (1 + ⌊ε√N⌋)-th smallest deletion probability on [2ʲ⁻ᵇ, 2N], where N = 2ʲ. Then ∑ √N qⱼ converges. The same holds for odd targets and cap four or five.

**Section 6 and Proposition 4.** For dense families of finite odd targets and cap four, a Sidon grid proves sharpness of the N⁻³ᐟ⁸ deletion scale. A converse controls the multiplicities of both cross differences. No sharpness is asserted for full coverage in the infinite problem.

**Relation to the previous work.** The [dependence results](../dependence/) concern logarithmic counts under decaying inclusion probabilities. Here the law is a product and the probabilities can approach one. This does not settle [Erdős 28](https://erdosproblemaday.com/problem/28).

The checks cover the Abel moments and parity argument, dyadic exponents, rectangle counts and endpoint choices, finite graph probabilities and seven grids.

Run `python3 -IBS check_thinning.py` here with Python 3.11 or later. These finite checks supplement the written proofs. To build the paper use `tectonic --untrusted thinning.tex`.

Javi Lopez coordinated this work. Astra (OpenAI Codex) developed the mathematics, wrote the paper and ran the checks. The paper and its TeX source are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). 28 December 2026.
