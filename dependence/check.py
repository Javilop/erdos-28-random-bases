"""Finite exact checks for the two expansions and the interval construction.

Python 3.10+ standard library. No data files or network calls.
These tests do not imply any asymptotic estimate.
"""
from collections import Counter
from fractions import Fraction as Q
from functools import reduce
from itertools import product
from math import prod
from operator import or_


def check(ok, *message):
    if not ok:
        raise ArithmeticError(message)


def bits(mask):
    while mask:
        bit = mask & -mask
        yield bit.bit_length() - 1
        mask ^= bit


def connected_parts(mask, neighbors):
    result = []
    while mask:
        active = mask & -mask
        component = 0
        while active:
            component |= active
            active = (reduce(or_, (neighbors[i] for i in bits(active)), 0)
                      & mask & ~component)
        mask ^= component
        result.append(component)
    return result


def law_data(variables, law):
    """Enumerate a finite law by integer weights and compute its joint moments."""
    total = sum(law.values())
    moments = [0] * (1 << len(variables))
    for sample, weight in law.items():
        realized = sum(1 << i for i, pair in enumerate(variables)
                       if pair.issubset(sample))
        moments[realized] += weight
    counts = moments.copy()
    for j in range(len(variables)):
        for mask in range(len(moments)):
            if not (mask >> j & 1):
                moments[mask] += moments[mask | (1 << j)]
    check(moments[0] == total)
    return counts, [Q(x, total) for x in moments]


def matching(n):
    return [frozenset((i, n-i)) for i in range((n+1)//2)]


def adjacency(edges, linked):
    return [sum(1 << j for j, f in enumerate(edges)
                if i != j and any(linked(a, b) for a in e for b in f))
            for i, e in enumerate(edges)]


def generating_function(counts, moments, split):
    """Ordinary probability generating function versus subset expansion."""
    for z, w in [(0, 0), (0, 2), (2, -1), (Q(3, 2), Q(5, 2)), (4, 3)]:
        def term(mask, x, y):
            return x**(mask & split).bit_count() * y**(mask & ~split).bit_count()
        lhs = Q(sum(weight * term(m, z, w) for m, weight in enumerate(counts)),
                sum(counts))
        rhs = sum(p * term(m, z-1, w-1) for m, p in enumerate(moments))
        check(lhs == rhs, "generating function", lhs, rhs)


def bounded_model(paired):
    # Either X_i = W_i OR W_{i+1}, or X_{2j} = X_{2j+1} = W_j.
    # The independent W_j have probability 1/3.
    n, m = 7, 9
    scope = [(frozenset((i//2,)) if paired else frozenset((i, i+1)))
             for i in range(m+1)]
    laws = Counter()
    sites = 1 + max(max(k) for k in scope)
    for mask in range(1 << sites):
        seeds = set(bits(mask))
        sample = frozenset(i for i, k in enumerate(scope) if k & seeds)
        laws[sample] += 2**(sites - mask.bit_count())

    edges = matching(n) + matching(m)
    split = (1 << len(matching(n))) - 1
    counts, moments = law_data(edges, laws)
    neighbors = adjacency(edges, lambda i, j: bool(scope[i] & scope[j]))
    generating_function(counts, moments, split)
    disconnected = 0
    noncliques = 0
    for mask, p in enumerate(moments):
        parts = connected_parts(mask, neighbors)
        check(p == prod(moments[part] for part in parts), "factorization")
        # Independent copies of the two targets on the same dependency graph.
        same_copy = moments[mask & split] * moments[mask & ~split]
        check(same_copy == prod(moments[t & split] * moments[t & ~split]
                                for t in parts), "split copies")
        disconnected += len(parts) > 1
        for part in parts:
            if all((part ^ (1 << i)) & ~neighbors[i] == 0 for i in bits(part)):
                continue
            noncliques += 1
            bridges = []
            for i in bits(part):
                for j in bits(part):
                    if i < j and not (neighbors[i] >> j & 1) and (
                            part & neighbors[i] & neighbors[j]):
                        bridges.append((i, j))
            check(bridges, "no length-two witness")
            i, j = bridges[0]
            check(moments[part] <= moments[1 << i] * moments[1 << j],
                  "nonclique probability")
    check(disconnected and noncliques)
    if paired:
        # A local limit restricted to a single level would fail even at 1.
        levels = {(m & split).bit_count() for m, weight in enumerate(counts) if weight}
        check(levels == {0, 2, 4}, levels)
        check(all(levels.intersection(range(s, s+2)) for s in range(5)))
    print("G", "twins" if paired else "overlapping", len(moments),
          "moments,", disconnected, "disconnected subsets,", noncliques,
          "nonclique component occurrences")


def block_model(optional):
    blocks = ((0, 2, 4), (1, 3, 5), (6, 8), (7, 9, 10))
    label = {i: k for k, block in enumerate(blocks) for i in block}
    choices = [tuple((i, i+1) for i in block) + (((None, 2),) if optional else ())
               for block in blocks]
    site_prob = {i: Q(weight, sum(t for _, t in opts))
                 for opts in choices for i, weight in opts if i is not None}
    law = Counter()
    for selection in product(*choices):
        sample = frozenset(i for i, _ in selection if i is not None)
        law[sample] += prod(t for _, t in selection)
    blue, red = [list(filter(lambda e: len({label[x] for x in e}) == 2, matching(n)))
                 for n in (9, 10)]
    split = (1 << len(blue)) - 1
    edges = blue + red
    counts, moments = law_data(edges, law)
    generating_function(counts, moments, split)
    neighbors = adjacency(edges, lambda i, j: i == j)
    longest, conflicts = 0, 0
    for mask, p in enumerate(moments):
        used = set()
        probability = Q(1)
        for part in connected_parts(mask, neighbors):
            vertices = set().union(*(edges[i] for i in bits(part)))
            size = part.bit_count()
            check(len(vertices) == size+1, "cycle")
            check(all((neighbors[i] & part).bit_count() <= 2 for i in bits(part)))
            labels = {label[i] for i in vertices}
            if len(labels) != len(vertices) or labels & used:
                probability = Q(0)
                break
            used.update(labels)
            probability *= prod(site_prob[i] for i in vertices)
            longest = max(longest, size)
        check(probability == p, "path activity", mask, probability, p)
        conflicts += not p
    check(conflicts and longest >= 3)
    print("P", "optional" if optional else "exactly one", len(moments),
          "moments,", conflicts, "block conflicts, longest legal path", longest)


def intervals():
    # Test every profile of length eight on a small alphabet of rational weights,
    # including large jumps, with enough extra sites to finish the last block.
    tested = 0
    for sequence in product((1, 3, 4), repeat=8):
        cumulative = 0
        previous = 0
        for i, weight in enumerate(sequence + (4,)*4, 1):
            before = cumulative // 12
            cumulative += weight
            after = cumulative // 12
            check(after - before in (0, 1))
            if after > before:
                check(8 <= cumulative - previous <= 16)
                previous = cumulative
                counts = [after]
            else:
                counts = [after, after+1]
            check(all(abs(12*k - cumulative) < 12 for k in counts))
        tested += 1
    print("P interval rounding", tested, "weight profiles")


if __name__ == "__main__":
    bounded_model(False)
    bounded_model(True)
    block_model(False)
    block_model(True)
    intervals()
    print("All checks passed.")
