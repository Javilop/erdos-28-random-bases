"""Exact finite stress tests, independent of check.py. Python 3.10+ standard library.

Directly compare every coefficient of each bivariate probability generating
function with its expansion via polymers and test period three and long paths.
No finite test establishes a limiting claim or an absolute implicit constant.
"""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
from math import comb, prod


def require(cond, *detail):
    if not cond:
        raise ArithmeticError(detail)


def edges(n, N):
    return [(i, n-i) for i in range(N) if i < n-i < N]


def subsets(family):
    for size in range(len(family)+1):
        yield from combinations(family, size)


def parts(selected, adjacent):
    todo = set(selected)
    while todo:
        comp = {todo.pop()}
        while True:
            new = {i for i in todo if any(adjacent(i, j) for j in comp)}
            if not new:
                break
            todo -= new
            comp |= new
        yield comp


def compare(name, weights, mode, scopes=None, block=None, prob=None):
    n, m = 11, 8
    blue, red = edges(n, 12), edges(m, 12)
    total = sum(weights.values())
    require(total > 0)

    def sites(E):
        return {i for e in E for i in e}

    def moment(T):
        return F(sum(v for X, v in weights.items() if T <= X), total)

    def legal(e):
        return mode == 'G' or block[e[0]] != block[e[1]]

    direct = Counter()
    for X, v in weights.items():
        a = sum(i in X and j in X for i, j in blue)
        b = sum(i in X and j in X for i, j in red)
        direct[a, b] += F(v, total)
    if name == 'triplets':
        require({a for a, _ in direct} == {0, 3, 6}, direct)

    def adj(e, f):
        if mode == 'G':
            return any(scopes[i] & scopes[j] for i in e for j in f)
        return bool(set(e) & set(f))

    E = [e for e in blue+red if legal(e)]
    out = Counter()
    noncliques = forbidden = longest = 0
    table = {frozenset(sites(T)): moment(sites(T)) for T in subsets(E)}
    for T in subsets(E):
        mass = F(1)
        used = set()
        for C in parts(T, adj):
            V = sites(C)
            if mode == 'G':
                p = table[frozenset(V)]
                if not all(adj(e, f) for e, f in combinations(C, 2)):
                    noncliques += 1
                    ef = [(e, f) for e, f in combinations(C, 2)
                          if not adj(e, f) and any(adj(e, g) and adj(g, f) for g in C)]
                    require(ef, C)
                    for e, f in ef:
                        require(p <= table[frozenset(e)] * table[frozenset(f)], C, e, f)
                mass *= p
            else:
                require(len(V) == len(C)+1)
                require(all(sum(i in e for e in C) <= 2 for i in V))
                labels = {block[i] for i in V}
                if len(labels) != len(V) or labels & used:
                    forbidden += 1
                    mass = F(0)
                    break
                longest = max(longest, len(C))
                used |= labels
                mass *= prod(prob[i] for i in V)
        require(mass == table[frozenset(sites(T))], T, mass)
        a = sum(e in blue for e in T)
        b = len(T)-a
        for i in range(a+1):
            for j in range(b+1):
                out[i, j] += mass * comb(a, i)*comb(b, j)*(-1)**(a+b-i-j)
    require(all(out[k] == direct[k] for k in set(out) | set(direct)), name)
    if mode == 'G' and name != 'triplets':
        require(noncliques > 0)
    if mode == 'P' and name != 'singletons':
        require(forbidden > 0 and len(E) < len(blue)+len(red))
    print(name, 'moments', 2**len(E), 'pgf coefficients', (len(blue)+1)*(len(red)+1),
          'nonclique occurrences', noncliques, 'forbidden subsets', forbidden,
          'longest path', longest)


def graph_laws():
    for name in ['triplets', 'cyclic XOR']:
        independent = 4 if name == 'triplets' else 12
        scope = [{i//3} if name == 'triplets' else {i, (i+5)%12} for i in range(12)]
        weights = Counter()
        for bits in product((0, 1), repeat=independent):
            X = frozenset(i for i, S in enumerate(scope)
                          if (sum(bits[j] for j in S) + int(i == 0 and name != 'triplets'))%2)
            weights[X] += prod(1+i%3 if b else 2+i%4 for i, b in enumerate(bits))
        compare(name, weights, 'G', scopes=scope)


def partition_laws():
    for name in ['singletons', 'zero marginals', 'forced blocks']:
        cells = [(i,) for i in range(12)] if name == 'singletons' else [
            (0, 11, 7), (1, 9), (2, 6), (3, 10), (4,), (5, 8)]
        label = {i: k for k, C in enumerate(cells) for i in C}
        choices = [[(i, i%3+1) for i in C if name != 'zero marginals' or i != 3] +
                   ([] if name == 'forced blocks' else [(None, 5)]) for C in cells]
        prob = {i: F(0) for i in range(12)}
        for opts in choices:
            for i, v in opts:
                if i is not None:
                    prob[i] = F(v, sum(w for _, w in opts))
        law = Counter()
        for C in product(*choices):
            X = frozenset(i for i, _ in C if i is not None)
            law[X] += prod(v for _, v in C)
        compare(name, law, 'P', block=label, prob=prob)


def paths():
    # Test all simple contiguous paths of both colors. Removing edges by any
    # partition can only remove some of these paths.
    count = longest = 0
    for m in range(2, 27):
        for n in range(1, m):
            neighbors = {i: [] for i in range(m+1)}
            for i, j in edges(m, m+1) + edges(n, m+1):
                neighbors[i].append(j)
                neighbors[j].append(i)
            for x in neighbors:
                require(len(neighbors[x]) <= 2)
                for y in neighbors[x]:
                    path = [x, y]
                    while True:
                        count += 1
                        l = len(path)-1
                        longest = max(l, longest)
                        flags = [2*i >= n for i in path]
                        for r in range(l):
                            extra = sum(flags)-flags[r]-flags[r+1]
                            require(extra >= max(0, (l-2)//2), path, r)
                        require(sum(flags[3:]) >= (l-2)//2)
                        nexts = set(neighbors[path[-1]]) - {path[-2]}
                        if not nexts:
                            break
                        nxt = nexts.pop()
                        require(nxt not in path, m, n, path)
                        path.append(nxt)
    print('ordered nonempty paths', count, 'longest', longest)


def asymmetric():
    # Concentrate on the directed charge. Independent Bernoulli(1/2) sites
    # satisfy the dependency hypothesis with every supergraph below.
    N = 5
    pairs = list(combinations(range(N), 2))
    changes = 0
    first = None
    for G in subsets(pairs):
        H = [{i} for i in range(N)]
        for i, j in G:
            H[i].add(j)
            H[j].add(i)
        D = max(map(len, H))
        charge = Counter()
        for e in pairs:
            V = H[e[0]] | H[e[1]]
            hits = 0
            for f in pairs:
                if sum(e) == sum(f):
                    continue
                sites = set(e+f)
                both = 2**(4-len(sites))  # 16 q(e,f)
                if set(f) <= V:
                    hits += 1
                    charge[sum(e), sum(f)] += both + 1
                    require(both+1 <= 8)
                elif set(f) & V:
                    require(both+1 <= 4)  # 16 times 2 q_e p_y
            require(hits <= comb(2*D, 2))
        if any(charge[n, m] != charge[m, n] for n, m in tuple(charge) if n%2 and m%2):
            changes += 1
            if first is None:
                n, m = next((n, m) for n, m in tuple(charge)
                            if n%2 and m%2 and charge[n, m] != charge[m, n])
                first = (G, n, m, charge[n, m], charge[m, n])
    require(changes)
    print('graphs', 2**len(pairs), 'with asymmetric odd charge', changes,
          'first example (G,n,m,16C_nm,16C_mn)', first)



def same_dyad():
    # Sites 0..7 independent and fair, zero afterwards. One superfluous link.
    H = [{i} for i in range(8)]
    H[2].add(3)
    H[3].add(2)

    def directed(n, m):
        return sum(F(1, 2**len(set(e + f))) + F(1, 16)
                   for e in edges(n, 8) for f in edges(m, 8)
                   if set(f) <= (H[e[0]] | H[e[1]]))

    require((directed(7, 5), directed(5, 7)) == (F(3, 8), 0))
    print("same dyad C(7,5), C(5,7)", directed(7, 5), directed(5, 7))


if __name__ == '__main__':
    graph_laws()
    partition_laws()
    paths()
    asymmetric()
    same_dyad()
    print('All finite stress tests passed.')
