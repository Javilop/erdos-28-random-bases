"""Finite exact checks for Random deletions. Python 3.10+ and standard library."""
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import combinations
from math import comb
from random import Random


def require(ok, *trace):
    if not ok:
        raise ArithmeticError(trace)


def moments():
    tests = 0
    for a in (2, 4, 8):
        t = 1 - F(1, a*a)
        # Norm of (1-sqrt(t) exp(i theta))^{-1} in L^1 is bounded
        # by sum t^n/(n+1), via [binom(2n,n)/4^n]^2 <= 1/(n+1).
        # Here -log(1-t)/t <= (7/5) log_2(a)/t, since log 2 < 7/10.
        upper = F(7, 5) * (a.bit_length()-1) / t
        V = range(10)
        powers = [t**i for i in range(20)]
        for mask in range(1 << len(V)):
            B = [i for i in V if mask >> i & 1]
            R = Counter(x+y for x in B for y in B)
            mean = (1-t)*sum((n*powers[j] for j,n in R.items()), F())
            signed = (1-t)*sum((n*powers[j]*(-1)**j for j,n in R.items()), F())
            variance = (1-t)*sum((n*n*powers[j] for j,n in R.items()), F()) - mean**2
            Ft = sum((powers[i] for i in B), F())
            neg = sum((powers[i]*(-1)**i for i in B), F())
            require(mean == (1-t)*Ft**2 and signed == (1-t)*neg**2)
            require(variance >= max(Ft/a - mean*upper/a, 0)**2)
            tests += 1
    print("Exact Abel and parity checks", tests)
    for ell in range(1, 1001):
        H = 2*ell
        # (sqrt H - 1)^2/2 = ell + 1/2 - sqrt H
        # compute floor using only integral comparisons.
        g = ell
        while (2*ell+1-2*g)**2 < 4*H:
            g -= 1
        a = 2*(g+1)
        require(0 < a <= H and 4*a*H > (a+H-1)**2)
        if ell >= 2:
            require(3*((ell+1)//2) <= 2*ell and 3*(ell//2) >= ell)
    print("Threshold and dyadic exponent checks", 1000)


def selections():
    family_count = overlap_count = 0
    for mask in range(1, 1 << 11):
        B = [i for i in range(11) if mask >> i & 1]
        R = Counter(x+y for x in B for y in B)
        d = Counter(x-y for x in B for y in B)
        require(sum(x*x for x in R.values()) == sum(x*x for x in d.values()))
        h, m = max(R.values()), len(B)
        pairs = defaultdict(list)
        for x,y in combinations(B,2):
            pairs[x+y].append((x,y))
        # Count all rectangles, allowing zero and signed differences.
        rect = [(d[y-x], d[z-x]) for x in B for y in B for z in B if y+z-x in B]
        for D in (1,2,3):
            for E in (1,2,3):
                require(sum(a>D and b>E for a,b in rect)*D*E <= h*h*m**3)
            groups = defaultdict(list)
            for n, L in pairs.items():
                if any(min(d[a-c],d[a-e])>D for (a,b),(c,e) in combinations(L,2)):
                    continue
                W = set()
                for (a,b),(c,e) in zip(L[::2],L[1::2]):
                    y = c if d[a-c] <= D else e
                    require(d[a-y] <= D)
                    W.update((a,y))
                if len(L)%2:
                    W.add(L[-1][0])
                require(len(W)==len(L))
                groups[len(W)].append(W)
            for v, sets in groups.items():
                for W in sets:
                    overlap = [len(W & T) for T in sets]
                    require(sum(x>0 for x in overlap) <= v*m)
                    require(sum(x>(v+1)//2 for x in overlap) <= (v//2)*D)
                    overlap_count += 1
            family_count += 1
    print("Rectangle and endpoint tests", family_count, "indexed overlap checks", overlap_count)


def graph_trials():
    rng = Random(28)
    trials = 0
    for _ in range(300):
        B = sorted(rng.sample(range(43), rng.randrange(3,10)))
        if max(Counter(x+y for x in B for y in B).values()) > 5:
            continue
        masks = range(1 << len(B))
        representations = defaultdict(list)
        for i,j in combinations(range(len(B)),2):
            n=B[i]+B[j]
            if n%2:
                representations[n].append((1<<i)|(1<<j))
        F0=0
        edges=set()
        for L in representations.values():
            if len(L)==1:
                F0 |= L[0]
            else:
                x,y=L
                edges.update((1<<i)|(1<<j) for i in range(len(B)) if x>>i&1
                             for j in range(len(B)) if y>>j&1)
        for q in (F(1,2),F(1,5)):
            costs = [(q*U.bit_count()+q*q*sum(not(e&U) for e in edges), U)
                     for U in masks if U&F0==F0]
            phi,U = min(costs)
            success=F()
            for D in masks:
                ok = all(any(not (D&w) for w in L) for L in representations.values())
                require(ok == (not (D&F0) and all(D&e!=e for e in edges)))
                if ok:
                    success += q**D.bit_count()*(1-q)**(len(B)-D.bit_count())
            require(success >= (1-q)**U.bit_count()*(1-q*q)**sum(not(e&U) for e in edges))
            # Stronger rational test for the claimed upper bound on this sample.
            require(2*(1-success)/(1+success) >= phi/24)
            trials += 1
    print("Graph probability examples", trials)


def grids():
    for P in (3,5,7,11,13,17,19):
        X=[i+2*P*((i*i)%P) for i in range(P)]
        N,L=100*P**4,4*P*P
        B=[N//2+x+L*y for x in X for y in X]
        R=Counter(a+b for a in B for b in B)
        require(max(R.values())==4)
        T={N+x+z+L*(y+w) for x,z in combinations(X,2) if (x+z)%2
           for y,w in combinations(X,2)}
        require(len(T)==(P*P-1)*comb(P,2)//4)
        require(all(R[n]==4 and n%2 and N<=n<=2*N for n in T))
    print("Seven grid checks passed.")


if __name__=="__main__":
    moments()
    selections()
    graph_trials()
    grids()
