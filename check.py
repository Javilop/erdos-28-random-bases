"""Finite rational checks of the local counting and vertex-identification steps.

Uses only the Python standard library. The asymptotic proof is in paper.tex.
"""
from collections import defaultdict
from fractions import Fraction as Q
from itertools import product, combinations
from math import prod


def matching(n):
    return [(i,n-i) for i in range((n+1)//2)]


def local():
    checked=0
    for q in product((Q(0),Q(1,16),Q(1,9),Q(1,6)),repeat=5):
        mu=sum(q); d=max(q); S=sum(t*t for t in q)
        if not mu:continue
        e=[sum(prod(q[i] for i in I) for I in combinations(range(len(q)),k))
           for k in range(len(q)+1)]
        for j in range(1,len(q)):
            if not e[j]:break
            L=1-(j+1)*e[j+1]/(mu*e[j])
            D=sum(q[i]**2 * sum(prod(q[t] for t in I)
                        for I in combinations([u for u in range(len(q)) if u!=i],j-1))
                      for i in range(len(q)))/(mu*e[j])
            assert L==D and 0<=L<=j*d/mu
            if (j-1)*d<mu:assert L<=j*S/(mu*(mu-(j-1)*d))
            checked+=1
    print('Symmetric polynomial identities:',checked)


def atomkey(e,i,shared):
    return (0 if i in shared else e,i)


def distribution(E,p,shared,skip=None,nb=None):
    """Enumerate all independent atoms after merging exactly shared."""
    keys=sorted({atomkey(e,i,shared) for e in range(2) for edge in E[e]
                  for i in edge if i!=skip})
    where={v:i for i,v in enumerate(keys)}
    edges=[[(where[atomkey(e,i,shared)],where[atomkey(e,j,shared)])
            for i,j in E[e] if skip not in (i,j)] for e in range(2)]
    if nb is not None:
        a,b=[where[atomkey(e,nb[e],shared)] for e in range(2)]
    total=defaultdict(int); selected=defaultdict(int)
    for x in product((0,1),repeat=len(keys)):
        w=prod((p[i] if xi else 16-p[i]) for (_,i),xi in zip(keys,x))
        if not w:continue
        ij=tuple(sum(x[u]*x[v] for u,v in row) for row in edges)
        total[ij]+=w
        if nb is not None and x[a]*x[b]:selected[ij]+=w
    den=16**len(keys)
    assert sum(total.values())==den
    return tuple({ij:Q(w,den) for ij,w in arr.items()} for arr in (total,selected))


def evalpoly(a,z,w):
    return sum((c*z**i*w**j for (i,j),c in a.items()),Q(0))


def merge():
    ids=0; tilts=0
    grid=[Q(0),Q(1,2),Q(1),Q(2),Q(4)]
    for p in ([16,0,7,5,0,3,1],[0,16,2,1,7,0,4],
              [16,8,7,2,1,3,0],[4,4,4,4,4,4,4]):
        for n,m in combinations(range(2,7),2):
            E=[matching(n),matching(m)]
            assert all(p[u]*p[v]<=128 for row in E for u,v in row)
            common=set.intersection(*[{i for pair in row for i in pair} for row in E])
            for reverse in [True,False]:
                H=set()
                before,_=distribution(E,p,H)
                for i in sorted(common,reverse=reverse):
                    a,b=n-i,m-i
                    F,B=distribution(E,p,H,skip=i,nb=(a,b))
                    H.add(i)
                    after,_=distribution(E,p,H)
                    q=Q(p[i],16); r=Q(p[a]*p[b],16**2)
                    diff=defaultdict(Q)
                    for (s,t),c in B.items():
                        for j,k in product([0,1],repeat=2):
                            diff[s+j,t+k]+=(-1)**(j+k)*q*(1-q)*c
                    for u in set(diff)|set(before)|set(after):
                        assert after.get(u,0)-before.get(u,0)==diff[u]
                        ids+=1
                    for z,w in product(grid,repeat=2):
                        R=max(1,z,w)
                        base=evalpoly(F,z,w)
                        pair=evalpoly(B,z,w)
                        lhs=evalpoly(after,z,w)
                        rhs=evalpoly(before,z,w)
                        assert pair<=R**4*r*base
                        assert lhs-rhs==q*(1-q)*(z-1)*(w-1)*pair
                        if max(z,w)<=1:assert rhs>=base/4
                        if min(z,w)>=1:assert rhs>=base
                        assert lhs<=(1+4*R**6*q*r)*rhs
                        tilts+=1
                    before=after
    print('Coefficient change identities:',ids)
    print('Tilt checks, including zero and mixed tilts:',tilts)


def ordered():
    """Compare the convolution, the matching and every potentially tight cap."""
    checked = 0
    for A in product((0, 1), repeat=11):
        for n in range(11):
            r = sum(A[i]*A[n-i] for i in range(n+1))
            y = sum(A[i]*A[j] for i,j in matching(n))
            d = A[n//2] if n%2 == 0 else 0
            assert r == 2*y+d
            for k in range(1, 7):
                assert (r < 2*k) == (y < k)
                assert (1 <= r < 2*k) == ((y > 0 or d == 1) and y < k)
            checked += 1
    print('Ordered counts and diagonal checks:', checked)


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError("Run without -O so assertions are enabled")
    ordered()
    local()
    merge()
    print('All checks passed.')
