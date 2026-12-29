"""Finite checks for invariant-structures.tex. Python 3.8+, standard library."""

from collections import Counter
from functools import lru_cache, reduce
from itertools import permutations
from math import gcd


@lru_cache(None)
def compose(x, y):
    return tuple(x[i] for i in y)


@lru_cache(None)
def inverse(x):
    return tuple(x.index(i) for i in range(len(x)))


def closure(subset, e):
    seen = {e}
    queue = [e]
    while queue:
        x = queue.pop()
        for y in subset:
            a = compose(x, y)
            if a not in seen:
                seen.add(a)
                queue.append(a)
    return frozenset(seen)


def alternating(n):
    return frozenset(x for x in permutations(range(n))
                     if sum(i > j for k, i in enumerate(x) for j in x[k+1:]) % 2 == 0)


def dihedral(n):
    # Left regular action of C_n semidirect C_2 (also faithful for n = 2).
    return frozenset(tuple((v + sign*j) % n + n*((t+k) % 2)
                           for k in range(2) for j in range(n))
                     for v in range(n) for t, sign in enumerate((1, -1)))


def check_group(G, c, components, ico=False):
    e = tuple(range(len(next(iter(G)))))
    trivial = frozenset([e])
    cyclic = {g: closure([g], e) for g in G}
    subgroups, queue = {trivial}, [trivial]
    while queue:
        H = queue.pop()
        for x in G-H:
            K = closure(H | {x}, e)
            if K not in subgroups:
                subgroups.add(K)
                queue.append(K)
    cyc = set(cyclic.values())
    maxcyc = {H for H in cyc if not any(H < K for K in cyc)}
    noncyc = subgroups - cyc
    # Subgroup quotient left after killing elements of order > 2
    # and commutators. It is elementary abelian.
    killed = {x for x in G if len(cyclic[x]) > 2}
    killed.update(compose(compose(x,y),inverse(compose(y,x))) for x in G for y in G)
    assert len(G) == components * len(closure(killed, e))

    @lru_cache(None)
    def conj(g,H):
        return frozenset(compose(compose(g,h),inverse(g)) for h in H)

    def classes(collection):
        result = []
        collection = set(collection)
        while collection:
            H = collection.pop()
            result.append(H)
            collection -= {conj(g,H) for g in G}
        return result

    surfaces = classes(maxcyc)
    special = classes(noncyc)
    assert len(surfaces) == c
    # Number of K-fixed points on the homogeneous G-set G/H.
    @lru_cache(None)
    def mark(K, H):
        a = sum(K <= conj(g,H) for g in G)
        assert a % len(H) == 0
        return a // len(H)

    for i,H in enumerate(surfaces):
        assert 1 <= mark(H,H) <= 2
        assert all(mark(H,K)==0 for K in surfaces[:i])
    proper = [H for H in special if H != G and not any(H < K < G for K in noncyc)]
    if ico:
        assert sorted(map(len,proper)) == [6,10,12]
        assert all(mark(H,H)==1 for H in proper)
    cases = 0
    for g in range(2,13):
        m = 2*g + 2
        for f in (range(m+1) if ico else [m]):
            data = Counter({G:f})
            if ico:
                for H in proper:
                    data[H] = m-f
            for K in special:
                assert sum(r*mark(K,H) for H,r in data.items()) == (f if K==G else m)
            q = sum(data.values())
            if ico:
                assert c+q == 6*g+9-2*f
            else:
                assert q == m
            sizes = [len(G)//len(H) for H,r in data.items() if r]
            assert reduce(gcd,sizes) == 1
            cases += 1
    return len(subgroups), cases


def weights(nmax):
    count = 0
    for n in range(3,nmax+1):
        for a in range(1,(n+1)//2):
            for b in range(a,(n+1)//2):
                if gcd(a,n) != 1 or gcd(b,n) != 1:
                    continue
                # Exponents of a primitive 2n-th root for the spin lift.
                w = [(a+b)%(2*n),(a-b)%(2*n),(-a+b)%(2*n),(-a-b)%(2*n)]
                if (a+b)%2:
                    assert n%2
                    w = [(k+n)%(2*n) for k in w]
                assert all(k%2==0 for k in w)
                assert sorted(Counter(w).values()) == ([1,1,2] if a==b else [1,1,1,1])
                real = [(u+v)%(2*n) for i,u in enumerate(w) for v in w[i+1:]]
                assert sorted(real)==sorted([0,0,2*a,2*b,2*(n-a),2*(n-b)])
                assert sum(1 for x in w if x%n==0) == (2 if a==b else 0)
                count += 1
    return count


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Please enable assertions.")
    data = [check_group(dihedral(n), 3 if n%2==0 else 2, 4 if n==2 else 2)
            for n in range(2,17)]
    data.append(check_group(alternating(4),2,1))
    data.append(check_group(frozenset(permutations(range(4))),3,1))
    data.append(check_group(alternating(5),3,1,True))
    print("groups, subgroups, orbit counts:",len(data),*map(sum,zip(*data)))
    print("cyclic weight pairs through order 64:", weights(64))
