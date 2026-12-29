"""Exact checks for period-covers.tex, using only the standard library.

These checks concern spectra, cone signatures, ramification and the
permutation count. Existence of a period map is not asserted.
"""
from collections import Counter, defaultdict
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations_with_replacement as combinations
from itertools import permutations, product
from math import factorial, gcd, lcm


def signatures():
    # The Galois group on eigenvalues of orders 1,2,3,4,5,6,8,10,12.
    orders = (1, 2, 3, 4, 5, 6, 8, 10, 12)
    modulus = lcm(*orders)
    units = [j for j in range(modulus) if gcd(j, modulus) == 1]
    allowed = defaultdict(set)
    for n in range(2, modulus+1):
        if modulus % n:
            continue
        for r in range(n):
            # a and azeta and their reciprocals, up to common sign.
            roots = [F(i, 2*n) % 1 for i in (r+3, r+1, -r-1, -r-3)]
            if not all(x.denominator in orders for x in roots):
                continue
            if all(sorted(j*x % 1 for x in roots) == sorted(roots) for j in units):
                allowed[n].add(r)
    assert sorted(allowed) == [2, 3, 4, 5, 6, 12]
    assert allowed[12] == {3, 5}
    print("Projective orders and residues", {n: sorted(v) for n, v in allowed.items()})
    cases = {}
    for ns in combinations(allowed, 3):
        delta = 2-sum(F(1, n) for n in ns)
        if not F(2, 3) < delta < 1:
            continue
        possibilities = []
        for rs in product(*(sorted(allowed[n]) for n in ns)):
            if sum(F(r, n) for r, n in zip(rs, ns)) < 3*delta-2:
                possibilities.append(rs)
        if possibilities:
            cases[ns] = possibilities
    assert all(r[:2] == (0, 0) for ns in cases if ns[:2] == (2, 2) for r in cases[ns])
    assert set(cases[2, 3, 3]) == {(0, 0, 0), (0, 1, 0), (0, 0, 1)}
    rest = [ns for ns in cases if ns[:2] != (2, 2) and ns != (2, 3, 3)]
    assert rest == [(2, 3, 4), (2, 3, 5)]
    # 2*pi < 44/7 and 2*cosh(3x)=8*cosh(x)^3-6*cosh(x).
    assert F(44, 7)**3-3*F(44, 7) < 245
    print("One-cusp triples under the strict slope bound", cases)


def sphere():
    # p(z)=c(z^2-1)^l or a cyclic cover. gamma records whether the
    # degree-l value is a cusp, beta whether the degree-2l value is.
    possibilities = []
    for l, beta, gamma, m in product(range(1, 7), range(2), range(2), range(1, 7)):
        if l == 1 and gamma:
            continue
        s = beta+2*gamma+2*l*m-1
        if s in (10, 11) and 11*(2*l) <= 12*(s-2):
            # The local degree n(y0)=1 forces m >= 1.
            marked = gamma+l*m
            if s == 11:
                assert beta == 0 and marked == 6
                assert 3 == s-8  # trace at 0 and dimension of H^1
            else:
                assert beta == 1 and marked == 5
            possibilities.append((s, l, beta, gamma, m))
    assert {row[1] for row in possibilities} == {1, 2, 3, 4}
    assert 5*2**2+2**3 == 28
    assert (6-1)*2**3 == 40 and 1+5*(2**3-1) == 36 and 5*2**2 == 20
    print("Degree-two excess at one cusp (s,l,beta,gamma,M)", sorted(possibilities))


@lru_cache(maxsize=None)
def perm_count(m, n):
    """Condition on the length of the cycle containing the first letter."""
    if m == 0:
        return 1
    return sum(factorial(m-1)//factorial(m-d)*perm_count(m-d, n)
               for d in range(1, m+1) if n % d == 0)


def brute(m):
    count = Counter()
    for p in permutations(range(m)):
        seen = set()
        order = 1
        for i in range(m):
            d = 0
            while i not in seen:
                seen.add(i)
                d += 1
                i = p[i]
            if d:
                order = lcm(order, d)
        count[order] += 1
    return count


def explicit_bound(T, genus, ends, cones):
    """Right side of (5.1), once a candidate ordinary curve is fixed."""
    u = 2*genus+ends-2
    delta = u+sum((1-F(1, n) for n in cones), F(0))
    assert delta >= F(11, 12) and ends >= 1 and T > 0
    total = F(0)
    for m in range(1, T//delta+1):
        num = m*2**(1+m*(u+len(cones)))*F(factorial(m))**u
        for n in cones:
            num *= perm_count(m, n)
        total += num
    return total*2**(4*T-3)


if __name__ == "__main__":
    signatures()
    sphere()
    for m in range(1, 9):
        counts = brute(m)
        for n in range(1, 13):
            assert perm_count(m, n) == sum(v for d, v in counts.items() if n % d == 0)
    print("Cycle counts verified on all permutations through eight letters.")
    for T in range(1, 51):
        for g, s, ns in [(0, 1, [2, 3, 4]), (0, 1, [2, 3, 5]), (0, 3, []),
                         (1, 1, []), (0, 1, [2, 2, 2, 2])]:
            assert explicit_bound(T, g, s, ns) <= T*T*(2**20*T)**T
    print("Checked (5.1) against T^2*(2^20*T)^T for 250 numerical inputs.")
