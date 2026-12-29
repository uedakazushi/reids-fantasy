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
    plane = {}
    for ns in combinations(allowed, 3):
        if sum(F(1, n) for n in ns) != 1:
            continue
        plane[ns] = [rs for rs in product(*(sorted(allowed[n]) for n in ns))
                     if 0 < sum(F(r, n) for n, r in zip(ns, rs)) < 1]
    assert sorted(plane) == [(2, 3, 6), (2, 4, 4), (3, 3, 3)]
    assert [r for r in plane[2, 3, 6] if r[0]] == [(1, 0, 1)]
    assert sorted(r for r in plane[2, 4, 4] if r[0]) == [(1, 0, 0), (1, 0, 1), (1, 1, 0)]
    bigger = [((2-sum(F(1, n) for n in ns)), ns) for ns in combinations(allowed, 3)
              if sum(F(1, n) for n in ns) < 1]
    assert min(bigger) == (F(21, 20), (2, 4, 5))
    assert sorted(bigger)[1][0] == F(13, 12)
    assert {ns for d, ns in bigger if d == F(13,12)} == {
        (2, 3, 12), (2, 4, 6), (3, 3, 4)}
    assert allowed[4] == {0, 1, 3} and allowed[5] == {0, 1}
    print("Signatures of area 2*pi and the next value", plane, min(bigger))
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
        if s in (10, 11) and 13*(2*l) <= 12*(s-2):
            # The local degree n(y0)=1 forces m >= 1.
            marked = gamma+l*m
            if s == 11:
                assert beta == 0 and marked == 6
                assert 3 == s-8  # trace at 0 and dimension of H^1
            else:
                assert beta == 1 and marked == 5
            possibilities.append((s, l, beta, gamma, m))
    assert {row[1] for row in possibilities} == {1, 2, 3}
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
    """Two cover sums in Theorem 1.2, for fixed ordinary curve data."""
    u = 2*genus+ends-2
    delta = u+sum((1-F(1, n) for n in cones), F(0))
    assert delta >= F(13, 12) and ends >= 1 and T > 0
    total = F(0)
    for m in range(1, T//delta+1):
        if all(m % n == 0 for n in cones):
            assert (m*delta).denominator == 1
            num = m*2**(1+int(m*delta))*F(factorial(m))**u
            for n in cones:
                cycles = factorial(m)//(n**(m//n)*factorial(m//n))
                assert cycles**n <= factorial(m)**(n-1)
                num *= cycles
            total += num
        if 2*m*delta > T:
            continue
        num = m*2**(1+m*(u+len(cones)))*F(factorial(m))**u
        for n in cones:
            num *= perm_count(m, n)
        total += num
    return total*F(2)**(3*T-4)


def check_permutation_bound():
    for n, bound in zip((2, 3, 4, 5, 6, 12), (91, 71, 77, 50, 68, 49)):
        for m in range(16):
            assert (perm_count(m, n)*5**m)**n <= 6**(m*n)*factorial(m)**(n-1)
        # Bound 16^(d/n) from above using integers only.
        upper = F(0)
        precision = 10**6
        for d in range(1, n+1):
            if n % d:
                continue
            low, high = 0, 16*precision
            value = 16**d*precision**n
            while high-low > 1:
                mid = (low+high)//2
                if mid**n < value:
                    low = mid
                else:
                    high = mid
            assert (high-1)**n < value <= high**n
            upper += F(5, 6)**d*F(high, 16*precision)
        assert upper < F(bound, 100)
    assert 2**38*6**50 < 2**52*5**50
    assert all(4**t <= 16*factorial(t) for t in range(1, 5))
    print("Permutation estimate: all 96 initial cases and 6 divisor sums.")


def short_loops():
    # The rational bound for 2*pi; 2*cos(pi/5) < 13/8.
    pi2 = F(44, 7)
    assert F(13, 8)**2-F(13, 8)-1 > 0
    x = F(33, 4)
    assert (F(29, 30)*pi2-1)*F(13, 8) < x
    assert x**3-2*x < 546 < 3*245-1
    assert 2*(pi2**3-2*pi2) < 735
    assert pi2**2 < 4+3*6**2 and 6**3-2*6 < 245
    assert 3*(F(23, 24)*pi2-1)**2 < 9**2 and 9**3-18 < 732
    assert pi2-F(3, 2) < 5 and 5**3-10 < 243
    assert F(7, 5)**2 < 2 and 2*(pi2-F(7, 5))**2 < 7**2 and 7**3-14 < 490
    assert F(7, 4)*pi2+F(3, 2) < 13 and 13**3-26 < 245**2-2
    assert 2*(pi2+1)**2 < 11**2 and 11**3-22 < 7*245
    assert 2*(2+2*11**4) < 245**2
    # Disjoint cone disks, and three trace bounds for (2,4,5).
    q, r = F(708, 1000), F(588, 1000)
    assert q**2 > F(1, 2) and 0 < 5-8*r**2 and (5-8*r**2)**2 < 5
    L = F(633, 100)
    assert pi2*(F(21, 20)-((q+1/q)/2-1)/4-((r+1/r)/2-1)/5) < L
    assert L**3-3*L < 245
    l, h, phi = F(1414,1000), F(1415,1000), F(1619,1000)
    assert l**2 < 2 < h**2 and phi**2-phi > 1
    bound = F(796, 100)
    assert (L-l)*phi < bound and bound**3-2*bound < 490
    first = F(106,10)
    assert L*h+phi < first and first**3-2*first < 5*245-1
    assert L*phi+h < 12 and h*phi+L < 9 and 9**3-18 < 3*245
    assert 1+2*(2+12**4+12**3) < 245**2
    assert 2*(2**2+9**2+2*9) == 206 < 245
    print("Short traces: strict upper bounds including 546, 7*245 and 245^2.")


if __name__ == "__main__":
    signatures()
    sphere()
    short_loops()
    check_permutation_bound()
    for m in range(1, 9):
        counts = brute(m)
        for n in range(1, 13):
            assert perm_count(m, n) == sum(v for d, v in counts.items() if n % d == 0)
    print("Cycle counts verified on all permutations through eight letters.")
    for T in range(1, 51):
        for g, s, ns in [(0, 1, [2, 4, 6]), (0, 1, [2, 3, 12]), (0, 3, [2]),
                         (1, 2, []), (0, 1, [2, 2, 2, 3])]:
            assert explicit_bound(T, g, s, ns) <= T*2**(4*T)*factorial(T)
    print("Checked the two sums against T*2^(4T)*T! for 250 numerical inputs.")
