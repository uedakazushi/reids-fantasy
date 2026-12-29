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
    assert dict(allowed) == {2: {0, 1}, 3: {0, 1, 2}, 4: {0, 1, 3},
                             5: {0, 1}, 6: {1, 3, 5}, 12: {3, 5}}
    # Genus >= 2 or >= 4 ends or >= 5 cone points gives delta >= 3/2.
    mid, equal = set(), set()
    for genus, ends, count in product(range(2), range(1, 4), range(5)):
        for ns in combinations(allowed, count):
            delta = 2*genus+ends-2+sum((1-F(1,n) for n in ns), F(0))
            if 1 < delta < F(7, 6):
                assert (genus, ends) == (0, 1)
                mid.add(ns)
            if delta == F(7, 6):
                assert genus == 0
                equal.add((ends, ns))
    assert mid == {(2, 4, 5), (2, 3, 12), (2, 4, 6), (3, 3, 4),
                   (2, 5, 5), (2, 5, 6), (3, 3, 5)}
    assert equal == {(1, (2, 4, 12)), (1, (2, 6, 6)), (1, (3, 3, 6)),
                     (1, (3, 4, 4)), (1, (2, 2, 2, 3)), (2, (2, 3))}
    print("Strictly between 1 and 7/6", sorted(mid))
    print("At 7/6, (ends, cones)", sorted(equal))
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
        if s in (10, 11) and 7*(2*l) <= 6*(s-2):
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
    assert delta >= F(7, 6) and ends >= 1 and T > 0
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
    assert 2**20*6**26 < 2**28*5**26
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
    assert F(7, 4)*pi2+F(3, 2) < 13 and 13**3-26 < 245**2-2
    # The remaining order-six case needs the two disjoint cone disks.
    r = F(588, 1000)
    assert 0 < 5-8*r**2 and (5-8*r**2)**2 < 5
    assert pi2*(F(17,15)-((r+1/r)/2-1)/5-F(1,24)) < F(669,100)
    sqrt2, sqrt3, phi, c12 = map(F, ("1.42", "1.733", "1.62", "1.932"))
    assert sqrt2**2 > 2 and sqrt3**2 > 3 and phi**2-phi > 1
    assert c12**2-2 > 0 and (c12**2-2)**2 > 3
    cutoff = F("11.61")
    assert max(phi*F("6.8"), sqrt3*F("6.69"), c12*(4+c12)) < cutoff
    # Convex majorants in the second-arc bound, endpoints only.
    for x in (F(3), F(7)):
        assert x/(x-2)*(F("1.74")+(x+5)/4) < cutoff
    for x in (F("3.5"), F(7)):
        assert (x+sqrt2)/(x-2)*(sqrt2+(x+4)/4) < cutoff
    for x in (F("3.8"), F(7)):
        assert (x+2)/(x-2)*(2+x/F("2.4")) < cutoff
    assert F("2.4")**2 < F("5.8")
    # Integral traces against a complex structure and in (3,3,4).
    for c, bound, target in [(2, "7.6", 732), (sqrt3, "6.6", 490), (phi, "6.16", 242)]:
        y = F(bound)
        assert F("3.8")*c <= y and y**3-2*y < target
    for y, extra, target in [(F("6.4"), 0, 735), (F("4.5"), 4, 490)]:
        assert 2*(y**3-2*y)+extra < target
    assert F("4.5")*sqrt2 < F("6.4")
    # Fixed plane congruence, D plus two simple rotations.
    spectra = {4: ((0, 0), (2, 0)), 5: ((-1, -1),),
               6: ((0, -2), (3, 1)), 12: ((1, -3),)}
    for order, other, expected in [(3, 12, {4}), (4, 5, {2}),
                                   (4, 6, {4, -2}), (6, 4, {2, -2}), (6, 5, {2})]:
        b = {3: -1, 4: 0, 6: 1}[order]
        assert {(b-2)*(u-2*b)-b*t*t for t, u in spectra[other]} == expected
    assert 4*sqrt3 < 7 and 7**3-14+1 < 2*245
    assert 2*(2+7**4+7**3)+1 < 245**2
    print("Second arc, integral short traces, and exterior square bounds verified.")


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
        for g, s, ns in [(0, 1, [2, 6, 6]), (0, 2, [2, 3]), (0, 3, [2]),
                         (1, 2, []), (0, 1, [2, 2, 2, 3])]:
            assert explicit_bound(T, g, s, ns) <= T*2**(4*T)*factorial(T)
    print("Checked the two sums against T*2^(4T)*T! for 250 numerical inputs.")
