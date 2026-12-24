"""Exact checks for a period basis and a rectangular enclosure on Schoen's quintic."""
from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import factorial

A = list(product(range(5), repeat=4))
R = [6,37,137,157,161,163,167,187,287,318]
S = [6,26,30,31,126,130,131,150,151,155,187,287,307,311,312]


def check_cycles(indices, expected):
    assert Counter(sum(A[i]) % 5 for i in indices) == expected
    # Project the 16 vertices to the 125 node indices; signed sums must cancel.
    intersections = Counter()
    for i in indices:
        for mask in product((0, 1), repeat=4):
            b = [x+y for x, y in zip(A[i], mask)]
            l = sum(b) % 5
            if l in (0, 1):
                intersections[tuple((x+l) % 5 for x in b)] += (-1)**(sum(mask)+l)
    assert not any(intersections.values())


def pairing(i, j):
    d = [(y-x) % 5 for x, y in zip(A[i], A[j])]
    return ((-1)**d.count(1)*int(set(d) <= {0, 1})
            - (-1)**d.count(4)*int(set(d) <= {0, 4}))


def gamma_bounds(j):
    # Integrate t^(j/5-1) times the Taylor bounds of orders 139 and 140 on [0,32].
    def term(n):
        return F((-32)**n * 2**j * 5, (5*n+j)*factorial(n))
    low = sum(term(n) for n in range(140))
    assert low > 0
    return low, low + term(140) + F(1, 2**32)


def sum_bounds(j, N=500):
    total = term = F(1)
    for m in range(j, j+5*N, 5):
        term *= F(m**4, (m+1)*(m+2)*(m+3)*(m+4))
        total += term
    return total, total + F(j*j, 25*N)


def bracket(start, scale=10**8):
    return F(start, scale), F(start+1, scale)


def dot(coeffs, weights):
    """Bounds for a linear combination of positive weights with signed coefficients."""
    lo = hi = F(0)
    for (sign, cs), ws in zip(coeffs, weights):
        lo += sign * cs[sign < 0] * ws[sign < 0]
        hi += sign * cs[sign > 0] * ws[sign > 0]
    return lo, hi


def ratio(a, b):
    assert b[1] < 0
    values = [x/y for x in a for y in b]
    return min(values), max(values)


def run():
    check_cycles(R, {0: 5, 2: 5})
    check_cycles(S, {2: 10, 3: 5})
    assert sum(pairing(i, j) for i in R for j in S) == 1
    c, d = bracket(80901699), bracket(30901699)
    s, t = bracket(58778525), bracket(95105651)
    a, b = bracket(22360679774, 10**10)
    assert a*a < 5 < b*b
    for u, v, sign in [(c, s, 1), (d, t, -1)]:
        x, y = (a+sign)/4, (b+sign)/4
        assert u[0] < x < y < u[1]
        assert v[0]**2 < 1-y*y < 1-x*x < v[1]**2
    weights = [(F(145), F('145.1')), (F(226), F('226.1')),
               (F('85.1'), F('85.2')), (F('4.17'), F('4.19'))]
    for j, sin in enumerate([s, t, t, s], start=1):
        coeff = F(5**(j-1), factorial(j-1))
        low, high = [coeff*(g*h)**5*v for g,h,v in zip(gamma_bounds(j),sin,sum_bounds(j))]
        l, u = weights[j-1]
        assert l < low <= high < u
    re0 = dot([(-1,d), (-1,c), (1,c), (1,d)], weights)
    im0 = dot([(1,t), (-1,s), (-1,s), (1,t)], weights)
    re3 = dot([(1,c), (1,d), (-1,d), (-1,c)], weights)
    im3 = dot([(-1,s), (-1,t), (-1,t), (-1,s)], weights)
    den = [2*x for x in re0]
    x, y = ratio([a+b for a,b in zip(den,re3)], den)
    u, v = ratio([b-2*a for a,b in zip(reversed(im0),im3)], den)
    assert F('0.49') < x < y < F('0.51')
    assert F('0.95') < u < v < F('0.97')
    # Abel--Jacobi image of the second relation in papers/sections/nested.tex.
    assert F('-41.109') < im0[0] < im0[1] < F('-40.876')
    assert F('-383.815') < im3[0] < im3[1] < F('-383.553')
    ends = [(5*a-3*b)/(5*(b-2*a)) for a in im0 for b in im3]
    left, right = F('-0.6273'), F('-0.6270')
    assert left < min(ends) <= max(ends) < right
    assert all((2*k*left)//1 == (2*k*right)//1 for k in [2,3,5,10,12,23])
    print('Abel--Jacobi image OK: -0.6273 < Im xi / Im tau < -0.6270')
    print('Schoen periods OK: intersection 1, 0.49 < Re tau < 0.51, 0.95 < Im tau < 0.97')


if __name__ == '__main__':
    run()
