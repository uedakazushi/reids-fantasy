"""Exact checks for nodal-actions.tex. Requires Python 3 and SymPy."""

from itertools import product
from math import gcd
from sympy import Matrix, QQ, simplify, symbols


def field(n):
    k = QQ.cyclotomic_field(n)
    assert k.unit**n == k.one
    return k, k.unit, k.one


def point_average(n, l):
    k, z, one = field(n)
    q = n // l
    lam = z**q
    count = 0
    for r in range(1, l):
        tau = lam**r
        for a in range(1, n):
            if gcd(a, n) != 1:
                continue
            v, w = z**a, lam/(tau*z**a)
            assert v*w == lam/tau and w**(n//(3 if l == 3 else 2)) != one
            a0, a1 = k.zero, k.zero
            for j in range(1, n, l):
                t = one/((one-tau)*(one-v**j)*(one-w**j))
                a0 += t
                a1 += (tau+v**j+w**j)*t
            assert a1 == (lam+2)*a0 - (q*one)/(one-tau)
            if tau != lam:
                assert a0 == k.zero
            count += 1
    return count


def order_three():
    k, z, one = field(3)
    v = z**2
    point = one/((one-z)**2*(one-v))
    rational_curve = (one+2*v/(one-v))/(one-v)**2
    assert 9*point == one-v and 9*rational_curve == v-one


def order_eight():
    surviving = []
    for n in (4, 8, 12, 16, 20, 24, 28, 32):
        k,z,one = field(n)
        for a in range(1, n):
            if gcd(a,n) > 1:
                continue
            w = z**a
            pos = one/(2*(one-w)*(one-one/w))
            neg = one/(2*(one+w)*(one+one/w))
            for r in range(5):
                if r*pos+(4-r)*neg == 2*one:
                    surviving.append((n,a,r))
    assert surviving == [(8,a,2) for a in range(1,8,2)]
    for a in range(1,8,2):
        # Tangent and normal weights on an invariant rational curve,
        # represented by exponents of the same primitive eighth root.
        same_shift = {d for d in range(8)
                         if sorted((r-d*a) % 8 for r in [4,-a]) == sorted([4,a])}
        # Only the subline of highest degree is needed. The complementary
        # quotient line has degree -2-d.
        line = {d for d,x in product(range(8),range(2))
                if sorted([([4,-a][x]-d*a) % 8,
                           ([4,-a][1-x]+(d+2)*a) % 8]) == sorted([4,a])}
        assert line == {0,3,6} and same_shift == {3}
    return surviving


def flop():
    a,b,c,d,u,r = symbols("a b c d u r")
    # On the a-axis the rho eigencoordinate is u on W+ and c on W-.
    plus = Matrix([[a,b],[a*u,b*u]])
    minus = Matrix([[a,a*r],[c,c*r]])
    assert plus.det() == minus.det() == 0
    assert simplify(minus.subs({r:b/a,c:a*u})-plus).is_zero_matrix
    assert plus[1,0].diff(u) == a
    # On the d-axis it is c on W+ and r on W-.
    plus = Matrix([[u*c,u*d],[c,d]])
    minus = Matrix([[b*r,b],[d*r,d]])
    assert plus.det() == minus.det() == 0
    assert simplify(minus.subs({r:c/d,b:d*u})-plus).is_zero_matrix
    assert (c/d).diff(c) == 1/d


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError("Please enable assertions.")
    order_three()
    cases = sum(point_average(n,l) for n,l in [(9,3),(27,3),(16,4)])
    print('exact point averages:', cases)
    print('order, exponent, equal sign count:', order_eight())
    flop()
    print('normal-line maps: zero at P, pole at Q')
