"""Exact checks for cusp-comparison.tex, with SymPy and rational intervals."""
from fractions import Fraction as F
from itertools import combinations_with_replacement
from math import factorial
import sympy as s


def atan_bound(d):
    x = F(1, d)
    a = sum((-1)**j*x**(2*j+1)/(2*j+1) for j in range(20))
    return a, a+x**41/41


def pi_interval():
    a, b = atan_bound(5)
    c, d = atan_bound(239)
    return 16*a-4*d, 16*b-4*c


def exp_interval(x, y):
    assert 0 < x <= y < 16
    def partial(t):
        v = F(1)
        for j in range(80, 0, -1):
            v = 1+t*v/j
        return v
    return partial(x), partial(y)+y**81/factorial(81)/(1-F(16, 82))


def width(l):
    """A rational enclosure of W(l); all divisors are checked positive."""
    a, b = pi_interval()
    t, u = 4*a/l, 4*b/l
    x, y = exp_interval(t, u)
    sh, Sh = (x-1/x)/2, (y-1/y)/2
    ch, Ch = (x+1/x)/2, (y+1/y)/2
    # hyperbolic cosine is increasing at positive arguments
    h, H = sh-u, Sh-t
    d, D = t*sh+2-2*Ch, u*Sh+2-2*ch
    assert 0 < h < H and 0 < d < D and 1 < ch < Ch
    return 4*a/H*(1+(ch-1)**2/D), 4*b/h*(1+(Ch-1)**2/d)


def bounds():
    for l, lo, hi in (("11.61", "244.99", "245"),
                      ("11.6101", "245", "245.01"),
                      ("0.8", "0.9", "0.93"), ("1.5", "1.97", "2")):
        v, w = width(F(l))
        assert F(lo) < v <= w < F(hi)
        print(l, "W between", lo, hi)
    # Signatures with at least two cusps and delta<2.
    possibilities = []
    for g in range(2):
        for ends in range(2, 5):
            for r in range(5):
                for ns in combinations_with_replacement(range(2, 6), r):
                    delta = 2*g-2+ends+sum((1-F(1, n) for n in ns), F(0))
                    if 0 < delta < 2:
                        possibilities.append((delta, g, ends, ns))
    assert max(possibilities) == (F(59, 30), 0, 2, (2, 3, 5))
    assert F(1161, 100)+F(1, 5) > 6*F(59, 30)
    print("Largest allowed area below 2:", max(possibilities))


def thirteen():
    ks = [26, 32, 2198, 4063, 1383, 6637, 2006,
          7143, 1618, 2818, 1583, 7573, 1746]
    lengths = [2642, 2852, 12154, 29856, 20813, 35177, 23576,
               36051, 21938, 26417, 21778, 36762, 22505]
    for j, (k, b) in enumerate(zip(ks, lengths)):
        eta = F(1, 2) if j < 3 else F(1)
        assert width(F(b, 1000)/eta)[1] < k
        assert width(F(b+1, 1000)/eta)[0] > k
    assert width(F(85, 100))[1] < 1
    q = F(sum(lengths), 1000)
    z = q+F(sum(lengths[:3]), 1000)
    assert q == F(292521, 1000) and z == F(310169, 1000)
    for area, extra, genus, pts in [(q, F(3, 4), 19, 57), (z, F(17, 20), 21, 61)]:
        assert min(p for p in range(100) if 6*(2*p+11) > area) == genus
        assert min(n for n in range(13, 100)
                   if 6*(n-2) > area+extra*(n-13)) == pts
        print("Sum lower bound", area, "genus >=", genus, "or points >=", pts)


def flags():
    # Check determinant identities including nontrivial repeated roots.
    x = s.Symbol("x")
    for roots in [(0,)*5, (1, 0, 0, -1), (2, 2, -1, -1, -2),
                  (1, 1, 0, 0, -1, -1), (2, 1, 0, -1, -2)]:
        n = len(roots)
        assert sum(roots) == 0
        # The inverse Laplace transform is the leading coefficient of exp(sX)
        # in the quotient by the monic polynomial having these roots.
        moments = [sum((s.exp(a*x)*x**j*s.Rational(1, factorial(j)) *
                        s.diff(s.prod((x-b)**(-1) for b in roots if b != a),
                               x, roots.count(a)-1-j).subs(x, a) /
                        factorial(roots.count(a)-1-j)
                        for a in set(roots) for j in range(roots.count(a))), s.S.Zero)]
        for _ in range(1, 2*n):
            moments.append(s.diff(moments[-1], x).expand())
        assert [m.subs(x, 0) for m in moments[:n]] == [0]*(n-1)+[1]
        tau = [s.S.One]
        for i in range(1, n+1):
            mat = s.Matrix(i, i, lambda a, b: moments[a+b])
            tau.append(((-1)**(i*(i-1)//2)*mat.det(method="domain-ge")).expand())
        assert tau[-1] == 1
        for j in range(1, n):
            u = tau[j]
            assert (s.diff(u, x)**2-u*s.diff(u, x, 2)-tau[j-1]*tau[j+1]).expand() == 0
        print("Hankel and Toda identities:", roots)
    H, D = s.sinh(x)-x, x*s.sinh(x)+2-2*s.cosh(x)
    for a, b in [(H, D), (D, H**2)]:
        assert (a.diff(x)**2-a*a.diff(x, 2)-b).rewrite(s.exp).expand() == 0
    # Verify the two positive vertical equations with t as independent variable.
    assert (D.diff(x)*H.diff(x)-D*H.diff(x, 2)-H*H.diff(x)).rewrite(s.exp).expand() == 0


if __name__ == "__main__":
    flags()
    bounds()
    thirteen()
