"""Rational enclosures for the two roots on B=ABCD and all specialization parameters."""
from fractions import Fraction as F
from math import isqrt


def interval(x):
    return (x, x) if isinstance(x, int) else x


def add(x, y):
    return tuple(a+b for a, b in zip(interval(x), interval(y)))


def neg(x):
    a, b = interval(x)
    return -b, -a


def prod(x, y):
    v = [a*b for a in interval(x) for b in interval(y)]
    return min(v), max(v)


def sqrt(x, scale=10**18):
    a, b = interval(x)
    assert a >= 0
    return F(isqrt(a*scale**2//1), scale), F(isqrt(b*scale**2//1)+1, scale)


class Complex:
    def __init__(self, x, y=0):
        self.x, self.y = interval(x), interval(y)

    def __add__(self, t):
        return Complex(add(self.x, t.x), add(self.y, t.y))

    def __sub__(self, t):
        return self + Complex(neg(t.x), neg(t.y))

    def __mul__(self, t):
        return Complex(add(prod(self.x, t.x), neg(prod(self.y, t.y))),
                       add(prod(self.x, t.y), prod(self.y, t.x)))

    def norm(self):
        return add(prod(self.x, self.x), prod(self.y, self.y))

    def __truediv__(self, t):
        a, b = t.norm()
        assert a > 0
        return self * Complex(t.x, neg(t.y)) * Complex((F(1, b), F(1, a)))


def point(i):
    a, b, c = i//25, (i//5) % 5, i % 5
    return a, b, c, (-a-b-c) % 5, 0


def check():
    one, two = Complex(1), Complex(2)
    phi = (one + Complex(sqrt(5))) / two
    d = phi - one
    zeta = d/two + Complex(0, sqrt((one - d*d/(two*two)).x))
    powers = [one]
    for _ in range(4):
        powers.append(powers[-1]*zeta)
    L = Complex(0) - phi - zeta
    delta = Complex(-2)*(one + zeta*zeta + L*L) - d*d
    assert delta.y[1] < 0
    mod = Complex(sqrt(delta.norm()))
    root = Complex(sqrt(((mod+delta)/two).x), neg(sqrt(((mod-delta)/two).x)))
    V = (zeta, L, (d+root)/two, (d-root)/two, one)

    def coord(i):
        p = [powers[e] for e in point(i)]
        return (p[1]-L)/sum((a*b for a, b in zip(p, V)), Complex(0))

    x = {i: coord(i)/coord(47) for i in (38, 39, 42, 44, 48)}
    chi = x[39]*x[42]/(x[38]*x[44])
    for t, i, j in [(x[38], -255, 987), (x[48], 293, -741), (chi, -35, -65)]:
        for (a, b), c in [(t.x, i), (t.y, j)]:
            assert c < 1000*a <= 1000*b < c+1
    assert 1 < x[38].norm()[0] <= x[38].norm()[1] < F(11, 10)**2
    assert F(3, 4)**2 < x[48].norm()[0] <= x[48].norm()[1] < F(4, 5)**2
    assert F(7, 100)**2 < chi.norm()[0] <= chi.norm()[1] < F(8, 100)**2
    assert (x[48]-one).norm()[0] > 1
    print('Two distinct roots, 1<|x38|<1.1, 0.75<|x48|<0.8, |x48-1|>1, 0.07<|chi|<0.08')


if __name__ == '__main__':
    check()
