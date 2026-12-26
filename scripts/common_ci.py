"""Exact localization for graphs and conics in §5. Python 3.8+, stdlib."""
from fractions import Fraction
from itertools import combinations, combinations_with_replacement, permutations, product
from math import prod, isqrt


def tangent(pair, ambient):
    return prod(i - j for i in pair for j in ambient if j not in pair)


def graphs(a, b, base):
    c, n = 4 - a - b, 3 + a + b
    P = {base**j for j in range(n + 1)}
    E = {base**j for j in range(n + 1, n + 5)}
    total = Fraction()
    for pair in combinations(P, 2):
        for r, t in permutations(E, 2):
            u, v = E - {r, t}
            flag = (r-u)*(r-v)*(r-t)*(u-t)*(v-t)
            weights = {i+j for i in pair for j in (u, v)}
            assert len(weights) == 4
            for ell in weights:
                rest = weights - {ell}
                sub = prod(i+r for i in pair) * prod(rest)
                quotient = prod(i-t for i in pair) * prod(z-u-v for z in rest)
                plucker = prod(z+r for z in rest)
                total += Fraction(sub**a * quotient**b * plucker**c,
                                  tangent(pair, P) * flag * prod(z-ell for z in rest))
    return total


def conics(base):
    X = {base**j for j in range(6)}
    total = Fraction()
    for I in combinations(X, 3):
        W2, W4 = ({sum(w) for w in combinations_with_replacement(I, d)} for d in (2, 4))
        assert (len(W2), len(W4)) == (6, 15)
        for q in W2:
            rem = W2 - {q}
            total += Fraction(prod(rem)*prod(x for x in W4 if x-q not in W2),
                              tangent(I, X)*prod(x-q for x in rem))
    return total


def bounds():
    for degrees, h, expected in (
        ((2, 4), 89, (53, 11, 13, 54, 41)),
        ((3, 3), 73, (56, 11, 13, 56, 28)),
        ((2, 2, 3), 73, (58, 12, 16, 60, 30)),
        ((2, 2, 2, 2), 65, (46, 11, 15, 46, 10)),
    ):
        kappa = sum(d*(d-1)//2 for d in degrees)
        degree = prod(degrees)
        delta = 101 - h
        assert kappa * degree <= 64 and expected[0] <= 58
        candidates = []
        for t in range(delta, expected[0] + 1):
            for a in range(1, 32):
                D1 = 10*a - kappa*degree
                for b in range(1, a*a//5 + 1):
                    D2, J = kappa*b - 50, a*a - 5*b
                    if D1 >= t and D2 >= t-delta and t*J >= D1**2 and J >= 3*D1-2*t:
                        candidates.append((t, a, b, D1, D2))
        assert candidates == [expected]
        t, a, b, D1, D2 = expected
        assert D2 == t-delta and a*a-5*b == 3*D1-2*t
        print(degrees, "lower bound", h+t, "lines V,W", D2, 2*t-D1, "conics W", D1-t)


def resolution_rings():
    """Check the chamber count and integral cubic comparisons in §5."""
    mult = (40, 12, 1, 40, 1, 3)

    def degrees(x, y, z):
        return (y, y-z, 2*y-z, x+z, x, -z)

    def intervals(walls):
        lo, *rest = sorted(walls)
        ends = [lo] + rest
        return [lo-1] + [Fraction(a+b, 2) for a, b in zip(ends, rest)] + [rest[-1]+1]

    chambers = {}
    for c in (2, -2):
        for a in intervals([0, -c]):
            for b in intervals([0, c//2, c]):
                signs = ''.join('1' if d < 0 else '0' for d in degrees(a, b, c))
                assert signs not in chambers
                if a > max(0, -c) or b > max(0, c):
                    chambers[signs] = "projection"
                elif c > 0 and -c < a < 0 and c//2 < b < c:
                    chambers[signs] = "L+D"
                else:
                    chambers[signs] = None
    assert len(chambers) == 24
    assert sum(v == "projection" for v in chambers.values()) == 12
    assert [s for s, v in chambers.items() if v == "L+D"] == ["010011"]
    models = sorted(s for s, v in chambers.items() if v)
    signatures = {s: [] for s in models}
    for p in (17, 19):
        counts = dict.fromkeys(models, 0)
        for x, y, z in product(range(p), repeat=3):
            C = (5*x**3 + 33*x*x*y + 39*x*y*y + 8*y**3
                 + 3*z*(x*x+10*x*y+9*y*y) - 3*z*z*(3*x+y) - 7*z**3)
            delta = [n*d**3 for n, d in zip(mult, degrees(x, y, z))]
            for s in models:
                counts[s] += (C-sum(d for d, bit in zip(delta, s) if bit == '1')) % p == 0
        for s in models:
            signatures[s].append(counts[s])
    print("Signs and numbers of affine zeros mod 17 and 19:", signatures)
    exceptional = ["000000", "000100", "100000"]
    assert [s for s in models if signatures[s] == [305, 343]] == exceptional
    assert len({tuple(v) for v in signatures.values()}) == 11

    def Q(x, y):
        return x*x+3*x*y+y*y

    def f(i, x, y):
        return (5-40*(i == 1))*x**3+33*x*x*y+39*x*y*y+(8-40*(i == 2))*y**3

    # Columns of B, then 4s, 4t. Opposite determinants exchange the two rays.
    for i, j, rows in [
        (0, 1, [(-1, 3, 0, 1, 2, 0), (0, 1, -1, 3, -1, 3)]),
        (0, 2, [(1, 0, 3, -1, 0, 7), (3, -1, 1, 0, 6, 1)]),
        (1, 2, [(0, 1, 1, 0, -1, 1), (8, -3, 3, -1, 23, 7)]),
    ]:
        assert {a*d-b*c for a,b,c,d,s,t in rows} == {-1, 1}
        for a, b, c, d, s, t in rows:
            assert s % 4 or t % 4
            for x, y in ((1, 0), (0, 1), (1, 1), (1, -1)):
                u, v = a*x+c*y, b*x+d*y
                assert Q(u, v) == Q(x, y)
                assert f(i, x, y)-f(j, u, v) == 3*(s*x+t*y)*Q(x, y)
    print("97 nodes: 24 chambers, 13 projective choices, 13 inequivalent integral cubics")


def main():
    bounds()
    resolution_rings()
    assert all(1279 % j for j in range(2, isqrt(1279)+1))
    assert 92288 == 2**7 * 7 * 103
    assert all(92288 % j for j in (1279, 1280, 3))
    for base in (5, 7):
        assert conics(base) == 92288
    print("conics 92288   prime 1279")
    starts, ends = [], []
    print("a b | S T | graphs | N_min N_max")
    for a, b, h, count in ((1, 0, 101, 486), (2, 0, 73, 404),
                            (2, 1, 73, 340), (2, 2, 65, 288)):
        for base in (5, 7):
            assert graphs(a, b, base) == count
        t = 40 + a*a + b*b
        s = t + h - 89
        start = h + t
        starts.append(start)
        ends.append(start + count)
        assert start == 89 + s
        print(a, b, "|", s, t, "|", count, "|", start, start + count)
    assert (max(starts), min(ends)) == (142, 401)
    for h, free in zip((101, 89, 73, 73, 65), (2439, 1104, 885, 624, 436)):
        assert 2 <= 142 - h <= 401 - h <= free


if __name__ == "__main__":
    main()
