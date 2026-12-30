"""Exact checks for period-covers.tex, two cusps and orders 2,12.

All trace thresholds are consequences of the geometric inequalities in
the paper.  The program verifies the ensuing rational estimates, the
square test and the remaining powers of the second cusp, not the VHS
estimates themselves.  Requires SymPy.
"""

from fractions import Fraction as F
from itertools import combinations_with_replacement
from math import isqrt

from sympy import Matrix, Rational, diag, eye, simplify, symbols, trace, zeros

K = 245
B = F("1.932")
CAP = F("11.61")


def U(x):
    return x**3 - 2 * x


def E(x):
    return 2 + x**4 + x**3


def turn(x):
    return CAP * (x * x - 4) / (2 * x * (x + B)) - 1


def cosh_of_log(t):
    return (t + 1 / t) / 2


def thresholds():
    assert B * B - 2 > 0 and (B * B - 2) ** 2 > 3
    assert CAP / B - B > F("4.07")
    for x in [F("3.25"), F("6.5")]:
        assert (x * x + 2 * B) / (x - 2) < CAP
    assert U(B * F("3.25")) + 2 < K
    assert 2 * (F("3.25") + 2) < CAP
    for x in [F("4.07"), F("6.58")]:
        assert (x + B) * (4 + x * x) / (x * x - 4) < CAP
    # For a first contact at B or D, if C is long, the other arc is short.
    for x, lower, lam, bound in [
        ("4.07", "3.7", "4.8", "1.04"),
        ("5", "4.8", "6.58", "1.2"),
        ("6.2", "5.75", "8.5", "1.08"),
    ]:
        x, lower, lam, bound = map(F, [x, lower, lam, bound])
        assert turn(x) > cosh_of_log(lower)
        assert cosh_of_log(lam / lower) < bound
        if x < 6:
            assert 4 + 2 * x * bound < x * x - 4
        else:
            assert B * x + 4 + 2 * bound * (x + B) < x * x - 4
    assert F("4.8") + 1 / F("4.8") > 5
    assert F("3.5") / F("1.5") * (2 + F("2.87")) < CAP
    assert F("2.87") ** 2 > F("6.2") + 2
    # The two short words and the compression to a Lagrangian plane.
    x = F("6.2")
    X, Y = B * x + 2, 2 * x + B
    assert E(X) + E(Y) + 6 < 2 * K * K
    assert E(Y) < K * K - 2 - 37 * K
    assert U(Y) + 1 < 12 * K
    x = F("3.5")
    X, Y = B * x + 2, 2 * x + B
    assert E(X) + E(Y) + 6 < K * K
    assert U(X) + 3 < 3 * K
    assert E(X) < 2 * K * 15
    # At the second end use t<=1.2 and cosh(t)-1 <= .57*t^2.
    assert B * (F("3.5") + B) < F("10.5")
    assert 4 * F(22, 7) / F("10.5") < F("1.2")
    assert 1 / (2 * (1 - F("1.2") ** 2 / 12)) < F(".57")
    assert 3 * (1 + 12 * F(".57") ** 2) / (8 * F("3.14") ** 2) < F(".19")
    assert F(".19") * F("10.5") ** 3 * 36 < 8000
    sizes = (2, 3, 4, 5, 6, 12)
    signatures = {
        pair: 2 - F(1, pair[0]) - F(1, pair[1])
        for pair in combinations_with_replacement(sizes, 2)
    }
    assert {
        pair for pair, value in signatures.items() if F(17, 12) < value <= F(22, 15)
    } == {(3, 5)}
    print("Rational trace, turn and second-cusp bounds verified.")


def symbolic():
    """Use v_J, Bv_J, v_R, Bv_R as a basis. No metric square roots."""
    m, n, d, a, k = symbols("m n d a k", nonzero=True)
    X = Matrix([[1 - d, (1 - d) / 2 + a], [0, -n * (1 + d) / m]])
    Y = (1 - d * d) * X.inv()
    J = Matrix([[0, 1], [-1, 0]])
    Q = diag(m * J, -n * J)
    B0 = diag(-J, Matrix([[0, -1], [1, 1]]))
    D = (d * eye(2)).row_join(X).col_join(Y.row_join(-d * eye(2)))
    v = Matrix([1, 0, 1, 0])
    M = B0 * D * (eye(4) + k * v * v.T * Q)
    z = k * (m - n) - d
    assert simplify(D * v - v) == zeros(4, 1)
    assert simplify(D**2 - eye(4)) == zeros(4)
    assert simplify(D.T * Q * D - Q) == zeros(4)
    assert simplify(trace(M) - z) == 0
    sq = 3 * m * m * (d - 1) ** 2 + 4 * n * n * (d + 1) ** 2 + 4 * m * m * a * a
    assert (
        simplify(2 * m * n * (trace(M * M) + 4 * d * d - z * z - 2 * k * m) - sq) == 0
    )
    return M, (m, n, d, a, k), B0


def powers():
    M, par, B0 = symbolic()
    hits = {}
    for z in [-3, -2, -1, 1, 2, 3]:
        c = abs(z) - 2
        for p in [-1, 1]:
            d = K * p - z
            for m in range(1, 15):
                n = m - p
                if n == 0:
                    continue
                G = c * c + 4 * d * d - z * z - 2 * K * m
                disc = (
                    2 * m * n * G - 3 * m * m * (d - 1) ** 2 - 4 * n * n * (d + 1) ** 2
                )
                if disc < 0 or isqrt(disc) ** 2 != disc:
                    continue
                assert disc == 0 and m == 2 and p * z < 0
                repl = dict(zip(par, [m, n, d, 0, K]))
                M0 = M.subs(repl)
                C = (1 if z > 0 else -1) * M0.inv()
                assert C.trace() == abs(z) and (C**2).trace() == c * c
                order = {-1: 3, 0: 4, 1: 6}[c]
                nil = C**order - eye(4)
                assert nil.rank() == 1 and nil**2 == zeros(4)
                val = -trace(B0**2 * nil) / order
                assert val > 8000
                assert z not in hits
                hits[z] = val
    assert list(hits.values()) == [
        60023,
        29766,
        19681,
        Rational(58063, 3),
        29276,
        59043,
    ]
    print("Six candidates and the charge required at the second cusp:", hits)


if __name__ == "__main__":
    thresholds()
    powers()
