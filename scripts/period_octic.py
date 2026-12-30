"""The (3,4) two-cusp calculation in period-covers.tex.

Only the Python standard library is needed.  All tests are over the
integers or rationals. A lift is a candidate until it passes the sign
condition at the second cusp. This does not test existence of a VHS.
"""

from collections import Counter
from fractions import Fraction as Rat
from math import isqrt

K = 245


def bounds():
    """Rational bounds on the two hyperbolic ranges."""
    b = Rat("1.415")
    assert b**2 > 2

    def upper(x):
        return x**3 - 2 * x

    x0 = Rat("3.8")
    x1 = Rat("10.61")
    for x in [x0, x1]:
        # Tangent upper bound on sqrt(x+1), and the chosen-turn formula.
        assert (x + 1) * (3 + (x + 1) / 4) / (x - 2) < Rat("11.61")
        assert (x + 1) * (x + b) / (x - 2) < Rat("16.5")
    assert upper(x0 + 2 * b) < 279
    assert upper(x1 + 2 * b) < 2401
    assert upper(2 * x0 + b) + upper(x0 * b + 2) < 2 * 3 * K
    w = x0 * (x0 + 2 * b)
    assert upper(w) + upper(x0 + 2 * b) < 23 * 3 * K
    assert upper(w + 2) + upper(3 * x0 + 2 * b) < 32 * 3 * K
    # At 24 and 34 use a geometric tail after t^2/2.
    for length, limit in [(24, 10), (34, 26)]:
        assert 4 * Rat(22, 7) / length < Rat(".53")
        assert 1 / (2 * (1 - Rat(".53") ** 2 / 12)) < Rat(".52")
        assert (
            24 * Rat(22, 7) * (1 + 12 * Rat(".52") ** 2)
            < limit * K * (4 * Rat("3.14") / length) ** 3
        )
    assert b * Rat("16.5") < 24
    # C first: split the cosh argument 2:1, then use the trace bounds.
    for x in [Rat("3.55"), Rat("6.5")]:
        rad = x + Rat(".62")
        assert rad**2 > x**2 - 1 + b * x
        assert (x + 2 * b + 2 * rad * (2 * x + 5) / 9) / (x - 2) < Rat("11.61")
        assert (b * x + 2 + 2 * rad * (x + 16) / 18) / (x - 2) < Rat("10.5")
    assert upper(b * Rat("3.55") + 1) < 207
    assert upper(Rat("3.55") + b) < 113
    checked = 0
    factors = []
    for width in range(246, 328):
        for s in range(14, 39):
            checked += 1
            if (3 * s * s - 2) % width == 0:
                factors.append((s, width))
                assert width + 1 - 3 * s > 207
    assert checked == 2050
    assert sorted(factors) == [(14, 293), (22, 290), (23, 317), (32, 307)]
    assert 6 not in {x * x % 7 for x in range(7)}


def quotient_rows(r):
    """Yield m,h,s and a,b,c scaled by mD; both root orders are needed."""
    if r == 0:
        # The h=0 case is excluded separately by the square modulo seven.
        for m in range(1, 23):
            D = m * m
            for h in range(1, 32):
                prod = h * h - h * m + m * m
                for i in range(1, prod + 1):
                    if prod % i == 0:
                        j = prod // i
                        yield m, h, i + j, -h * D, j * D, -i * D
        return
    assert r == 1
    for m in range(2, 23, 4):
        D = m * m - 2
        N = m * D
        for h in range(-2, 35):
            for s in range(1, m * (K * m + 278) + 1):
                a = -m * m * h + m - s
                disc = (D * s) ** 2 - 4 * (a * a + a * N + N * N)
                if disc < 0:
                    continue
                root = isqrt(disc)
                if root * root != disc:
                    continue
                for signed in {root, -root}:
                    assert (D * s + signed) % 2 == 0
                    b = (D * s + signed) // 2
                    yield m, h, s, a, b, b - D * s


def lifts(r, row):
    """Enumerate the possible z,u,Dp,Dq by intersecting a line and a conic."""
    m, _h, s, a, b, c = row
    D = m * m - 2 * r * r
    N = m * D
    H = (s - 2 * m) * D - a
    assert H > 0 and b > 0 > c
    assert b - c == D * s and -b * c == a * a + a * N + N * N
    cap = 2400 if not r and m <= 9 else 278
    for z in range(-3 if r else 0, 4):
        for u in range(-cap, cap + 1):
            W = K * m * m + m * u - s
            Z = m * m * z + r * (3 * m + m * u - 2 * s)
            disc = 12 * W * H - 3 * Z * Z
            if disc < 0:
                continue
            root = isqrt(disc)
            if root * root != disc:
                continue
            for signed in {root, -root}:
                p, rp = divmod((2 * b - a - 2 * N) * Z + a * signed, 2 * H)
                q, rq = divmod(-(c + 2 * a + N) * Z + (c + N) * signed, 2 * H)
                if rp or rq or (r == 0 and (p % m or q % m)):
                    continue
                assert (c + N) * p - a * q == N * Z
                assert -c * p * p + (2 * a + N) * p * q + b * q * q == 3 * N * N * W
                yield z, u, p, q


def product(left, right):
    cols = list(zip(*right))
    return [[sum(x * y for x, y in zip(row, col)) for col in cols] for row in left]


def trace(X):
    return sum(row[i] for i, row in enumerate(X))


def second_cusp(r, row, lift):
    """Independent 4-by-4 matrix test. Keep common denominators explicit."""
    m, h, s, a, b, c = row
    z, u, p, q = lift
    D = m * m - 2 * r * r
    N = m * D
    E = m * m * N
    # B and P below include the factors m^2 and E, respectively.
    B = [
        [-r * m, 0, r * m, -D],
        [m * m, r * m, 0, -r * m],
        [-r * m, D, -r * m, 0],
        [0, r * m, m * m, r * m],
    ]
    P = [
        [E, c * p - a * q, (m * u - s) * m * N, (-N - a) * p - b * q],
        [0, m * m * a, m**3 * p, m * m * b],
        [0, 0, E, 0],
        [0, m * m * c, m**3 * q, m * m * (-N - a)],
    ]
    X = product(B, P)
    F = m * m * E
    assert trace(X) == F * z and trace(product(B, X)) == F * m * m * u
    X2 = product(X, X)
    assert -m * X2[2][0] == F * F * (h + r * z)
    if trace(X2) != F * F * (z * z - 4 * abs(z) + 4):
        return None
    assert z == r == 1  # C has complementary trace -1 and X/F represents C^{-1}
    pairing = Rat(m * product(X, X2)[0][2], F**3)
    assert pairing < 0  # impossible since t > 0
    return pairing


def check():
    bounds()
    hits = []
    expected = [(3624, 52162, 0), (648, 1568, 4)]
    for r in [0, 1]:
        count = Counter()
        for row in quotient_rows(r):
            count["quotients"] += 1
            for lift in lifts(r, row):
                count["lifts"] += 1
                pairing = second_cusp(r, row, lift)
                if pairing is not None:
                    count["spectra"] += 1
                    hits.append((row, lift, pairing))
        assert (count["quotients"], count["lifts"], count["spectra"]) == expected[r]
        print(
            f"r={r}: {count['quotients']} quotients, {count['lifts']} lifts,",
            f"{count['spectra']} matching the characteristic polynomial",
        )
    for row, lift, pairing in sorted(hits):
        print(row, lift, "Q(B^2 v, (BP)^3 B^2 v) =", pairing)
    assert sorted(hit[-1] for hit in hits) == [-21538, -17800, -9922, -8200]
    print("All four fail the sign test.")


if __name__ == "__main__":
    check()
