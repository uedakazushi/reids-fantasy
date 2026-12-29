"""Integral checks for pfaffian-motives.tex, Sections 2 and 4.

Run python3 scripts/pfaffian_motives.py from the repository root.
Python >=3.8, standard library, assertions enabled. All arithmetic is exact.
"""
from collections import Counter
from itertools import combinations
from math import gcd


def determinant(matrix):
    """Fraction-free elimination with exact division."""
    a = [list(row) for row in matrix]
    n = len(a)
    assert n and all(len(row) == n for row in a)
    sign, denom = 1, 1
    for i in range(n - 1):
        if not a[i][i]:
            j = next((j for j in range(i + 1, n) if a[j][i]), None)
            if j is None:
                return 0
            a[i], a[j] = a[j], a[i]
            sign = -sign
        for j in range(i + 1, n):
            for k in range(i + 1, n):
                num = a[i][i] * a[j][k] - a[i][k] * a[j][i]
                a[j][k], left = divmod(num, denom)
                assert left == 0
        denom = a[i][i]
    return sign * a[-1][-1]


def polynomial(*ranges):
    result = Counter({0: 1})
    for shifts in ranges:
        step = Counter()
        for j in shifts:
            for d, coeff in result.items():
                step[j + d] += coeff
        result = step
    return result


def multiply_h(m, c):
    result = Counter()
    for (a, b), v in c.items():
        if a < m - 2:
            result[a + 1, b] += v
        if b < a:
            result[a, b + 1] += v
    return result


def pair(m, k, x, y):
    c = Counter({x: 1})
    for _ in range(k):
        c = multiply_h(m, c)
    return c[m - 2 - y[1], m - 2 - y[0]]


def check_fibres(m):
    r, d = (m - 1) // 2, 2 * m - 5
    # Dimensions of the cells from row-reduced matrices.
    base = polynomial(range(m - 1), range(0, m - 1, 2))
    for s in (r, r - 1):
        dims = Counter()
        for a, b in combinations(range(1, m + 1), 2):
            if a + b == 2 * s + 1:
                continue
            dims[2 * m - 1 - a - b - int(a + b < 2 * s + 1)] += 1
        assert dims == base + Counter({m - 1: r - s})
    classes = Counter()
    for j in range(m - 2):
        lo = [(j - b, b) for b in range(1 + j // 2)]
        hi = [(m - 2 - b, m - 3 - j + b) for a, b in lo]
        classes.update(map(sum, lo + hi))
        assert all(sum(y) == d - j for y in hi)
        assert determinant([[pair(m, 1, x, y) for y in hi] for x in lo]) == 1
    assert classes == base
    primitive = {(m - 1 - j, j): (-1) ** (j - 1) for j in range(1, r + 1)}
    assert not any(multiply_h(m, primitive).values())
    assert sum(c * pair(m, 0, p, (m - 3, 0)) for p, c in primitive.items()) == 1


def flag_minor(m, k, a):
    """The flag Jacobian: coordinates move e0 in V/e0 and U in R."""
    n = m - 1
    c = k - n + a
    assert 1 <= a < n and 0 < c and c * a <= n
    # Forms in the last c slots, encoded as elementary wedges on V/e0.
    forms = [[] for _ in range(c)]
    if a % 2 == 0:
        forms[0] = [(j, j + 1) for j in range(0, a, 2)]
        start = 1
    elif (a, c) == (3, 3):
        forms[0] = [(0, 1), (3, 2)]
        forms[1] = [(1, 2), (4, 0), (5, 2)]
        start = 2  # R columns 6,7,8 are used in the final slot.
    else:
        assert a == 1 and c <= n - 1
        start = 0
    for i in range(start, c):
        forms[i] = [(a + (i - start + int(a == 3)) * a + j, j) for j in range(a)]
    dim = a * (n - a)
    eye = [[int(i == j) for j in range(dim + n)] for i in range(dim)]
    for form in forms:
        for j in range(a):
            row = [0] * (dim + n)
            for p, q in form:
                row[dim + p] += int(q == j)
                row[dim + q] -= int(p == j)
            eye.append(row)
    nonzero = [i for i in range(dim + n) if any(row[i] for row in eye)]
    assert len(nonzero) == len(eye) == a * k
    assert abs(determinant([[row[i] for i in nonzero] for row in eye])) == 1
    return len(eye)


def check_linear(m, k, flags):
    even = range(0, m - 1, 2)
    left = polynomial(range(k - 1), range(m), even)
    right = polynomial(range(k), range(m - 1), even)
    low = min(m, k) - 1
    extra = polynomial([low], range(abs(m - k)), even)
    if m >= k:
        assert left + extra == right
    else:
        assert right + extra == left
    dx, dy = 2 * m - 4 - k, k - 4
    # Degrees outside the X interval automatically cancel.
    assert max(dx, dy) + low == max(k - 1 + dx, m - 1 + dy)
    for j in range(1, dx // 2 + 1):
        if extra[k - 1 + j] != 0:
            assert extra[k - 1 + dx - j] != 0
            continue
        if (m, k, j) == (9, 8, 3):
            cycle = [(3, 0), (2, 1)]
            mat = [[pair(m, k, x, y) for y in cycle] for x in cycle]
            assert mat == [[69, 48], [48, 42]]
            assert 7 * mat[0][0] - 10 * mat[0][1] == 3
        else:
            flags[m, k, j] = flag_minor(m, k, j)


def check_reduction():
    for e in (1, 3):
        for v in range(2, 201):
            for x in range(1, e * v):
                if gcd(x, v) != 1:
                    continue
                a = min(x, e * v - x)
                b = min(v % a, (-v) % a)
                assert a and b < v and gcd(a, b) == 1


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Do not disable assertions.")
    flags, count = {}, 0
    for m in range(5, 42, 2):
        check_fibres(m)
        for k in range(4, min(10, 2 * m - 4) + 1):
            check_linear(m, k, flags)
            count += 1
    check_reduction()
    assert flags[7, 7, 1] == 7
    print("19 odd ranks, %d linear-section pairs, %d flag minors" % (count, len(flags)))
    print("flag minor sizes:", flags)
    print("Exceptional pairing 3 and integral reduction verified.")
