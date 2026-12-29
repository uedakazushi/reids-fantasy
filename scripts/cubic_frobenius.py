"""Linear algebra for a pencil of cubics over the field with 32 elements."""

from itertools import combinations_with_replacement as monomials
from itertools import zip_longest


# Binary coefficients in increasing powers, z^5+z^2+1.
def multiply(a, b):
    c = 0
    while b:
        if b & 1:
            c ^= a
        b >>= 1
        a <<= 1
        if a & 32:
            a ^= 37
    return c


M = [[multiply(a, b) for b in range(32)] for a in range(32)]
I = [0] + [row.index(1) for row in M[1:]]


def prod(*nums):
    out = 1
    for x in nums:
        out = M[out][x]
    return out


def reduce_rows(rows):
    rows = [row[:] for row in rows]
    piv = []
    det = 1
    for j in range(len(rows[0])):
        i = len(piv)
        k = next((u for u in range(i, len(rows)) if rows[u][j]), None)
        if k is None:
            continue
        rows[k], rows[i] = rows[i], rows[k]
        a = rows[i][j]
        det = M[det][a]
        piv.append(j)
        rows[i] = [M[x][I[a]] for x in rows[i]]
        for u in range(len(rows)):
            if u == i or not rows[u][j]:
                continue
            b = rows[u][j]
            rows[u] = [x ^ M[b][y] for x, y in zip(rows[u], rows[i])]
    return rows, piv, det if len(piv) == len(rows) else 0


def cubics(p):
    return [prod(x, x, y) for x in p for y in p] + [prod(*p)]


def basis(points):
    rows, piv, _ = reduce_rows([cubics(p) for p in points])
    if len(piv) != 8 or 9 in piv:
        return None
    ans = []
    for j in range(10):
        if j in piv:
            continue
        f = [0] * 10
        f[j] = 1
        for i, k in enumerate(piv):
            f[k] = rows[i][j]
        ans.append(f)
    return ans


def shift(f, g, t):
    return [a ^ M[b][t] for a, b in zip(f, g)]


def gradient(f, p):
    return [
        prod(f[j], p[0], p[0])
        ^ prod(f[3 + j], p[1], p[1])
        ^ prod(f[6 + j], p[2], p[2])
        ^ prod(f[-1], p[(j + 1) % 3], p[(j + 2) % 3])
        for j in range(3)
    ]


def discr(f):
    """Determinant after removing three columns for the Koszul relations."""
    assert f[9] == 1
    quart = {q: i for i, q in enumerate(monomials(range(3), 4))}
    omit = {(0, (0, 2)), (0, (0, 1)), (1, (0, 1))}
    columns = []
    for j in range(3):
        for m in monomials(range(3), 2):
            if (j, m) in omit:
                continue
            col = [0] * 15
            for i in range(3):
                col[quart[tuple(sorted(m + (i, i)))]] = f[3 * i + j]
            col[quart[tuple(sorted(m + ((j + 1) % 3, (j + 2) % 3)))]] = 1
            columns.append(col)
    return reduce_rows(columns)[2]


def trim(a):
    while a and not a[-1]:
        a.pop()
    return a


def rem(a, b):
    c = a[:]
    while len(c) >= len(b):
        t = prod(c[-1], I[b[-1]])
        for j in range(1, len(b) + 1):
            c[-j] ^= prod(t, b[-j])
        trim(c)
    return c


def gcd(a, b):
    while b:
        a, b = b, rem(a, b)
    return a


def cycle_lengths(f):
    """Count degree i factors via gcd with T^(32^i)-T."""
    der = trim([f[j] if j % 2 else 0 for j in range(1, len(f))])
    if len(gcd(f, der)) > 1:
        return None
    x = [0, 1]
    hist = []
    for d in range(1, len(f)):
        for _ in range(5):
            y = [0] * (2 * len(x) - 1)
            for j, t in enumerate(x):
                y[2 * j] = M[t][t]
            x = rem(y, f)
        c = x[:] + [0, 0]
        c[1] ^= 1
        c = trim(c)
        size = len(gcd(f, c)) - 1
        n = size - sum(i for i in hist if d % i == 0)
        assert n % d == 0
        hist.extend([d] * (n // d))
    assert sum(hist) == len(f) - 1
    return hist


def process(points):
    z = basis(points)
    if z is None:
        return
    f, g = z
    if not reduce_rows([f[:3], f[3:6], f[6:9]])[2]:
        return
    for p in points:
        if len(reduce_rows([gradient(f, p), gradient(g, p)])[1]) != 2:
            return
    # Interpolate the determinant of 15 columns linear in t.
    table = []
    for t in range(16):
        v = [1]
        for j in range(15):
            v.append(prod(v[-1], t))
        table.append(v + [discr(shift(g, f, t))])
    h = trim([r[-1] for r in reduce_rows(table)[0]])
    if len(h) != 13:
        return
    types = cycle_lengths(h)
    if not types:
        return
    return f, g, h, types


def add(a, b):
    return trim([x ^ y for x, y in zip_longest(a, b, fillvalue=0)])


def tangent(f, g, h):
    """Verify the node coordinates and the tangent test in the quotient by Delta."""

    def mul(a, b):
        c = [0] * (len(a) + len(b))
        for i, x in enumerate(a):
            for j, y in enumerate(b):
                c[i + j] ^= M[x][y]
        return rem(trim(c), h)

    def dot(a, b):
        v = []
        for x, y in zip(a, b):
            v = add(v, mul(x, y))
        return v

    x = [
        [23, 19, 5, 12, 12, 25, 19, 8, 8, 24, 28, 22],
        [8, 25, 15, 19, 26, 19, 23, 25, 28, 11, 5, 27],
        [1],
    ]
    coeff = [trim([b, a]) for a, b in zip(f, g)]
    for j in range(3):
        assert dot(coeff[j:9:3], [mul(xi, xi) for xi in x]) == mul(
            x[(j + 1) % 3], x[(j + 2) % 3]
        )
    ac = mul(dot(coeff[:3], x), dot(coeff[3:6], x))
    trace = []
    for _ in range(20):
        trace = add(trace, ac)
        ac = mul(ac, ac)
    assert trace == [1]


def main():
    points = [
        (a, b, 1)
        for a, b in [
            (18, 27),
            (20, 30),
            (23, 26),
            (3, 28),
            (21, 31),
            (8, 16),
            (15, 18),
            (21, 30),
        ]
    ]
    f, g, h, types = process(points)
    assert f == [2, 13, 6, 4, 13, 8, 18, 24, 1, 0]
    assert g == [24, 7, 22, 9, 30, 8, 25, 19, 0, 1]
    assert h == [22, 22, 14, 10, 31, 3, 12, 14, 29, 12, 0, 0, 10]
    for t in range(32):
        val = 0
        for c in h[::-1]:
            val = M[t][val] ^ c
        assert val == discr(shift(g, f, t))
    assert types == [4, 4, 4]
    tangent(f, g, h)
    print("F =", f)
    print("G =", g)
    print("determinant coefficients (ascending):", h)
    print("Frobenius cycle lengths:", types)
    print("branch cycle lengths:", [2 * i for i in types])
    print("sign:", (-1) ** (12 - len(types)))


if __name__ == "__main__":
    main()
