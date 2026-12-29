"""Exact checks for papers/quotient-nodes.tex.

Only the standard library is needed. The link sums use the integer transform
of cotangent squared. The two cyclic searches solve the rank-one norm condition in
different orders. No list of candidate group orders is used as input.
"""
from fractions import Fraction
from functools import lru_cache
from itertools import product
from math import gcd, isqrt


K = 245
R = 26
W = 52
Q = Fraction(K * 106405 - 4952 ** 2, K)
XI2 = 3 * Q - 31 * R + 45
assert Q == Fraction(1546921, 245) and XI2 == Fraction(4454318, 245)


@lru_cache(None)
def cyclic(n):
    """Return ((2 xi, mu, residue, weight),...) identifying only a with its inverse."""
    if n == 1:
        return ((Fraction(14), Fraction(0), 0, 0),)
    c = [n * n + 2 - 6 * j * (n - j) - 3 * n * (j == 0) for j in range(n)]
    # Transform for three times cosecant squared, with zero at 0 in the original.
    b = [v + 3 * n * (j == 0) - 3 for j, v in enumerate(c)]
    assert sum(c) == sum(b) == 0
    rows = []
    for a in range(1, n):
        if gcd(a, n) != 1 or pow(a, -1, n) < a:
            continue
        sig = Fraction(sum(c[j] * c[j*a % n] for j in range(n)), 9*n*n)
        diri = Fraction(sum(b[j] * b[j*a % n] for j in range(n)), 144*n*n)
        assert sig >= 0 and diri > 0
        nu = Fraction(1, n) + 3 * sig - 48 * diri
        assert nu == 3 - 2*n
        xi2 = Fraction(14, n) + 45 * sig
        mu = 28 * diri + sig / 8
        assert xi2 == 14 * nu + 24 * mu
        if a == 1:
            assert xi2 == n**3 - 20*n + 45 - Fraction(12, n)
        residue = (a + pow(a, -1, n)) % n
        rows.append((xi2, mu % 28, residue, a))
    # Both signs are available. Duplicates with the same triple are harmless.
    triples = {r[:3] for r in rows}
    assert all((x, y, -r % n) in triples for x, y, r in triples)
    return tuple(rows)


@lru_cache(None)
def options(n):
    return tuple(sorted({(x, r) for x, _, r, _ in cyclic(n)}))


def single_point():
    possible = set()
    for m in range(1, isqrt(K)+1):
        if K % (m*m):
            continue
        n = K // (m*m)
        for _, mu, r, _ in cyclic(n):
            for j in range(m):
                w = (m * (r + j*n)) % K
                possible.add((min(w, (-w) % K), mu))
    assert len(possible) == 49
    signed = {w for w, _ in possible}
    assert len(signed) == 35 and W not in signed
    assert len(signed | {-w % K for w in signed}) == 69
    print("one point: order and Chern conditions allow 35 sign orbits")
    print("           adding mu leaves at most 49 types out of 3444")
    for d in (1, 2, 4, 7, 14, 28):
        data = {(w, (mu + j * Fraction(28, d)) % 28)
                for w, mu in possible for j in range(d)}
        print("gcd(degree, 28) =", d, "upper bound", len(data))
    return possible


def norm_search():
    """Use J^2 = K n u q and solve for both coefficients."""
    counters = [0] * 5
    squares, integral, passed = set(), set(), set()
    for m in range(1, isqrt(K)+1):
        for t in range(1, m+1):
            if W % gcd(t, m):
                continue
            for n in range(1, K // (m*m)+1):
                u, rem = divmod(K-n*m*m, t*t)
                if rem or u <= 0 or (m == t and n < u) or (n + u - R) % 6:
                    continue
                assert n % 2 and u % 2
                counters[0] += 1
                for (x, r), (y, s) in product(options(n), options(u)):
                    if (m*r + t*s - W) % gcd(n*m, u*t):
                        continue
                    counters[1] += 1
                    q = (XI2 + 45 - x - y)/3
                    if q < 0:
                        continue
                    counters[2] += 1
                    square = K*n*u*q
                    k = isqrt(int(square))
                    if k*k != square:
                        continue
                    counters[3] += 1
                    squares.add((m, n, t, u, k))
                    for j in sorted({k, -k}):
                        a, i = divmod(n*m*W + t*j, K)
                        b, l = divmod(u*t*W - m*j, K)
                        if i or l:
                            continue
                        counters[4] += 1
                        assert m*a + t*b == W
                        assert Fraction(a*a, n) + Fraction(b*b, u) == q + Fraction(W*W, K)
                        integral.add((m, n, t, u, a, b, r, s))
                        if a % n == r and b % u == s:
                            passed.add((m, n, t, u, a, b))
    return counters, squares, integral, passed


def direct_search():
    """Enumerate points by width, then solve the unprojected norm equation.

    This does not use the candidate pairs, the order-sum congruence modulo 3,
    or the square and divisibility filters of norm_search. Only odd orders
    are needed by the parity theorem. All signs of the local traces occur.
    """
    by_width = [[] for _ in range(K)]
    for n in range(1, K, 2):
        for m in range(1, isqrt((K-1)//n)+1):
            by_width[n*m*m].append((m, n))
    total = (XI2 + 45)/3 + Fraction(W*W, K)
    answers = set()
    for w in range(1, (K+1)//2):
        for (m, n), (t, u) in product(by_width[w], by_width[K-w]):
            left = {}
            for unit, other, weight, side in (
                (m, n, t, 0), (t, u, m, 1)
            ):
                for h, _, residue, _ in cyclic(other):
                    if h/3 > total:
                        continue
                    bound = isqrt(int((total-h/3)*other))
                    start = -bound + (residue+bound) % other
                    for a in range(start, bound+1, other):
                        if (W - unit*a) % weight:
                            continue
                        term = h/3 + Fraction(a*a, other)
                        if side == 0:
                            left[unit*a, term] = a
                        elif (W-unit*a, total-term) in left:
                            b = left[W-unit*a, total-term]
                            answers.add((m, n, t, u, b, a))
    return answers



@lru_cache(None)
def jordan(d):
    """Number of generator pairs of a cyclic group."""
    return d*d - sum(jordan(i) for i in range(1, d) if d % i == 0)


@lru_cache(None)
def phi(d):
    return sum(gcd(i, d) == 1 for i in range(d))


@lru_cache(None)
def primitive_sum(d, a):
    """Sum of cot^2 cot^2 over the generators of one cyclic subgroup."""
    if d == 1:
        return Fraction(0)
    j = min(a, pow(a, -1, d))
    xi2 = next(x for x, _, _, b in cyclic(d) if b == j)
    return (xi2*d - 14)/45 - sum(primitive_sum(i, a % i)
                                 for i in range(1, d) if d % i == 0)


def rotation_group(name, left, b, k):
    """Both lifts of each pair in the fibre product over C_k."""
    angles = []
    for (r, label), j in product(left, range(b)):
        if label % k != j % k:
            continue
        s = Fraction(j, b)
        for e in (0, 1):
            v, w = ((r + s + e)/2) % 1, ((r - s + e)/2) % 1
            if not v and not w:
                continue
            if v.denominator != w.denominator:
                return None  # some nontrivial power has a fixed vector
            d = v.denominator
            a = w.numerator * pow(v.numerator, -1, d) % d
            angles.append((d, a))
    n = 2*len(left)*b//k
    assert len(angles) == n-1
    sig = sum(primitive_sum(d, a)/phi(d) for d, a in angles) / n
    classes = (1 + sum(Fraction(jordan(d), phi(d)) for d, _ in angles)) / n
    assert classes.denominator == 1
    return n, int(classes), Fraction(14, n) + 45*sig, name


def noncyclic_groups(limit):
    """Rotation data for noncyclic free actions of order <= limit."""
    for ell in range(2, limit//4+1):
        left = [(Fraction(j, ell), 0) for j in range(ell)]
        left += [(Fraction(1, 2), 1)]*ell
        for k in (1, 2):
            for b in range(k, limit*k//(4*ell)+1, k):
                data = rotation_group(('D', ell, b, k), left, b, k)
                if data:
                    yield data
    for typ, order in [('T', 12), ('O', 24), ('I', 60)]:
        left = [(Fraction(0), 0)]
        left += [(Fraction(1, 2), 0)] * {'T': 3, 'O': 9, 'I': 15}[typ]
        left += [(Fraction(1, 3), 1), (Fraction(1, 3), 2)]*(10 if typ == 'I' else 4)
        if typ == 'O':
            left += [(Fraction(1, 4), 0)]*6
        if typ == 'I':
            left += [(Fraction(1, 5), 0), (Fraction(2, 5), 0)]*12
        assert len(left) == order
        for k in ((1, 3) if typ == 'T' else (1,)):
            for b in range(k, limit*k//(2*order)+1, k):
                data = rotation_group((typ, b, k), left, b, k)
                if data:
                    yield data


def noncyclic_search():
    """Relax the local residue condition at the noncyclic point entirely."""
    groups = list(noncyclic_groups(K-1))
    counters = [0] * 4
    squares = set()
    for n, classes, x, name in groups:
        for m in range(1, isqrt(K//n)+1):
            for t in range(1, isqrt(K)+1, 2):
                u, rem = divmod(K-n*m*m, t*t)
                if rem or (classes+u-R) % 6 or W % gcd(m, t):
                    continue
                counters[0] += 1
                for y, s in options(u):
                    q = (XI2 + 45 - x - y)/3
                    if q < 0:
                        continue
                    counters[1] += 1
                    h = q*K*n*u
                    index = isqrt(int(h))
                    if index*index != h:
                        continue
                    counters[2] += 1
                    squares.add((m, n, t, u, index, name))
                    for j in {index, -index}:
                        a, i = divmod(n*m*W + t*j, K)
                        b, l = divmod(u*t*W - m*j, K)
                        if i == l == 0 and b % u == s:
                            counters[3] += 1
    assert squares == {(1, 24, 1, 221, 49418, ('D', 2, 3, 1))}
    assert counters[-1] == 0
    print("noncyclic rotation data", len(groups))
    print("noncyclic and cyclic: consecutive counts", counters)
    print("noncyclic square", sorted(squares))


def triple():
    """Arithmetic witness only. No geometric filling is inferred."""
    rows = [(1, 1, 0, -64), (1, 16, 5, 130), (2, 57, 10, -7)]
    assert sum(n*m*m for m, n, _, _ in rows) == K
    assert sum(m*a for m, _, _, a in rows) == W
    assert (sum(n for _, n, _, _ in rows)-R) % 24 == 0
    q = sum(Fraction(a*a, n) for _, n, _, a in rows) - Fraction(W*W, K)
    assert q == Fraction(287236193, 55860)
    xi2, mu = 3*q - 90, (q-2)/8
    for m, n, l, a in rows:
        x, y, r, _ = next(data for data in cyclic(n) if data[3] == l)
        assert a % n == r
        xi2 += x
        mu += y
    assert xi2 == XI2 and mu-(Q-25)/8 == -112
    print("three-point numerical data pass nu, xi, mu and all residues")


def main():
    single_point()
    counters, squares, integral, passed = norm_search()
    print("two points: consecutive counts", counters)
    print("models passing the square check", sorted(squares))
    print("integral models with local residue targets", sorted(integral))
    assert squares == {(2, 23, 1, 153, 40777), (2, 39, 1, 89, 22039),
                       (2, 57, 1, 17, 24793)}
    assert {(row[:6]) for row in integral} == {(2, 57, 1, 17, -77, 206)}
    assert not passed
    assert not direct_search()
    print("both cyclic searches: no solution")
    noncyclic_search()
    triple()


if __name__ == "__main__":
    main()
