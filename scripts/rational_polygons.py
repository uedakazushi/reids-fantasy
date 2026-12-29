"""Certificates for rational-polygons.tex.  Python 3, no external modules.

Products controlling the two recurrences are checked over Z[zeta].
For nonvanishing we use the map zeta -> 1401 in F_4001.  The Fourier
transform uses all 125 nodes, and its interpolation is checked at every node.
"""
from itertools import combinations, permutations, product
from math import isqrt, prod


# Vectors with two nonzero entries, normalized at the lower index.
POLYGON = [(1, 3, 2), (0, 2, 0), (1, 4, 4), (0, 2, 3), (1, 3, 1), (0, 4, 1)]
BASE = [[(0, 1, k), (2, 3, k)] for k in range(2)]
I = [47, 48, 3, 74, 28, 46, 55, 60, 105, 49, 75, 29,
     50, 21, 35, 88, 94, 112, 104, 101, 65, 124, 91, 93]
M = [-2, -2, 2, 2, 4, -5, 3, 2, 2, -3, -4, 4, -4, -1, -1, -4, 5, -6, -2, -1, 1, -1, 5, 1]
PRIME, ROOT = 4001, 1401
assert all(PRIME % i for i in range(2, isqrt(PRIME)+1))
assert ROOT != 1 and pow(ROOT, 5, PRIME) == 1


class Cyclo(tuple):
    """Use five coefficients modulo X^5-1, then subtract the last one."""
    def __new__(cls, v):
        if isinstance(v, int):
            v = (v, 0, 0, 0, 0)
        return super().__new__(cls, (x-v[4] for x in v))

    def __neg__(self):
        return Cyclo([-x for x in self])

    def __add__(self, b):
        return Cyclo([x+y for x, y in zip(self, Cyclo(b))])

    __radd__ = __add__

    def __sub__(self, b):
        return self + (-b)

    def __mul__(self, b):
        w = Cyclo(b)
        return Cyclo([sum(x*w[k-i] for i, x in enumerate(self)) for k in range(5)])

    __rmul__ = __mul__

    def reduce(self):
        return sum(a*ROOT**i for i, a in enumerate(self)) % PRIME


def z(n):
    return Cyclo([int(j == n % 5) for j in range(5)])


def parity(v):
    if len(set(v)) < len(v):
        return 0
    return (-1)**sum(a > b for a, b in combinations(v, 2))


def det(rows):
    return sum(parity(p)*prod(row[j] for row, j in zip(rows, p))
               for p in permutations(range(len(rows))))


def vector(u):
    i, j, h = u
    r = [Cyclo(0)]*5
    r[i], r[j] = z(0), -z(h)
    return r


def involution(u):
    i, j, h = u
    a = [1, 0, 3, 2, 4]
    b = [3, 2, 3, 2, 0]
    i, j, h = a[i], a[j], h + b[j] - b[i]
    return (i, j, h % 5) if i < j else (j, i, -h % 5)


def separated(e, f):
    rows = [[a.reduce() for a in vector(v)] for v in e+f]
    return any(det([[r[i] for i in cols] for r in rows]) % PRIME
               for cols in combinations(range(5), 4))


def check_edges(c):
    assert len(set(c)) == len(c)
    edges = [[v, c[(i+1) % len(c)]] for i, v in enumerate(c)]
    for v, w in edges:
        assert not set(v[:2]) & set(w[:2])
    for e, f in combinations(edges, 2):
        if not set(e) & set(f):
            assert separated(e, f)
    assert all(separated(e, f) for e in edges for f in BASE)
    return edges


def transfer(u, v, w):
    """Pole in direction u at v, normal value at w for the line vw."""
    i, j, a = v
    k, l, b = w
    m = 10-i-j-k-l
    r = vector(u)
    out = [Cyclo(0)]*5
    out[j] = z(2*a+b)*r[m]
    out[m] = z(-a-2*b)*(r[l]+z(b)*r[k])
    return out


def frame(j):
    return [POLYGON[i % 6] for i in range(j-2, j+3)]


def project(u, v, w, d):
    ix = [i for i in range(5) if i not in v[:2]]
    return det([[r[i] for i in ix] for r in (vector(u), vector(w), d)])


def matrix():
    left, right = [], []
    for j in range(6):
        t, u, v, w, x = frame(j)
        left.append(project(u, v, w, transfer(t, u, v)))
        right.append(-project(u, v, w, transfer(x, w, v)))
    assert all(v.reduce() for v in left+right)
    lam = 1 + z(2)
    assert -prod(left[1::2]) == lam*prod(right[1::2])
    assert -prod(right[::2]) == lam*prod(left[::2])
    return [a.reduce() for a in left], [b.reduce() for b in right]


def node(i):
    a, b, c = i//25, i//5 % 5, i % 5
    return a, b, c, (-a-b-c) % 5, 0


def shift(p, a):
    return tuple((x+y) % 5 for x, y in zip(p, a))


nodes = [node(i) for i in range(125)]
base = {shift(node(i), (3, 2, 3, 2, 0)): m for i, m in zip(I, M)}
assert len(base) == 24 and 2+sum(m*m for m in M) == 245


def move(p, a, b, c):
    x, y, u, v, _ = p
    if c:
        x, y, u, v = y+2, x+3, v+2, u+3
    if b:
        x, y, u, v = u, v, x, y
    return (x+a) % 5, (y+a) % 5, (u-a) % 5, (v-a) % 5, 0


def degree(p, k):
    r, s = (p[0]-p[1]-k) % 5, (p[2]-p[3]-k) % 5
    if r*s == 0:
        return 2*int(r == s)
    return int((r*r+s*s) % 5 == 0)


def interpolate(a, b, c):
    moved = {move(p, a, b, c): (-1)**c*m for p, m in base.items()}
    for q in nodes:
        assert sum(parity(shift(p, q))*m for p, m in moved.items()) == degree(q, 0)-degree(q, 1)
    w = [moved.get(p, 0) - base.get(p, 0) for p in nodes]
    # Characters of the diagonal group.  Use the last monomial in lexicographic order.
    exps = {tuple((i-m[3]) % 5 for i in m[:3]): m
            for m in product(range(6), repeat=5) if sum(m) == 5}
    assert len(exps) == 101

    def character(m, p, sign=1):
        return pow(ROOT, sign*sum(i*j for i, j in zip(m, p)) % 5, PRIME)

    poly = {m: sum(v*character(m, p, -1) for v, p in zip(w, nodes))*pow(125, -1, PRIME) % PRIME
            for m in exps.values()}
    assert all((sum(f*character(m, p) for m, f in poly.items())-v) % PRIME == 0
               for p, v in zip(nodes, w))
    return poly


def motion(v, w, poly):
    """Normal value at the first endpoint of vw under F + t*G."""
    i, j, a = v
    k, l, b = w
    m = 10-i-j-k-l
    g = [0]*6
    for d, f in poly.items():
        if not d[m]:
            g[d[k]+d[l]] += f*(-ROOT**a)**d[j]*(-ROOT**b)**d[l]
    out = [0]*5
    out[l] = -g[4]*ROOT**b % PRIME
    out[m] = g[2]*pow(ROOT, (-a-b) % 5, PRIME) % PRIME
    return out


def solve(left, right, poly):
    rhs = []
    for j in range(6):
        _, u, v, w, _ = frame(j)
        diff = [y-x for y, x in zip(motion(v, w, poly), motion(v, u, poly))]
        rhs.append(project(u, v, w, list(map(Cyclo, diff))).reduce())
    A = [[left[i] if j == (i-1) % 6 else right[i] if j == (i+1) % 6 else 0
          for j in range(6)] for i in range(6)]
    denom = pow(det(A), -1, PRIME)
    s = [det([r[:j]+[h]+r[j+1:] for r, h in zip(A, rhs)])*denom % PRIME for j in range(6)]
    assert all((sum(a*b for a, b in zip(row, s))-f) % PRIME == 0 for row, f in zip(A, rhs))
    return s


def check_pairing(left, right, periodic):
    """Make the rows symmetric and check the two endpoint terms of (4.1)."""
    scale = [1]
    for j in range(6):
        scale.append(scale[-1]*right[j]*pow(left[(j+1) % 6], -1, PRIME) % PRIME)
    assert scale.pop() == 1
    a = [u*v % PRIME for u, v in zip(scale, right)]
    r = periodic
    f = [(a[j-1]*r[j-1]+a[j]*r[(j+1) % 6]) % PRIME for j in range(6)]
    values = []
    for n in range(17):
        h = 5 + 6*n
        s = [0]*(h+1)
        for j in range(1, h, 2):
            s[j+1] = (f[j % 6]-a[(j-1) % 6]*s[j-1])*pow(a[j % 6], -1, PRIME) % PRIME
        for j in range(h-1, 0, -2):
            s[j-1] = (f[j % 6]-a[j % 6]*s[j+1])*pow(a[(j-1) % 6], -1, PRIME) % PRIME
        pairing = sum(f[j % 6]*s[j] for j in range(1, h))
        linear = sum(f[j % 6]*r[j % 6] for j in range(1, h))
        linear += a[0]*r[0]*r[1]+a[4]*r[5]*r[4]
        values.append((pairing-linear) % PRIME)
    assert values[0] == -2*a[4]*r[0]*r[5]*a[0]*a[2]*pow(a[1]*a[3], -1, PRIME) % PRIME
    assert values[0] and all(x*(1+ROOT**2) % PRIME == y for x, y in zip(values, values[1:]))
    print('Pairing minus linear part, lengths 5 through 101:', *values)


def check_sphere():
    """§8. Cyclic ramification and all signed differences on ten positions."""
    from math import gcd
    from functools import reduce

    # h divides 9 or 8. Test invariance of the eigenvalue multiset, with
    # either common sign, by the Galois group on the 2h-th roots.
    allowed = []
    for h in range(1, 10):
        if 9 % h and 8 % h:
            continue
        units = [u for u in range(1, 2*h) if gcd(u, 2*h) == 1]
        results = []
        for shift in (0, h):
            eigen = sorted((i+shift) % (2*h) for i in (-4, -2, 2, 4))
            results.append(all(sorted(i*u % (2*h) for i in eigen) == eigen
                               for u in units))
        assert results[0] == results[1]
        if results[0]:
            allowed.append(h)
    assert allowed == [1, 2, 3, 4]
    print("Sphere. Possible degrees from eigenvalues:", allowed)

    def direction(v):
        divisor = reduce(gcd, v)
        assert divisor
        if next(x for x in v if x) < 0:
            divisor = -divisor
        return tuple(x//divisor for x in v)

    def powers(step, end):
        t = Cyclo(1)
        for _ in range(step):
            t *= 1+z(2)
        values = [Cyclo(1)]
        for _ in range(end):
            values.append(values[-1]*t)
        return values

    for step in (3, 12):
        v = powers(step, 9)
        lines = {}
        for mask in product((-1, 0, 1), repeat=10):
            if not any(mask):
                continue
            supp = [j for j, x in enumerate(mask) if x]
            vector = tuple(sum(mask[j]*v[j][k] for j in supp) for k in range(4))
            key = direction(vector)
            ends = (supp[0]+supp[-1], supp[0] % 5)
            assert lines.setdefault(key, ends) == ends
        print("Digit step", step, "signed differences", 3**10-1,
              "rational directions", len(lines))
    # Check directly that the finite construction gives no three collinear.
    prime = 7
    positions = [2*prime*j + j*j % prime for j in range(prime)]
    assert len({x+y for x in positions for y in positions}) == prime*(prime+1)//2
    v = powers(12, max(positions))
    points = [tuple(sum(v[i][k] for i, use in zip(positions, mask) if use)
                    for k in range(4)) for mask in product((0, 1), repeat=prime)]
    assert len(set(points)) == 2**prime
    for p in points:
        lines = {direction(tuple(x-y for x, y in zip(q, p))) for q in points if q != p}
        assert len(lines) == len(points)-1
    print("No three collinear among", len(points), "patterns at", positions)

    # (8.1): simultaneous congruences and uniqueness of every pair sum.
    m, prime = 100, 101
    positions = [10*prime*(2*prime*j + j*j % prime)+j for j in range(m)]
    assert all(v % 5 == j % 5 for j, v in enumerate(positions))
    assert all(x < y for x, y in zip(positions, positions[1:]))
    assert len({x+y for x in positions for y in positions}) == m*(m+1)//2
    # Nonuniform cusp. A normal cusp exists unless s<=2, so k<=6.
    for s in (10, 11):
        counts = []
        for k, M, delta, gamma in product(range(1, 7), range(1, 7), range(2), range(2)):
            if k == 1 and gamma:
                continue
            if 2*k*M+delta+2*gamma-1 == s:
                counts.append(k*M+gamma)
        assert max(counts) == (s+1)//2
        assert max(counts)+(s == 10) <= 6
    print("100 blocks: pair sums", m*(m+1)//2,
          "eleven-end bound", 6*2**((m+4)//5+2))


def main():
    first = check_edges(POLYGON)
    second = check_edges(list(map(involution, POLYGON)))
    assert all(separated(e, f) for e in first for f in second)
    left, right = matrix()
    print('Both multipliers: 1 + zeta^2; reduced rows:', left, right)
    all_s = []
    for a, b, c in product(range(5), range(2), range(2)):
        s = solve(left, right, interpolate(a, b, c))
        print(4*a+2*b+c, *s)
        all_s.append(s)
    assert all(len(set(row)) == 20 for row in zip(*all_s))
    print('Each of the six columns takes 20 distinct values.')
    check_pairing(left, right, all_s[1])
    check_sphere()


if __name__ == '__main__':
    main()
