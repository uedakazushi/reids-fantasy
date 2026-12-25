"""Exact one-line-pair insertion in the regular cubic, and the 729 test."""
from itertools import permutations, product

import numpy as np
from sympy import Matrix
from firstjet import J, N, d, m, h, R, k, P
from yukawa import char, mon, fourier, mul, test_rows

# Z[z]/Phi_5, kept as vectors of length 5 with last entry zero.
def red(v):
    v = np.array(v, dtype=np.int64)
    return v-v[-1]


def plus(a, b):
    return tuple(x+y for x, y in zip(a, b))


def step(a, i, shift=1):
    return tuple(x+shift-5*(j == i) for j, x in enumerate(a))


def invariant(a):
    return (a[0]+a[1]-a[2]-a[3]) % 5 == 0


def norm(a):
    return sum((x-1)**2 for x in a)


def boundary(j):
    # 125 K on the balanced degree-six restriction, with the sign from x1,x3.
    return 5*(-1)**(j%2)*red([1, 0, 2, 2, 0]-np.roll([1, 0, 2, 2, 0], j+2))


def K(a, i):
    if i == 4 and a[4] == 4 and a[0]+a[1] == 3:
        return boundary(a[1]+a[3])
    return np.zeros(5, dtype=np.int64)


def residue(a, u25):
    total = [0]*5
    for x, p in zip(u25, P):
        total[sum(i*j for i, j in zip(a, p)) % 5] += int(x)
    v = red(total)
    assert (v % 25 == 0).all()
    return v//25  # 125 U


def cycle(a):
    start = tuple(x+2 for x in a)
    for order in permutations(range(5)):
        e = start
        terms = []
        for i in order:
            if e[i] < 4+(i == 4):
                break
            if e[i] > 4:
                terms.append((e[i]-4, step(e, i, 0)))
            e = step(e, i)
        else:
            assert e == start and sum(n for n, _ in terms) == 5
            yield terms


def regular():
    u25 = -25*N.T*(N*N.T).inv()*d
    assert all(x.is_Integer for x in u25)
    ds = [a for a in product(range(11), repeat=5) if sum(a) == 10 and invariant(a)]
    vals, U = {}, {}
    for a in ds:
        c = char(a)
        if c not in U:
            U[c] = residue(a, u25)
        v = U[c]
        if c not in mon:
            assert sorted(a) == list(range(5))
            assert (K(a, 4) == 5*v).all() if a[4] == 4 else not K(a, 4).any()
            vals[a] = (a[4]-2)*v
        else:
            assert not v.any()
    checks = 0
    for c, g in mon.items():
        if not invariant(g):
            continue
        subset = [a for a in ds if char(a) == c]
        edges = [(a, step(a, i), K(a, i))
                 for a in subset for i, x in enumerate(a) if x >= 4]
        root = tuple(x+1 for x in g)
        vals[root] = np.zeros(5, dtype=np.int64)
        for _ in subset:
            for a, b, v in edges:
                if a in vals:
                    vals[b] = vals[a]-v
                elif b in vals:
                    vals[a] = vals[b]+v
        assert all(a in vals for a in subset)
        if any(c):
            loops = list(cycle(g))
            assert loops
            correction = sum(n*vals[a] for n, a in loops[0])
            assert (correction % 5 == 0).all()
            for a in subset:
                vals[a] -= correction//5
            for loop in loops:
                assert not sum(n*vals[a] for n, a in loop).any()
            checks += len(loops)
    for a in ds:
        for i, x in enumerate(a):
            if x >= 4:
                assert (vals[a]-vals[step(a, i)]+U[char(a)] == K(a, i)).all()
    print("Degree-ten monomials, degree-fifteen loops:", len(ds), checks)
    return vals, U


def mixed():
    vals, U = regular()
    res = {}
    for a in mon.values():
        for b in mon.values():
            g = plus(a, b)
            if not invariant(g):
                continue
            v = vals[g].copy()
            if g[4] == 0 and g[0]+g[1] == 5 and b[0]+b[1] in (2, 3):
                v += boundary(g[1]+g[3]-2)
            res[a, b] = 10*v+(norm(a)+norm(b)-15)*U[char(g)]
    assert all((v == res[b, a]).all() for (a, b), v in res.items())
    def swap(a):
        return a[1], a[0], a[3], a[2], a[4]

    # The involution acts by -1 on u and swaps the two coordinates in each pair.
    for (a, b), v in res.items():
        shift = sum(x*y for x, y in zip(plus(a, b), (2, 3, 2, 3, 0)))
        assert not (v+red(np.roll(res[swap(a), swap(b)], shift))).any()
    print("Ordered pairs, nonzero:", len(res), sum(bool(v.any()) for v in res.values()))
    return res  # 10 * 125 T*(u,a,b)


def theta(table):
    fm = fourier(m[:125, :])
    z = [0]*5
    for (a, b), v in table.items():
        for j, x in enumerate(mul(mul(fm[a], fm[b]), list(map(int, v)))):
            z[j] -= x
    return [x-z[-1] for x in z[:4]]


def average_rank(q, known):
    from logarithms import integral_rows
    from schoen import invol, key
    from firstjet import proj
    orbits = set()
    for i in range(125):
        orbit = set()
        for j in (i, invol(i)):
            a, b, c, d0, _ = P[j]
            for p in ((a, b, c, d0), (c, d0, a, b)):
                for r in range(5):
                    orbit.add(key([(v+(1 if k < 2 else -1)*r) % 5 for k, v in enumerate(p)]))
        orbits.add(tuple(sorted(orbit)))
    assert sum(map(len, orbits)) == 125
    A = Matrix([[int(i in orbit) for i in range(125)] for orbit in sorted(orbits)])
    T = A*(h*q[:125, :]+2*m[:125, :]*q[125, :])
    G = integral_rows().col_join(T)
    ranks = tuple(len(Z.rref()[1]) for Z in (A*proj, G, G.col_join(known)))
    assert ranks == (7, 23, 27)
    print("Invariant directions, restricted ranks:", ranks)


def coefficient_rows():
    # Fourier pairing with R automatically projects the exceptional components.
    fm = fourier(m[:125, :])
    table = mixed()
    v = theta(table)
    assert v == [28168750, 76275000, -148150000, 51175000]
    print("theta, residues:", v, [x % 27 for x in v], [x % 3 for x in v])
    weights = {a: [0]*5 for a in mon.values()}
    for (a, b), w in table.items():
        for j, z in enumerate(mul(fm[b], list(map(int, w)))):
            weights[a][j] -= z
    W = Matrix.zeros(4, 125)
    for i, p in enumerate(P):
        poly = [0]*5
        for a, wt in weights.items():
            shift = -sum(x*y for x, y in zip(a, p)) % 5
            for j, z in enumerate(wt):
                poly[(shift+j) % 5] += z
        for j in range(4):
            W[j, i] = poly[j]-poly[4]
    assert W*m[:125, :] == Matrix(v)
    B = test_rows(overlap=True)
    q = R/k
    # Valid modulo gcd(729, 27*t) on ker H. The row t is the line coefficient.
    C = (B+2*h*W)*q[:125, :]+Matrix(v)*q[125, :]
    average_rank(q, C)
    return C.applyfunc(lambda x: int(x.p)*pow(int(x.q), -1, 729) % 729)


if __name__ == "__main__":
    C = coefficient_rows()
    from overlap import samples
    targets = ([713,258,528,617], [5,9,4,23], [196,548,285,693])
    assert len(samples) == len(targets)
    for seq, modulus, expected in zip(samples, (729, 27, 729), targets):
        x = Matrix([int(j in seq)-int(-j in seq) for j in J])
        assert list(C*x % modulus) == expected
        print("Full test:", modulus, expected)
