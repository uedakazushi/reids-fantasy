"""Verify the symmetric quintic matrices and line certificates; feed intervals.cpp."""
from itertools import combinations, permutations, product
from sympy.matrices.normalforms import hermite_normal_form
from pathlib import Path
import sys
from sympy import Matrix, Poly, isprime, ones, prod, symbols

x = a, b, c, d, e = symbols("a b c d e")
cases = Path(__file__).with_name("toric-seeds.txt").read_text().splitlines()


def meridians(A):
    # Lift generators to Z^5 and include the diagonal.
    rows = A.tolist()
    lattice = [[1] * 5]
    for i in range(5):
        if sum(r[i] == 0 for r in rows) >= 2:
            lattice.append([int(k == i) for k in range(5)])
    for i, j in combinations(range(5), 2):
        m = min(r[j] for r in rows if r[i] == 0)
        n = min(r[i] for r in rows if r[j] == 0)
        assert min(m, n) in (0, 1) and (m == 0) == (n == 0)
        if m:
            lattice.append([m if k == i else n if k == j else 0 for k in range(5)])
    return hermite_normal_form(Matrix(lattice).T)


def verify(row):
    s = row.split()
    A = Matrix([list(map(int, t)) for t in s[:5]])
    p, t, *v = map(int, s[5:])
    assert A == A.T and A * ones(5, 1) == 5 * ones(5, 1)
    assert meridians(A) == Matrix.eye(5)
    H = (A - ones(5))[:4, :4]
    assert abs(H.det()) == 1 and isprime(p) and (t**5 - 5**5) % p
    assert len(v) == 12
    L, M = Matrix(3, 2, v[:6]), Matrix(3, 2, v[6:])
    assert any((L-M)[[i, j], :].det() % p for i, j in combinations(range(3), 2))
    F = sum(prod(z**k for z, k in zip(x, r)) for r in A.tolist()) - t * prod(x)
    for U in (L, M):
        line = dict(zip((c, d, e), U * Matrix([a, b])))
        assert Poly(F.subs(line), a, b, modulus=p).is_zero
        columns = [Poly((h * F.diff(y)).subs(line), a, b, modulus=p)
                   for y in (c, d, e) for h in (a, b)]
        jac = Matrix([[g.nth(5-i, i) for g in columns] for i in range(6)])
        assert jac.det() % p
    return H.inv()


def isolation_tests(support):
    # Return (singular coordinate lines, planes with a missing normal derivative).
    lines, planes = [], []
    for i, j in combinations(range(5), 2):
        if max(m[i] + m[j] for m in support) < 4:
            lines.append((i, j))
        for h, k in ((i, j), (j, i)):
            if not any(m[h] == 0 and m[k] <= 1 for m in support):
                planes.append((h, k))
    return lines, planes


def check_ninth(B):
    # Pairings of exponents shifted by (1,...,1) in the first four slots.
    forms = [m for m in product(range(6), repeat=5) if sum(m) == 5]
    assert len(forms) == 126
    def pairing(u, v):
        return sum((u[i]-1)*int(B[i,j])*(v[j]-1)
                   for i in range(4) for j in range(4))
    ad = [u for u in forms if u[0]+u[3] >= 4]
    ce = [v for v in forms if v[2]+v[4] >= 4]
    a4c, a4e = (4,0,1,0,0), (4,0,0,0,1)
    assert len(ad) == len(ce) == 21
    assert max(pairing(u, v) for u in ad if u not in (a4c,a4e) for v in ce) == -2
    for u, j in [(a4c,3),(a4e,4)]:
        assert max(pairing(u,v) for v in forms if v[1] == 0 and v[j] <= 1) == -2


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Do not disable assertions.")
    seen = set()
    for i, row in enumerate(cases, 1):
        # Ignore permutations of monomials and homogeneous coordinates.
        key = min(tuple(sorted("".join(r[k] for k in perm) for r in row.split()[:5]))
                  for perm in permutations(range(5)))
        assert key not in seen
        seen.add(key)
        B = verify(row)
        support = [tuple(map(int, m)) for m in row.split()[:5]] + [(1,)*5]
        lines, planes = isolation_tests(support)
        assert bool(lines) == (i not in (4,24))
        if not lines:
            assert planes == ([(2,4)] if i == 24 else [])
        if i == 9:
            check_ninth(B)
        print(i, *B, flush=True)  # integer 4 by 4 inverse, row major
    print(f"{len(cases)} intervals verified", file=sys.stderr)
