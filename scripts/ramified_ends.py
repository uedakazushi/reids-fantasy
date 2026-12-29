"""Intersection, mapping-torus and disjointness checks for ramified-ends.tex.

Run with Python 3 and SymPy from any directory.  Only exact arithmetic is used.
"""
from ast import literal_eval
from collections import Counter
from itertools import product
from pathlib import Path

from sympy import Matrix, eye, zeros
from elliptic import B, L1, Q, exceptional, hyperplane, on_quadric
from mapping_tori import get_data, J, K, T
from rational_polygons import POLYGON, PRIME, ROOT, move, node


def section(m):
    """The two rulings and the pullback of the relative surface (§4)."""
    assert node(47) == (1, 4, 2, 3, 0)
    assert tuple(2*i % 5 for i in node(47)) == node(69)
    assert tuple(3*i % 5 for i in node(47)) == node(86)
    assert Q[47, 0] == 1
    h1, h2 = (hyperplane+Q[:, 0])/2, (hyperplane-Q[:, 0])/2
    assert all(x.is_Integer for x in h1.col_join(h2))
    mult = Matrix([2, 3, 2, 3, 3, 3, 3, 2])
    j = 4*h1+7*h2-exceptional*mult
    u = Matrix([-11, 0]).col_join(Q[B, T].inv()*(11*L1-j)[B, :])
    assert 11*L1-Q[:, T]*u[2:, :] == j
    assert list(u) == [-11, 0, -12, -13, 7, 7, 30, -24, 16, 4, 10, -15, -25, 21,
                       -19, -7, -10, -29, 31, -26, -13, -11, 6, -9, 23, 8]
    e = zeros(26, 1)
    e[2+T.index(47)] = 1
    assert Q[0, 47] == 1 and m.dot(e) == -2
    f = 3*u-2*e
    assert m.dot(u) == 1329 and m.dot(f) == 3991
    assert m.dot(f) % K == 71
    return f


def count(m, v, z, f):
    """All seventeen-bit choices, first by differences, then by direct norms."""
    P = K*eye(26)-m*m.T
    assert P*P == K*P
    gram = [[int(c) for c in row] for row in (z.T*P*z).tolist()]
    t, vlin, flin = [list(map(int, a.T*z)) for a in (m, P*v, P*f)]
    rows = [(0, 0, 0)]
    for i in range(z.cols):
        cross = [0]
        for j in range(i):
            cross.extend([c+gram[i][j] for c in cross])
        rows += [(w+t[i], q+vlin[i]+gram[i][i]+2*c, l+flin[i])
                 for (w, q, l), c in zip(rows, cross, strict=True)]
    period = 56*K
    assert len(rows) == 1 << 17
    tables = [Counter((w % K, (3*q+2*r*l) % period) for w, q, l in rows)
              for r in (0, 1)]
    # Traverse a Gray code.  Recompute every norm on the 26-dimensional lattice.
    mm, vv, ff = (list(map(int, a)) for a in (m, v, f))
    zz = [[int(c) for c in row] for row in z.T.tolist()]
    current = [0]*26
    for i in range(len(rows)):
        mask = i ^ (i >> 1)
        if i:
            j = (i & -i).bit_length()-1
            sign = 1 if (mask >> j) & 1 else -1
            current = [x+sign*y for x, y in zip(current, zz[j])]
        w = sum(x*y for x, y in zip(current, mm))
        q = K*sum(x*(x+y) for x, y in zip(current, vv))-w*(4952+w)
        l = K*sum(x*y for x, y in zip(current, ff))-w*3991
        assert rows[mask] == (w, q, l), (i, mask, rows[mask], (w, q, l))
    for r, tab in enumerate(tables):
        assert len(tab) == K*28 and Counter(k[0] for k in tab) == {i: 28 for i in range(K)}
        bounds = min(tab.values()), max(tab.values())
        assert bounds == [(4, 43), (5, 43)][r]
        print('eta', r, 'oriented pairs', len(tab), 'multiplicities', bounds)
    for lift in (71+h*K for h in range(3)):
        if lift % 3 == 0:
            continue
        seen = set()
        for j, size in [(0, 123), (1, 245)]:
            ws = {(3*(4952+2*w)+2*j*lift) % (3*K) for w in range(K)}
            reduced = {min(w, -w % (3*K)) for w in ws}
            assert seen.isdisjoint(reduced) and len(reduced) == size
            seen |= reduced
        assert len(seen)*28 == 10304
    residues = [(3*4952+2*j*3991) % K for j in range(4)]
    assert residues == [156, 53, 195, 92]
    assert len(set(residues+[-x % K for x in residues])) == 8
    print('Unsigned types', 123*28, '+', 245*28, '=', 368*28, 'residues', residues)


def check_section():
    coefficients = literal_eval(Path(__file__).with_name("cubic.txt").read_text())[0]
    p = PRIME

    def trim(f):
        while f and f[-1] % p == 0:
            f.pop()
        return f

    def gcd(f, g):
        a, b = trim(f[:]), trim(g[:])
        while b:
            while len(a) >= len(b):
                q = a[-1]*pow(b[-1], -1, p) % p
                for i in range(1, len(b)+1):
                    a[-i] = (a[-i]-q*b[-i]) % p
                trim(a)
            a, b = b, a
        return a

    # Coefficients in ascending degree.  Include the point at infinity.
    x = [[sum(t*pow(ROOT, j, p) for j, t in enumerate(r)) % p for r in coord]
         for coord in coefficients]
    for a, b, c in product(range(5), range(2), range(2)):
        y = x
        shift0 = (3, 2, 3, 2, 0)
        if c:
            y = [y[i] for i in [1, 0, 3, 2, 4]]
        if b:
            y = [y[i] for i in [2, 3, 0, 1, 4]]
        y = [[t*pow(ROOT, e, p) % p for t in r] for r, e in zip(y, move(shift0, a, b, c))]

        def cut(v):
            i, j, h = v
            return [(pow(ROOT, h, p)*s+t) % p for s, t in zip(y[i], y[j])]

        for i, v in enumerate(POLYGON):
            w = POLYGON[(i+1) % 6]
            k, = set(range(5))-set(v[:2]+w[:2])
            u, t, h = cut(v), cut(w), y[k]
            assert len(gcd(gcd(u, t), h)) == 1 and (u[11] or t[11] or h[11])
    print('20 translates x 6 edges avoid the degree-eleven section.')


def main():
    indices = J+[17]
    assert set(indices).isdisjoint(T+on_quadric) and len(set(indices)) == 17
    m, v, _, z = get_data(indices)
    f = section(m)
    count(m, v, z, f)
    check_section()


if __name__ == '__main__':
    main()
