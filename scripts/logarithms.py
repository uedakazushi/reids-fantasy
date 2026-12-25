"""Exact checks of the two polygons, the first jet and signed relations."""
from itertools import permutations
from math import comb
import numpy as np
from sympy import Matrix, zeros
from sympy.matrices.normalforms import hermite_normal_form

from firstjet import P, Q, N, J, d, distances, tags, line, m, R, k, logs
from schoen import degree

orbits = [Matrix([[int(t == a) for t in row] for row in distances]) for a in tags]
ell = Matrix([[line(p, 0, D)-line(p, 1, D) for p in P]
              for D in ([1, 1], [1, 2], [2, 2])])


def edge(a, b):
    for i, j in permutations(range(5), 2):
        x = list(P[a])
        x[i] += 1
        x[j] -= 1
        if tuple((y-x[4]) % 5 for y in x) == P[b]:
            return i, j
    raise ValueError("Not an edge")


def tests(poly, indices):
    Z = [p for p in range(125) if sum(abs(Q[a, p]) for a in poly) <= 1]
    I = [Z[i] for i in N[:, Z].rref()[1]]
    assert len(I) == 24 and abs(N[:, I].det(method="domain-ge")) == 1
    inv = N[:, I].inv()
    q, log = zeros(125, 1), zeros(125, 1)
    for c, a in enumerate(poly):
        assert degree(P[a], 0) == degree(P[a], 1) == 0
        b = poly[(c+1) % len(poly)]
        out, inc = edge(a, b), edge(a, poly[c-1])
        for p in range(125):
            q[p] -= Q[a, p]*abs(Q[b, p])
            if Q[a, p] and p in Z:
                def weight(i, j):
                    gap = (P[p][j]+P[a][j]-P[p][i]-P[a][i]-1) % 5
                    assert gap != 0
                    return int(gap in (2, 3))
                log[p] += Q[a, p]*(weight(*out)-weight(*inc))
    assert N*q == zeros(24, 1) and sum(q) == 0
    for r in indices:
        v = zeros(125, 1)
        t = int(r == 125)
        if not t:
            assert r in Z and r not in I
            v[r] = 1
        for a, x in zip(I, -inv*(N*v+t*d)):
            v[a] = x
        assert all(q[i]*v[i] == 0 for i in range(125))
        assert N*v+t*d == zeros(24, 1)
        yield [q.dot(A*v) for A in orbits[1:4]] + list(t*ell[:2, :]*q) + [log.dot(v)]


def polygons():
    assert [''.join(map(str, a)) for a in tags] == [
        '00000', '00014', '00023', '00113', '00122', '01234']
    assert Q.T*Q == sum((x*A for x, A in zip((24, -6, -6, 4, 4, -1), orbits)),
                        zeros(125))
    assert N.col_join(Matrix([[-2, 1, 2]])*ell).rank() == 24
    T = Matrix([*tests([1, 5, 124], [9, 14, 17, 125]),
                *tests([1, 32, 68, 67, 42, 46], [125])])
    assert T.tolist() == [[1, 1, -4, 0, 0, 0], [2, -3, 2, 0, 0, -1],
                          [0, 0, 10, 0, 0, 0], [-2, 0, -4, -2, 0, 2],
                          [-8, 17, -18, -2, -8, 5]]
    assert T[:, :5].det() and T*Matrix([1, -1, 0, 4, -1, 5]) == zeros(5, 1)
    print("Polygon tests:", T.tolist())


def signed_sums(K, start, left, key=(0, 0, 0, 0), terms=(), positive=False):
    if not left:
        yield key, terms
        return
    g, d0, u, v = key
    for i in range(start, len(K)-left+1):
        a, b, c, e = K[i]
        for s in ((1,) if positive else (1, -1)):
            key1 = (g+s*a, (d0+s*b) % 5, (u+s*c) % 5, (v+s*e) % 5)
            yield from signed_sums(K, i+1, left-1, key1, terms+((i, s),))


def short_relations():
    from ajflops import relation_data, keys
    indices, data = relation_data()
    assert indices == J
    K = [tuple(map(int, v)) for v in keys(data)[:-1]]
    assert all(g and 25*g == sum(R[:125, i]) for i, (g, *_) in enumerate(K))
    seen = set()
    for size, total, zero in [(4, 25, 25), (5, 178, 177), (6, 5661, 5562)]:
        buckets = {}
        for key, terms in signed_sums(K, 0, size//2, positive=True):
            buckets.setdefault(key, []).append(terms)
        n = n0 = 0
        for key, right in signed_sums(K, 0, size-size//2):
            for left in buckets.get(key, ()):
                if left[-1][0] >= right[0][0]:
                    continue
                terms = left+tuple((i, -s) for i, s in right)
                n += 1
                t = sum(s*R[125, i] for i, s in terms)/k
                L = tuple(sum(s*row[i] for i, s in terms)/k for row in logs)
                if not t:
                    n0 += 1
                    assert any(L)
                else:
                    assert abs(t) == 1
                    slope = tuple(x/t for x in L)
                    assert slope not in seen
                    seen.add(slope)
                    if size == 5:
                        assert t == -1 and [s*J[i] for i, s in terms] == [10, -20, 21, 53, -90]
                        print("Five terms, L/t:", slope)
        print("Size, relations, zero line coefficient:", size, n, n0)
        assert (n, n0) == (total, zero)
    assert len(seen) == 100
    negative_nine(K)
    five_scalar()


def five_scalar():
    u = zeros(127, 1)
    u[:125, :] = -N.T*(N*N.T).inv()*d
    u[125], u[126] = 1, -1
    def f(x, y):
        l = 4*ell[0, :]-ell[1, :]
        return (x[:125, :].T*((orbits[1]-orbits[2])*y[:125, :]+y[125]*l.T))[0]
    b = [10, -20, 21, 53, -90]
    q = sum(((1 if i > 0 else -1)*R[:, J.index(abs(i))]/k for i in b), zeros(127, 1))
    assert 5*u.dot(u) == 14
    assert q[125] == -1 and m[125] == -135
    assert f(q+u, m) == -560 and f(m-m[125]*u, u) == 360
    slopes = [-sum((1 if i > 0 else -1)*row[J.index(abs(i))]/k for i in b)
              for row in logs]
    assert slopes == [132, -840, 40, 35, 0, 152, 74, 43, -141, 0, -67, 0, 101, 0]


def negative_nine(K):
    # Suffix pairs indexed by their sum. Use an absolute-value bound on
    # the first component for the seven earlier places in the sorted order.
    from itertools import combinations, product
    order = sorted(range(101), key=lambda i: -abs(K[i][0]))
    bounds = [0]
    for i in order:
        bounds.append(bounds[-1]+abs(K[i][0]))
    pairs = {}
    for i, j in combinations(range(101), 2):
        for b, c in product((1, -1), repeat=2):
            x, y = order[i], order[j]
            g, w, u, v = [b*z+c*t for z, t in zip(K[x], K[y])]
            pairs.setdefault((g, w % 5, u % 5, v % 5), []).append((i, ((x, b), (y, c))))

    def visit(r, start, g, w, u, v, terms):
        if r == 2:
            for first, rest in pairs.get((g, w % 5, u % 5, v % 5), ()):
                if first >= start:
                    yield terms+rest
            return
        for i in range(start, 102-r):
            if bounds[i+r]-bounds[i] < abs(g):
                break
            j = order[i]
            a, b, c, e = K[j]
            for s in (1, -1):
                yield from visit(r-1, i+1, g-s*a, w-s*b, u-s*c, v-s*e, terms+((j, s),))

    psi = psi_row()
    values = []
    for terms in visit(9, 0, 187950, 0, 0, 0, ()):
        def val(row):
            return sum(s*row[i] for i, s in terms)/k
        values.append((val(R[125, :]), tuple(val(row) for row in logs), val(psi)))
    from collections import Counter
    groups = Counter(k*x for x, _, _ in values)
    assert groups == {117475: 106, -38350: 3}
    assert len(set(values)) == 109 and len(set((x, L) for x, L, _ in values)) == 108
    print("Negative nine, counts by scaled line coefficient:", groups)
    b = [61, 62, 92, 105, 115, -24, -32, -47, -104, -113]
    q = zeros(127, 1)
    for i in b:
        q[abs(i)] = 1 if i > 0 else -1
    assert R*q[J, :]/k == q and (psi*q[J, :])[0]/k == -1960
    assert all((row*q[J, :])[0] == 0 for row in logs)
    shared = [122, 39, 83, 9]
    for side in (b[:5], b[5:]):
        terms = [J.index(abs(i)) for i in shared+side]
        assert sum(K[i][0] for i in terms) == 187950
        assert all(sum(K[i][a] for i in terms) % 5 == 0 for a in (1, 2, 3))


def psi_row():
    return (m[:125, :].T*(orbits[1]-orbits[2])+m[125]*(4*ell[0, :]-ell[1, :]))*R[:125, :]


def binary_columns():
    # Clear denominators, then use a basis of the column lattice.
    F = Matrix.vstack(Matrix([[1]*125])*R[:125, :], R[125, :], psi_row(), *logs)
    F = Matrix((135*F).tolist())
    assert all(x.is_Integer for x in F)
    B = hermite_normal_form(F)
    assert B.shape == (17, 17)
    H = B.inv()*F
    assert all(x.is_Integer for x in H)
    cols = [sum((int(x) % 2) << i for i, x in enumerate(H[:, j])) for j in range(101)]
    assert 0 not in cols and len(set(cols)) == 101
    return cols


def walsh(v):
    for i in range(17):
        y = v.reshape(-1, 2, 1 << i)
        a, b = y[:, 0, :].copy(), y[:, 1, :].copy()
        y[:, 0, :] = a+b
        y[:, 1, :] = a-b
    return v


def bounds():
    size = 1 << 17
    a = np.bincount(binary_columns(), minlength=size).astype(object)
    u = walsh(a.copy())
    prev, cur = np.ones(size, dtype=object), u
    words = [None, a]
    for j in range(2, 16):
        prev, cur = cur, (u*cur-(103-j)*prev)//j
        counts = walsh(cur.copy())//size
        assert min(counts) >= 0 and sum(counts) == comb(101, j)
        words.append(counts)
    for n, g, limit in [(101, 0, 15), (99, 1, 10)]:
        bad = np.zeros(size-1, dtype=object)
        for j in range(1+g, limit+g+1):
            weight = sum(comb(n+g-j, i+g-j) for i in range(j-g, limit+1))
            bad += weight*(words[j][0]+words[j][1:])
        total = sum(comb(n, i) for i in range(limit+1))
        lower = total-max(bad)
        zero = sum(int(words[j][0])*sum(comb(n+g-j, i+g-j) for i in range(j-g, limit+1))
                   for j in range(1+g, limit+g+1))
        print("Total, zero loss, worst other loss, bound:", total, zero, max(bad)-zero, lower)
        if not g:
            assert lower == 95166386224176190
            print("Same period, all ends:", lower//2, lower//2+5783540632-596691)
        else:
            assert lower == 2386034276132


if __name__ == "__main__":
    polygons()
    bounds()
    short_relations()
