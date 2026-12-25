"""Complex first-order criterion for all residual choices at width 155825."""
from itertools import permutations, combinations
from sympy import Matrix, ones, zeros, GF
from sympy.polys.matrices import DomainMatrix

from schoen import P, key, degree, cases, invol
from firstjet import m, N, Q, d, J

digits = ("3334401403331432103410401" "1234300423243100310242420"
          "1303201441300033432031130" "0203004124110003000040000"
          "2331222120300004000000000")
g_full = Matrix([[int(a) for a in digits]])


def graph():
    edge = {}
    for a, p in enumerate(P):
        for i, j in permutations(range(5), 2):
            y = list(p)
            y[i] += 1
            y[j] -= 1
            b = key([(t-y[4]) % 5 for t in y])
            edge[a, b] = i, j
    triangles = [(a, b, c) for a, b, c in combinations(range(125), 3)
                 if (a, b) in edge and (b, c) in edge and (c, a) in edge]
    assert len(triangles) == 2500
    return edge, triangles


def pairs(cycle):
    return zip(cycle, cycle[1:]+cycle[:1])


def basis(edge, triangles):
    signs = Q.tolist()
    supp = {(a, b): [p for p in range(125) if signs[a][p] and signs[b][p]]
            for a, b in edge}
    assert all(len(x) == 6 for x in supp.values())

    def boundary(cycle):
        bdy = [0]*125
        for a, b in pairs(cycle):
            for p in supp[a, b]:
                assert bdy[p] == 0 and signs[a][p] == -signs[b][p]
                bdy[p] = signs[a][p]
        return bdy

    assert signs[1][37] == 1 and 37 in supp[1, 5]
    dets = []
    for c in range(125):
        if (5, c) not in edge or (c, 1) not in edge:
            continue
        points = sorted(set(range(125))-
                        {p for i in [0, c] for a, b in pairs([1, 5, i]) for p in supp[a, b]})
        cols = [points[j] for j in N[:, points].rref()[1]]
        dets.append((c, N[:, cols].det(method="domain-ge")))
    assert dets == [(0, -1), (6, 1), (25, -1), (37, -1), (106, -1), (124, -1)]

    V = N.col_join(ones(1, 125))
    piv = list(V.rref()[1])
    tail = [j for j in range(125) if j not in piv]
    assert V[:, piv].det(method="domain-ge") == 5
    assert all(x.is_Integer for x in V[:, piv].inv()*V)
    B = Matrix([boundary(cycle) for cycle in triangles]).T
    piv2 = list(DomainMatrix.from_Matrix(B[tail, :]).convert_to(GF(2)).rref()[1])
    assert len(piv2) == 100 and piv2[1] == 1 and piv2[6] == 7
    piv2[1], piv2[6] = 328, 2462
    C = B[:, piv2]
    assert not any(V*C) and C[tail, :].det(method="domain-ge") == -25
    W = zeros(100, 125)
    inv = C[tail, :].inv()
    for i, p in enumerate(tail):
        W[:, p] = inv[:, i]
    print("2500 triangles, basis determinant -25, local minors", dets)
    return C, W, [triangles[i] for i in piv2]


# Products in Z[zeta]. Five coefficients are allowed, since adding
# a constant to them all leaves both the element and our tests unchanged.
def root(i):
    return tuple(int(i % 5 == j) for j in range(5))


def add(x, y, r=1):
    return tuple(t+r*u for t, u in zip(x, y))


def mul(x, y):
    return tuple(sum(x[i]*y[(j-i) % 5] for i in range(5)) for j in range(5))


def conj(x):
    return tuple(x[-j] for j in range(5))


def real_positive(x):
    if x[1] != x[4] or x[2] != x[3]:
        return False
    a, b = 2*x[0]-x[1]-x[2], x[1]-x[2]  # 2*x = a+b*sqrt(5)
    if b > 0:
        return a >= 0 or a*a < 5*b*b
    return a > 0 and a*a > 5*b*b


def line(a, r, i, j):
    g, h, q, s, _ = [root(x+(r if k0 in (1, 3) else 0))
                      for k0, x in enumerate(P[a])]
    zero = (0,)*5
    y = [g, tuple(-x for x in h), zero, zero, zero]
    v = [zero, zero, q, tuple(-x for x in s), zero]
    b = add(y[j], mul(root(1), y[i]), -1)
    c = add(v[j], mul(root(1), v[i]), -1)
    d0 = degree(P[a], r)
    if d0 == 1:
        t = add(q, s, -1)
        return mul(add(mul(b, t), mul(c, add(h, g, -1))), conj(t))
    if d0 == 2:
        t = mul(mul(c, g), conj(q))
        return add(mul(b, b), mul(t, t))
    return root(0)


def angle(x):
    # The generator is eta = exp(pi*i/5) = -zeta^3.
    for j in range(10):
        if real_positive(tuple((-1)**j*t for t in mul(x, root(-3*j)))):
            return j
    raise AssertionError(x)


def formal_rows(edge, triangles):
    def end(a, p, i, j):
        u, v = (P[a][j]+P[p][j]) % 5, (P[a][i]+P[p][i]+1) % 5
        # The common factor sqrt(-1) cancels on each cycle at each vertex.
        return Q[a, p]*(u+v+5*int(u < v))

    def row(cycle):
        out = [0]*126
        for a, b in pairs(cycle):
            i, j = edge[a, b]
            for p in range(125):
                out[p] += end(a, p, i, j)-end(b, p, j, i)
            for r in (0, 1):
                out[125] += (-1)**r*angle(mul(line(a, r, i, j), conj(line(b, r, j, i))))
        return out

    return Matrix([row(c) for c in triangles]) % 10


def full():
    edge, triangles = graph()
    C, W, cycles = basis(edge, triangles)
    L = formal_rows(edge, cycles)
    # The last entry denotes t, not a pair of separate coordinates.
    change = [key([(-z) % 5 for z in (p[1], p[0], p[3], p[2], 0)]) for p in P]+[125]
    _, base, coeff = cases[0]
    r = zeros(126, 1)
    for i, x in zip(base+list(map(invol, base)), coeff+[-x for x in coeff]):
        r[i] = -x
    r[125] = 1
    assert N*r[:125, :] == -d and sum(r[:125, :]) == 0
    V = C.col_join(zeros(1, 100)).row_join(r)
    u = m[:126, :]
    assert not any(N[:, change[:125]]*C)
    assert N[:, change[:125]]*r[:125, :] == -d
    U = u.row_join(V)
    D = U[:125, :]-U[change[:125], :]
    X = W*D
    assert all(a.is_Integer for a in X) and C*X == D
    powers = (X[:, 1:].T*L*u + (X[:, 0].T*L*V[change, :]).T) % 10

    assert not any((powers.T-2*g_full*V[:125, :]) % 10)
    print("Phase row over 125 nodes:", digits)
    from circulation import boundary, exponents
    from phase import safe_edges
    edges = safe_edges()
    assert not any((g_full[:, J]*boundary(edges)-exponents(edges)) % 5)
    print("Agreement on all 165 cycles avoiding the smoothed nodes.")


if __name__ == "__main__":
    full()
