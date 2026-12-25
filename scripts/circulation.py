"""The full lattice of boundaries on the uncontracted set of 101 nodes."""
from sympy import Matrix, ones, zeros, ZZ, GF
from sympy.matrices.normalforms import hermite_normal_form
from sympy.polys.matrices import DomainMatrix

from phase import safe_edges
from firstjet import A, J, N, Q, P, m
from schoen import degree
from ajflops import keys, relation_data


def fundamental(edges):
    tree = [[] for _ in range(125)]

    def path(a, b, prev=-1):
        if a == b:
            return []
        for j, c, sign in tree[a]:
            if c != prev:
                tail = path(c, b, a)
                if tail is not None:
                    return [(j, sign)]+tail

    for j, ((a, b), _) in enumerate(edges):
        tail = path(b, a)
        if tail is None:
            tree[a].append((j, b, 1))
            tree[b].append((j, a, -1))
        else:
            yield [(j, 1)]+tail


def boundary(edges):
    cycles = list(fundamental(edges))
    assert len(cycles) == 165
    B = zeros(len(J), len(edges))
    for j, ((a, b), _) in enumerate(edges):
        assert all(not Q[a, i]*Q[b, i] for i in A)
        for i, p in enumerate(J):
            B[i, j] = Q[a, p]*abs(Q[b, p])
    F = zeros(len(edges), len(cycles))
    for i, cycle in enumerate(cycles):
        for j, sign in cycle:
            F[j, i] = sign
    return B*F


def lattice(M):
    indices, data = relation_data()
    assert J == indices
    T = Matrix(keys(data)[:-1]).T
    V = N[:, J].col_join(ones(1, 101))
    assert not any(V*M)
    I = list(V.rref()[1])
    rest = [i for i in range(101) if i not in I]
    assert len(I) == 25
    assert V[:, I].det(method="domain-ge") == -5
    Y = zeros(101, 76)
    R = -V[:, I].inv()*V[:, rest]
    for i, j in enumerate(I):
        Y[j, :] = R[i, :]
    for i, j in enumerate(rest):
        Y[j, i] = 1
    assert all(x.is_Integer for x in Y)
    Z = T*Y
    assert not any(Z[0, :]) and not any(Z[1, :] % 5)
    assert DomainMatrix.from_Matrix(Z[2:, :]).convert_to(GF(5)).rank() == 2
    B = M[rest, :]
    assert Y*B == M and not any((T*M) % 5)
    pivot = list(DomainMatrix.from_list(B.tolist(), ZZ).rref_den(method="FF")[2])
    assert len(pivot) == 76
    det = abs(B[:, pivot].det(method="domain-ge"))
    H = hermite_normal_form(B, D=det)
    print("Cycles, minor, index:", M.cols, det, H.det())
    assert H.det() == 25
    assert det == 8946650
    return T


def exponents(edges):
    from sympy import QQ, symbols, cyclotomic_poly
    K = QQ.alg_field_from_poly(cyclotomic_poly(5, symbols("z"), polys=True), "zeta")
    z = K.unit

    def line(a, r, i, j, root):
        g, h, q, s, _ = [root**(x+(r if k in (1, 3) else 0))
                         for k, x in enumerate(P[a])]
        y = [g, -h, K.zero, K.zero, K.zero]
        v = [K.zero, K.zero, q, -s, K.zero]
        b, c = y[j]-root*y[i], v[j]-root*v[i]
        d = degree(P[a], r)
        if d == 1:
            return b+c*(h-g)/(q-s)
        if d == 2:
            return b*b+(c*g/q)**2
        return K.one

    def phase(a, r, i, j):
        return line(a, r, i, j, z)/line(a, r, i, j, z**4)

    def node(a, i, j):
        return sum(m[p]*Q[a, p]*(1+P[a][i]+P[a][j]+P[p][i]+P[p][j]) for p in A)

    values, powers = [], []
    for (a, b), (i, j) in edges:
        y = [phase(a, r, i, j)/phase(b, r, j, i) for r in (0, 1)]
        values.append(y[0]/y[1])
        powers.append(node(a, i, j)-node(b, j, i))
    result = []
    for cycle in fundamental(edges):
        u = K.one
        for j, sign in cycle:
            u *= values[j]**sign
        assert u**5 == K.one
        result.append(sum(sign*powers[j] for j, sign in cycle) % 5)
    assert len(result) == 165
    return Matrix([result])


def check_hits(path, T, g):
    from phase import circulations, evaluate, prime
    from yukawa import test_rows
    from logarithms import psi_row
    from firstjet import R, k

    def word(a, b):
        n = (a << 28)+b
        return tuple(J[(n >> (7*i)) & 127] for i in reversed(range(7)))

    lines = open(path, encoding="ascii").read().splitlines()
    assert len(lines) == 5 and lines[-1] == "17199613200 sums, 4 repeated"
    pairs = set()
    for line in lines[:-1]:
        a, b, c, d = map(int, line.split())
        pairs.add((word(a, b), word(c, d)))
    assert len(pairs) == 4
    U = test_rows()[:, J]
    expected = [(0, 4), (1, 2), (2, 4), (0, 0)]
    for i, (positive, negative) in enumerate(sorted(pairs)):
        v = zeros(101, 1)
        for j in positive:
            v[J.index(j)] += 1
        for j in negative:
            v[J.index(j)] -= 1
        assert sum(abs(x) for x in v) == 14
        q = zeros(127, 1)
        for j, z0 in zip(J, v):
            q[j] = z0
        assert R*v == k*q and not any(psi_row()*v) and not any(U*v % 27)
        label = T*v
        assert label[0] == 0 and label[1] % 5 == 0
        assert tuple(label[2:, :] % 5) == expected[i]
        print(positive, negative, "AJ", expected[i], "g", (g*v)[0] % 5)
        if i == 3:
            assert (g*v)[0] % 5 == 3
            edges = safe_edges()
            terms = positive + tuple(-j for j in negative)
            weights = circulations(edges, [terms], 178933)
            product = 1
            for ((a, b), (r, s)), n in zip(edges, weights):
                z = evaluate(a, r, s)*pow(evaluate(b, s, r), -1, prime)
                product = product*pow(z, int(n), prime) % prime
            assert product == 318
            print("Fourth pair, independent check mod 401:", product)


def verify():
    from phase import cases
    import sys
    edges = safe_edges()
    exp = exponents(edges)
    M = boundary(edges)
    T = lattice(M)
    assert DomainMatrix.from_Matrix(M).convert_to(GF(5)).rank() == 74
    digits = ("00222100320220132120" "44332023030114432342" "14121003234300123422"
              "10110110330000300000" "00101330000000000000" "0")
    g = Matrix([[int(t) for t in digits]])
    assert not any((g*M-exp) % 5)
    values = [sum((1 if t > 0 else -1)*g[J.index(abs(t))] for t in case) % 5
              for case in cases]
    assert values == [4, 1, 3, 3]
    print("Phase exponents on eight-term relations:", values)
    if len(sys.argv) > 1:
        check_hits(sys.argv[1], T, g)


if __name__ == "__main__":
    verify()
