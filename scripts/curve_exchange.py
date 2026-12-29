"""Checks for curve-exchange.tex.  Python 3.8+, standard library.

Columns of each Jacobian are evaluated on the two components, not by
sampling the smooth locus of the ambient coefficient space. The four
models use distinguished sections of U*, R and the Pluecker bundle.
"""
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations
from math import prod


def rank(columns):
    """Gaussian elimination over Q on column vectors."""
    pivots = {}
    for vector in columns:
        v = list(map(Q, vector))
        for i in range(len(v)):
            c = v[i]
            if c:
                if i not in pivots:
                    pivots[i] = [x / c for x in v]
                    break
                v = [x - c*y for x, y in zip(v, pivots[i])]
    return len(pivots)


def matrices(a, b):
    """Section f_i evaluated in the affine plane chart (1,0,u,v),(0,1,t,r).

    Each column is the list of its five coefficients (constant,u,v,t,r).
    A row labelled D is the component which, on f_0, has derivative 1
    in u.  P and J are two independent O(1) slots in the quotient bundle.
    """
    n = 3+a+b
    data = [[[0]*5 for _ in range(n+1)] for _ in range(n+1)]
    # The first copy of U* on f_0, f_1 gives (v,r), (u,t).
    data[0][0][2] = data[0][1][4] = 1
    data[1][0][1] = data[1][1][3] = 1
    # D is a Pluecker component (b=0), or the 3-coordinate of R_1.
    d, p, j = 2, 3, 4
    sign = -1 if b else 1
    data[0][d][1] = sign
    if b:
        data[0][5][2] = -1   # the 4-coordinate of R_1
    # P is the second coordinate of U*_2, or a Pluecker component.
    data[1][p][3] = data[2][p][0] = 1
    data[2][d][0] = sign
    # J is a Pluecker component or the 3-coordinate of R_2.
    data[3][j][0] = data[4][j][3] = 1
    data[4][d][0] = sign
    # Complete the constant slots of the quotient.
    for i in range(5, n+1):
        data[i][i][0] = 1
    return data


def check_collision(a, b):
    data = matrices(a, b)
    n = len(data)-1

    def evaluate(i, t):
        return [row[0]+t*row[3] for row in data[i]]

    def derivative(s, direction):
        return [sum((row0[k]+s*row1[k])*d for k, d in enumerate(direction, 1))
                for row0, row1 in zip(data[0], data[1])]

    def column(fun, points):
        return [c for s, t in points for c in fun(s, t)]

    S = [(0, 0), (0, 1), (0, -1)]
    T = [(0, 0), (1, 0), (-1, 0)]
    chain = S + T[1:]
    # Five infinitesimal changes of a line in Gr(2,4).
    flags = (lambda t: (1, 0, 0, 0), lambda t: (-t, 0, 0, 0),
             lambda t: (0, 1, 0, 0), lambda t: (0, 0, 0, 1),
             lambda t: (0, 0, 0, t))
    vertical = [column(lambda s, t: evaluate(i, t), S) for i in range(1, n+1)]
    vertical += [column(lambda s, t: derivative(s, f(t)), S) for f in flags]
    assert rank(vertical) == n+5
    horizontal = [column(lambda s, t: [s**k*x for x in evaluate(i, t)], T)
                  for i in range(2, n+1) for k in range(2)]
    horizontal += [column(lambda s, t: derivative(s, [int(k == i) for k in range(4)]), T)
                   for i in range(4)]
    assert rank(horizontal) == 2*n+2
    # st = 0 in the product of the two lines. Divide out st and
    # substitute its three independent infinitesimal changes 1,s,t.
    assert not any(evaluate(0, 0)+evaluate(0, 1)+evaluate(1, 0))
    mixed = evaluate(1, 1)
    jac = [column(lambda s, t: [s**k*x for x in evaluate(i, t)], chain)
           for i in range(2, n+1) for k in range(2)]
    jac += [column(lambda s, t: derivative(s, f(t)), chain) for f in flags]
    jac += [column(lambda s, t: [x*h(s, t) for x in mixed], chain)
            for h in (lambda s, t: s, lambda s, t: t, lambda s, t: 1)]
    assert rank(jac[:-1]) == 2*n+5 and rank(jac) == 2*n+6
    print("n =", n, "ranks for S, T, chain:", rank(vertical), rank(horizontal), rank(jac))


def line_number(b):
    """Integrate the top Chern class by the Grassmann coefficient formula."""
    n = 5+b
    # Put v=1. Each factor is homogeneous and lists u-coefficients.
    coeffs = [-1, 1]
    for poly in [[0, 4, 4]]*(2*b) + [[0, 18, 45, 18]]*(2-b):
        product = [0]*(len(coeffs)+len(poly)-1)
        for i, a in enumerate(coeffs):
            for j, c in enumerate(poly):
                product[i+j] += a*c
        coeffs = product
    return coeffs[n]


def conic_graphs(b, t, graphs):
    total = line_number(b)
    excess = (2*6*4 - (6*4-2), 2*(2*4-3), 0)[b]
    assert total == (1053, 720, 512)[b]
    print("b =", b, "total, excess, degrees 0,1,2:", total, excess,
          t, graphs, total-excess-t-graphs)
    return total-excess-t-graphs


def check_branch():
    """Normal derivative on the plane conic, indexed by t-exponents."""
    def columns(exponents):
        return [[int(i == k+e) for i in range(9)]
                for e in exponents for k in range(3)]
    first = columns((0, 2, 6))
    assert rank(first) == 8 and first[2] == first[3]
    # Squaring t^2 in the first slot and multiplying by s^3 t.
    assert rank(first+[[int(i == 2*2+1) for i in range(9)]]) == 9
    assert rank(columns((0, 3, 6))) == 9


def graph_localization(a, b, base):
    """Independent genus-zero localization check in bidegrees (1,0..2).

    There is one edge in P^n. At each end attach no edges, one
    Gr-edge, one double edge, a two-edge chain or a two-edge fork.
    All weights are exact. The summation does not use the line counts.
    """
    n, c = 3+a+b, 4-a-b
    # Double all weights to accommodate double covers.
    points = tuple(2*base**i for i in range(n+1))
    E = frozenset(2*base**i for i in range(n+1, n+5))
    planes = tuple(map(frozenset, combinations(sorted(E), 2)))

    def sections(left, right, degree):
        if not degree:
            assert left == right
            return (left,)
        assert (left-right) % degree == 0
        return tuple(left + k*((right-left)//degree) for k in range(degree+1))

    def labels(p, S):
        return ([-p-i for i in sorted(S)]*a + [-p+i for i in sorted(E-S)]*b
                + [-p-sum(S)]*c)

    def tangents(p, S):
        return [q-p for q in points if q != p] + [j-i for i in S for j in E-S]

    @lru_cache(None)
    def vertex(p, S):
        # Matching the sections on the two branches.
        return Q(prod(tangents(p, S)), prod(labels(p, S)))

    def p_edge(p, q, S):
        # P^n tangent splits as O(2)+O(1)^(n-1).
        twist = prod(labels(p, S)+labels(q, S))
        moving = [q-p, p-q] + [j-i for i in S for j in E-S]
        for r in points:
            if r not in (p, q):
                moving.extend([r-p, r-q])
        return Q(twist, prod(moving))

    @lru_cache(None)
    def adjacent(S):
        return [T for T in planes if len(T & S) == 1]

    @lru_cache(None)
    def g_edge(p, S, T, d):
        # Gr tangent on a line: O(2)+O(1)^2+O. Omit one fixed weight.
        i, = S-T
        j, = T-S
        h, = S & T
        k, = E-(S | T)
        w = (j-i)//d
        tangent = [q-p for q in points if q != p] + [k-h]
        tangent.extend(t for t in sections(j-i, i-j, 2*d) if t)
        tangent.extend(sections(j-h, i-h, d))
        tangent.extend(sections(k-i, k-j, d))
        sub = (-p-h)*prod(sections(-p-i, -p-j, d))
        quotient = (-p+k)*prod(sections(-p+j, -p+i, d))
        plucker = prod(sections(-p-h-i, -p-h-j, d))
        # One moving torus direction on the source cancels at weight 0.
        # Divide by the deck group of a multiple cover.
        return w, Q(sub**a * quotient**b * plucker**c, d*prod(tangent))

    def end(p, S, w):
        # Free end: automorphism weight w. Valence two: node
        # smoothing weight w+u. Valence three: a contracted P^1
        # with no moduli, and three separate node smoothings.
        v = vertex(p, S)
        one, two = Q(), Q()
        for T in adjacent(S):
            u, f = g_edge(p, S, T, 1)
            one += v*f*(-u)/(w+u)
            y, g = g_edge(p, S, T, 2)
            two += v*g*(-y)/(w+y)
            for R in adjacent(T):
                z, r = g_edge(p, T, R, 1)
                two += v*f*vertex(p, T)*r*(-z)/((w+u)*(z-u))
            # Ordered pair at a fork, with its order divided out.
            for R in adjacent(S):
                z, r = g_edge(p, S, R, 1)
                two += v*v*f*r*(-u)*(-z)/(2*w*u*z)
        return w, one, two

    total = [Q(), Q(), Q()]
    for p, q in combinations(points, 2):
        for S in planes:
            edge = p_edge(p, q, S)
            A, B = end(p, S, q-p), end(q, S, p-q)
            for d in range(3):
                total[d] += edge*sum(A[i]*B[d-i] for i in range(d+1))
    return tuple(total)


def check_range():
    # V Hodge number, V exceptional lines, exceptional conics,
    # W exceptional lines, graphs of projective isomorphisms.
    data = [(101, 52, 1, 41, 486), (73, 28, 0, 44, 404),
            (73, 29, 0, 45, 340), (65, 24, 0, 48, 288)]
    for b, (h, s, c, t, graphs) in enumerate(data, -1):
        extra = 0 if b < 0 else conic_graphs(b, t, graphs)
        assert extra == (0, 579, 325, 176)[b+1]
        assert max(0, 577-h-t-graphs) == (0, 56, 119, 176)[b+1]
        assert h+t == 89+s+c
        for N in range(103, 578):
            if N >= h+t:
                need = N-h-t
                line_graphs = min(need, graphs)
                conics = need-line_graphs
                assert 0 <= conics <= extra
                assert s+c+line_graphs+conics == N-89 and s >= 1
                continue
            # Contract every S, p of the T, one graph and all the conics.
            p = N-h-1
            swaps = t-p
            assert 1 <= swaps <= min(s, t)
            for i in range(swaps):
                assert s-i-1 >= 1 and p+i >= 1  # outside the moving pair
                assert s-i+c+p+i+1 == N-h+s+c
            assert s-swaps+c+1 == N-89 and s-swaps >= 1
        print("h =", h, "at N=103:", h+t-102, "swaps")


if __name__ == "__main__":
    for pair in ((1, 0), (2, 0), (2, 1), (2, 2)):
        check_collision(*pair)
        expected = {(1, 0): (41, 486, 1318), (2, 0): (44, 404, 579),
                    (2, 1): (45, 340, 325), (2, 2): (48, 288, 176)}
        for base in (5, 7):
            counts = graph_localization(*pair, base)
            assert counts == expected[pair]
            print("localization", pair, base, ":", *(int(n) for n in counts))
    check_branch()
    check_range()
