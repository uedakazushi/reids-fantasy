"""Checks for curve-exchange.tex.  Python 3.8+, standard library.

Columns of each Jacobian are evaluated on the two components, not by
sampling the smooth locus of the ambient coefficient space. The four
models use distinguished sections of U*, R and the Pluecker bundle.
"""
from fractions import Fraction as Q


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


def check_range():
    # V Hodge number, V exceptional lines, exceptional conics,
    # W exceptional lines, graphs of projective isomorphisms.
    data = [(101, 52, 1, 41, 486), (73, 28, 0, 44, 404),
            (73, 29, 0, 45, 340), (65, 24, 0, 48, 288)]
    for h, s, c, t, graphs in data:
        assert h+t == 89+s+c
        for N in range(103, 402):
            if N >= h+t:
                assert 0 <= N-h-t <= graphs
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
    check_range()
