"""Exact certificates for the four squares in curve-exchange.tex.

Python 3, SymPy. In all four cases, the computations use only rational
numbers (including univariate polynomials over Q). No search is needed.
"""
from itertools import combinations

import sympy as sp


# Pluecker coordinates a, b, c, d, z, w with ac - bd = zw.
PAIRS = [(0, 2), (1, 2), (1, 3), (0, 3), (0, 1), (2, 3)]
BASIS = sp.eye(6)
RATIOS = (1, 1, 1, 2)
CASES = [(1, 0, 7, -1745), (2, 0, 0, 61), (2, 1, 3, 35), (2, 2, 0, -12)]


def sections(a, b, seed):
    """Four coefficient arrays for f, then four independent variations."""
    rows = [4] * (a+b) + [6] * (4-a-b)
    state = seed

    def entry(i, j):
        nonlocal state
        state = (1664525*state + 1013904223) % 2**32
        return state % 15 - 7

    def make():
        return [sp.Matrix(d, 4+a+b, entry) for d in rows]

    f = make()
    for slot, matrix in enumerate(f):
        for i in range(4):
            if matrix.rows == 4:
                for j in range(4):
                    if (j in PAIRS[i]) == (slot < a):
                        matrix[j, i] = 0
            else:
                matrix[i, i] = 0
        for i, ratio in enumerate(RATIOS):
            j = (i+1) % 4
            if matrix.rows == 6:
                matrix[j, i] = -ratio * matrix[i, j]
            else:
                p, q = PAIRS[i][i % 2], PAIRS[j][i % 2]
                if slot < a:
                    matrix[q, i] = -ratio * matrix[p, j]
                else:
                    matrix[p, i] = ratio * matrix[q, j]
    return f, [make() for _ in range(4)]


def skew(v):
    p = sp.zeros(4)
    for x, (i, j) in zip(v, PAIRS):
        p[i, j], p[j, i] = x, -x
    return p


def evaluate(v, i, f, a, b):
    # Along p_i=1 the two columns wedge to p, respectively to +/- *p.
    p = skew(v)
    dual = skew([-v[2], v[3], -v[0], v[1], v[5], v[4]])
    rows = [p[:, PAIRS[i]].T*m for m in f[:a]]
    rows += [dual[:, PAIRS[(i+2) % 4]].T*m for m in f[a:a+b]]
    rows += [v.T*m for m in f[a+b:]]
    return sp.Matrix.vstack(*rows)


def check_injection(jac):
    """T_P Q -> F(P) has trivial kernel throughout this affine chart."""
    g = sp.Integer(0)
    for sub in combinations(range(jac.rows), 4):
        g = sp.gcd(g, jac[sub, :].det(method="domain-ge"))
        if g.is_number and g != 0:
            return
    raise AssertionError(g)


def shift(v):
    return sp.Matrix([0, *list(v)[:-1]])


def heights(a, b, f, variations, i):
    t = sp.Symbol("T")
    j, k, h = (i+1) % 4, (i+2) % 4, (i-1) % 4
    c = BASIS[:, i] + t*BASIS[:, j]
    lateral = BASIS[:, h] + t*BASIS[:, k]

    def ev(v, coefficient=f):
        return evaluate(v, i, coefficient, a, b)

    def x(m):
        return m[:, i] + RATIOS[i]*t*m[:, j]

    matrix = ev(c)
    assert x(matrix).expand().is_zero_matrix
    normal = [x(ev(v)) for v in (lateral, BASIS[:, 4], BASIS[:, 5])]
    check_injection(sp.Matrix.hstack(*normal, x(ev(BASIS[:, j]))))
    rhs = sp.Matrix.hstack(*normal, *(x(ev(c, g)) for g in variations))

    def row(u):
        # Replace column i by column i + ratio*T*column j. Only the
        # derivative of this zero column contributes to d(det).
        m = matrix.subs(t, u)
        cofactors = sp.Matrix([
            (-1)**(i+l) * m.minor_submatrix(l, i).det(method="domain-ge")
            for l in range(m.rows)])
        return cofactors.T * rhs.subs(t, u)

    van = sp.Matrix(5, 5, lambda u, v: u**v)
    coeff = van.inv()*sp.Matrix.vstack(*(row(u) for u in range(5)))
    p, z, w = coeff[:, 0], coeff[:, 1], coeff[:, 2]
    assert p[0] == p[4] == z[4] == w[4] == 0
    assert w[0]*w[3] != 0
    jac = sp.Matrix.hstack(p, z, shift(z), w, shift(w))
    assert jac.det() != 0
    forcing = sp.Matrix.hstack(sp.Matrix([*list(p)[1:], 0]), shift(p), coeff[:, 3:])
    return -(jac.inv()*forcing)[1:3, :]


def check(a, b, seed, trace_integer):
    f, delta = sections(a, b, seed)
    edges = [heights(a, b, f, delta, i) for i in range(4)]
    forcing, transfer = [], []
    for i in range(4):
        left, right = edges[i-1][1, :], edges[i][0, :]
        u, v, w = left[0], left[1]-right[0], -right[1]
        assert u*v*w != 0
        forcing.append((left-right)[:, 2:])
        transfer.append(sp.Matrix([[0, 1], [-u/w, -v/w]]))
    assert sp.Matrix.vstack(*forcing).rank() == 4
    period = transfer[3]*transfer[2]*transfer[1]*transfer[0]
    assert period.det() == 1
    trace = period.trace()
    assert abs(trace) > 2 and int(trace) == trace_integer
    for start in range(4):
        y, z = sp.Integer(0), sp.Integer(1)
        seq = []
        for j in range(1, 13):
            seq.append(z)
            y, z = transfer[(start+j) % 4]*sp.Matrix([y, z])
        for h in range(4):
            u, v, w = seq[h::4]
            assert abs(v) > abs(u) > 0
            assert w == trace*v-u
    print((a, b), "seed", seed, "rank 4, det 1, trace", trace)


if __name__ == "__main__":
    for case in CASES:
        check(*case)
