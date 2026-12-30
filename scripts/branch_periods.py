"""Exact local checks for branch-periods.tex. Python 3.9+, SymPy."""

from itertools import combinations
from math import comb, prod

from sympy import (
    QQ,
    Matrix,
    Poly,
    Rational,
    binomial,
    expand,
    factor,
    groebner,
    symbols,
)


def ordinary_triple():
    a, c, u, p, q, Q, U, z, t = symbols("a c u P_1 q Q U z t")
    # z is the old z/w, and t=1/w.
    equation = (z - u * t) * ((z + u * t / 2) ** 2 - 1) + (p * z + q) * t**2 + Q * t**3
    roots = []
    for sign in (-1, 0, 1):
        r = sign
        for j in range(1, 5):
            residual = expand(equation.subs(z, r)).coeff(t, j)
            r -= t**j * residual / (3 * sign**2 - 1)
        assert all(expand(equation.subs(z, r)).coeff(t, j) == 0 for j in range(5))
        roots.append(r)

    def polar(j, k):
        return expand(a * roots[0] ** j + c * roots[2] ** j).coeff(t, j + k)

    assert expand(2 * polar(1, 1) - (a - c) * p + (a + c) * q) == 0
    lin = {p: (a + c) * U, q: (a - c) * U}
    x, y = (expand(e.subs(lin)) for e in (polar(1, 2), polar(2, 1)))
    assert expand(4 * x + 2 * Q * (a + c) - u * U * (a * a - 10 * a * c + c * c)) == 0
    assert expand(2 * y + (a - c) * (-2 * Q + u * U * (a + c))) == 0
    coefficient = Matrix([[v.coeff(Q), v.coeff(U).coeff(u)] for v in (x, y)])
    det = factor(coefficient.det())
    assert expand(det - 3 * a * c * (a - c)) == 0
    square = expand(polar(1, 3).subs(lin).subs(Q, 0))
    assert expand(square.subs(u, 0) + Rational(3, 2) * (a - c) * a * c * U**2) == 0
    assert expand(square.subs(U, 0)) == 0
    for j in (1, 2):
        for k in range(1, 5 - j):
            for mon in Poly(polar(j, k).subs(lin), u, U, Q).as_dict():
                i, h, l = mon
                assert i + 2 * h + 3 * l == j + k
                assert l > 0 or (i > 0 and h > 0) or h >= 2
    print(
        "ordinary triple: determinant",
        det,
        "and ideal (Q,uU,U^2) after linear elimination",
    )


def line_tangents(n, weights):
    """Length of B/ER for lines z=i*w by graded evaluation."""
    assert all(len(a) == n for a in weights)
    # At homogeneous degree n-1 the scalar Vandermonde columns span.
    return [
        n
        - Matrix(
            [[a[i] * i**j for a in weights for j in range(deg + 1)] for i in range(n)]
        ).rank()
        for deg in range(n)
    ]


def tangent_test():
    for n in range(3, 13):
        # The weight i is the slope, hence the image has degrees 0,...,d+1.
        degs = line_tangents(n, [[1] * n, list(range(n))])
        assert sum(degs) == comb(n - 1, 2)
        # The first n-1 powers give a single minimal affine dependence.
        e = Matrix(n, n - 1, lambda i, j: i**j)
        assert all(e[list(ix), :].det() != 0 for ix in combinations(range(n), n - 1))
        assert line_tangents(n, e.T.tolist()) == [1] + [0] * (n - 1)
    print("tangent excess: 3..12 lines, slope weights and affine circuits")


def contact_test():
    """Negative powers in sqrt(t^2+4a) H_h(t,a), by binomial expansion."""
    for h in range(33):
        # H_h = sum_j binom(h-j,j) a^j t^(h-2j).
        for k in range((h + 1) // 2 + 1, h + 2):
            coeff = sum(
                comb(h - j, j) * 4 ** (k - j) * binomial(Rational(1, 2), k - j)
                for j in range(min(h // 2, k) + 1)
            )
            assert coeff == (0 if k < h + 1 else -2 * (-1) ** (h + 1))
    for last, rel, balanced in (
        (-1, (1, 1, -1, -1), True),
        (-2, (3, 3, -4, -2), False),
    ):
        mat = Matrix([[1] * 4, [1, -1, 0, 0], [0, 0, 1, last]])
        assert mat.rank() == 3 and mat * Matrix(rel) == Matrix.zeros(3, 1)
        assert all(rel)
        assert (mat * Matrix([c**3 for c in rel]) == Matrix.zeros(3, 1)) == balanced
    print("contact: first pole of W H_h for h = 0..32 and two four-point circuits")


def coefficient_count(d, n, j):
    # q = t^j + c_1 t^(j-1) + ... + c_j.
    if j == 0:
        return 1
    c = symbols(f"c1:{j + 1}")
    # Divisibility q | t^d by long division.
    h = [1]
    for k in range(1, d + 1):
        h.append(-expand(sum(c[i - 1] * h[k - i] for i in range(1, min(k, j) + 1))))
    relations = h[d - j + 1 :]
    traces = [j]
    for k in range(1, n + j):
        traces.append(
            -expand(
                sum(c[i - 1] * traces[k - i] for i in range(1, min(k - 1, j) + 1))
                + (k * c[k - 1] if k <= j else 0)
            )
        )
    rel = relations + traces[n:]
    g = groebner(rel, *c, domain=QQ, order="grevlex")
    assert g.is_zero_dimensional
    leads = [p.LM(order=g.order).exponents for p in g.polys]
    stack = [(0,) * j]
    seen = set(stack)
    while stack:
        m = stack.pop()
        for i in range(j):
            v = m[:i] + (m[i] + 1,) + m[i + 1 :]
            if v not in seen and all(any(a < b for a, b in zip(v, e)) for e in leads):
                seen.add(v)
                stack.append(v)
    return len(seen)


def weyl_test():
    x = symbols("x")
    counted = 0
    for d in range(1, 9):
        for n in range(1, d + 1):
            expected = Poly(
                prod(sum(x**j for j in range(1 + (d + i) // n)) for i in range(n)), x
            )
            for j in range(1, d // 2 + 1):
                assert coefficient_count(d, n, j) == expected.nth(j), (d, n, j)
                counted += 1
    assert counted == 94
    print(
        "fiber dimensions:",
        counted,
        "polynomial quotients by division and Newton traces",
    )


if __name__ == "__main__":
    ordinary_triple()
    tangent_test()
    contact_test()
    weyl_test()
