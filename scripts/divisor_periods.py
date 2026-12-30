"""Exact checks for divisor-periods.tex, Section 5. Python >=3.9, SymPy."""

from itertools import combinations, product
from math import comb, factorial, prod

from sympy import QQ, Matrix, Poly, groebner, symbols


def power_ideal(weights):
    """Set the last height to zero."""
    n = len(weights)
    assert sum(weights) == 0
    x = symbols(f"x:{n - 1}")
    ps = [sum(a * p**k for a, p in zip(weights[:-1], x)) for k in range(1, n)]
    return groebner(ps, *x, domain=QQ, order="grevlex")


def standard_lengths(weights):
    """Enumerate standard monomials from the leading ideal."""
    n = len(weights)
    assert all(
        sum(subset) for size in range(1, n) for subset in combinations(weights, size)
    )
    g = power_ideal(weights)
    assert g.is_zero_dimensional
    leading = [p.LM(order=g.order).exponents for p in g.polys]
    limits = [min(v[j] for v in leading if sum(v) == v[j]) for j in range(n - 1)]
    degree_count = {}
    for exps in product(*map(range, limits)):
        if not any(all(u <= v for u, v in zip(lm, exps)) for lm in leading):
            k = sum(exps)
            degree_count[k] = degree_count.get(k, 0) + 1
    assert sum(degree_count.values()) == factorial(n - 1)
    x = symbols("x")
    expected = Poly(prod(sum(x**k for k in range(j)) for j in range(1, n)), x)
    assert expected.as_dict() == {(k,): v for k, v in degree_count.items()}
    print(weights, "length", sum(degree_count.values()))


def embedded_component():
    g = power_ideal((1, -1, 2, -2))
    x, y, z = g.gens
    h = groebner(
        [x - y + 2 * z, z * (2 * x + z), z**3], x, y, z, domain=QQ, order=g.order
    )
    assert g == h
    assert all(g.reduce(z**i)[1] != 0 for i in (1, 2))
    assert g.reduce((2 * x + z) * z)[1] == g.reduce(z**3)[1] == 0


def val(p, t):
    return min(term[0] for term in Poly(p, t).as_dict())


def minors(t, points):
    """Compare the orders of all minors with all pairwise contact sums."""
    n = len(points)
    matrix = Matrix(n, n, lambda i, j: points[j] ** i)
    b = []
    count = 0
    for k in range(1, n + 1):
        ideals = []
        subsets = list(combinations(range(n), k))
        for cols in subsets:
            orders = []
            for rows in subsets:
                minor = matrix.extract(rows, cols).det(method="berkowitz").expand()
                if minor:
                    orders.append(val(minor, t))
                count += 1
            assert min(orders) == sum(
                val(points[j] - points[i], t) for i, j in combinations(cols, 2)
            )
            ideals.append(min(orders))
        b.append(min(ideals))
    exponents = [b[j] - b[j - 1] for j in range(1, n)]
    assert exponents == sorted(exponents)
    print(count, "minors, exponents", exponents)
    return exponents


def main():
    for n in range(2, 7):
        standard_lengths((1,) * (n - 1) + (1 - n,))
    standard_lengths((2, 3, 7, -1, -11))
    embedded_component()
    t = symbols("t")
    assert minors(t, [0, t**2, t]) == [1, 3]
    assert minors(t, [0, t**2, t**2 + t**3, t, t + t**2]) == [1, 3, 4, 7]
    for j in range(1, 33):
        coeffs = [(-1) ** i * comb(j, i) for i in range(j + 1)]
        sums = [sum(c * i**k for i, c in enumerate(coeffs)) for k in range(j + 1)]
        assert sums == [0] * j + [(-1) ** j * factorial(j)]
    print("Embedded component and differences through order 32 checked.")


if __name__ == "__main__":
    main()
