"""Exact checks for the ordered resolution, contact lengths and (6.1)."""
from itertools import combinations, product
from math import prod
import sympy as sp


def check_charts(n):
    """Differentiate allowing arbitrary values G_j and derivatives H_j."""
    a, b, z = sp.symbols("a b z")
    g = sp.symbols(f"G:{n+1}")
    h = sp.symbols(f"H:{n+1}")
    w = [z - u for u in g]
    p = prod(w)
    for i in range(n + 1):
        x = a * prod(w[:i])
        y = b * prod(w[i + 1:])
        on_chart = {z: a*b + g[i]}
        assert sp.expand((x*y - p).subs(on_chart)) == 0
        # Rows dx, dy, dz and dt in the ordered coordinates da, db, dt.
        rows = []
        for f in (x, y, z):
            dz = sp.diff(f, z)
            rows.append([sp.diff(f, a) + b*dz, sp.diff(f, b) + a*dz,
                         h[i]*dz + sum(v*sp.diff(f, u) for u, v in zip(g, h))])
        rows.append([0, 0, 1])
        grad = (y, x, -sp.diff(p, z),
                -sum(v*sp.diff(p, u) for u, v in zip(g, h)))
        for k, expected in enumerate(grad):
            minor = sp.Matrix(rows[:k] + rows[k+1:]).det(method="berkowitz")
            assert sp.expand(((-1)**(k+1)*minor - expected).subs(on_chart)) == 0
        if i < n:
            # The two expressions are compared on b != 0.
            u = prod(w[:i+1])/b
            v = b*w[i+1]*prod(w[i+2:])
            assert sp.expand(((x-u)*b).subs(on_chart)) == 0
            assert sp.expand((y-v).subs(on_chart)) == 0


def check_contacts(size, depth):
    """All tables; choose the least label as the coefficient for its class."""
    pairs = list(combinations(range(size), 2))
    triples = list(combinations(range(size), 3))
    count = 0
    for values in product(range(1, depth+1), repeat=len(pairs)):
        m = dict(zip(pairs, values))
        if any([m[i, j], m[i, k], m[j, k]].count(
                min(m[i, j], m[i, k], m[j, k])) < 2 for i, j, k in triples):
            continue
        count += 1
        polynomials = [[min([i] + [j for j in range(i) if m[j, i] > d])
                        for d in range(1, depth+1)] for i in range(size)]
        for i, j in pairs:
            order = next(k for k, (u, v) in
                         enumerate(zip(polynomials[i], polynomials[j]), 1) if u != v)
            assert order == m[i, j]
    return count


def check_cycles(n, bound):
    """Compare successive additions with the Cartan form."""
    for m in product(range(1, bound+1), repeat=n):
        euler = 0
        for i, k in enumerate(m):
            previous = m[i-1] if i else 0
            for j in range(k):
                euler += 1 + 2*j - previous
        differences = [u-v for u, v in zip((0,) + m, m + (0,))]
        assert 2*euler == sum(t*t for t in differences)
        assert euler >= 1 and (euler == 1) == (max(m) == 1)
    return bound**n


if __name__ == "__main__":
    for length in range(1, 6):
        check_charts(length)
    print("20 charts: equation, overlaps and four signed minors OK")
    count = check_contacts(5, 3)
    print(f"{count} of {3**10} tables on 5 indices satisfy the inequalities and are realized")
    print(sum(check_cycles(n, 4) for n in range(1, 9)), "positive cycles OK")
