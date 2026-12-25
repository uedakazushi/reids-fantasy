"""Integer circulations and the phase obstruction at width 155825."""
from itertools import permutations
from math import lcm

from sympy import Matrix, ZZ, isprime, zeros
from sympy.polys.matrices import DomainMatrix

from firstjet import A, J, P, Q, R, k, m
from schoen import degree, key

cases = [(6, -13, -14, -18, 37, 42, 62, -107),
         (11, -67, 86, 88, 96, -101, -104, -114),
         (13, -24, 40, -48, 79, -96, 106, -120),
         (6, 31, -55, -57, -58, -59, 81, 106)]
prime, zeta, imag = 401, 39, 20
assert isprime(prime) and pow(zeta, 5, prime) == 1 and zeta != 1
assert (imag**2+1) % prime == 0


def safe_edges():
    edges = {}
    for a, p in enumerate(P):
        for i, j in permutations(range(5), 2):
            y = list(p)
            y[i] += 1
            y[j] -= 1
            b = key([(t-y[4]) % 5 for t in y])
            if a < b and all(Q[a, t]*Q[b, t] == 0 for t in A):
                assert (a, b) not in edges
                edges[a, b] = (i, j)
    assert len(edges) == 288
    return sorted(edges.items(), reverse=True)


def circulations(edges, cases=cases, denominator=357866):
    # The top 125 rows record the common conics, the bottom rows the divergence.
    M = zeros(250, len(edges))
    for j, ((a, b), _) in enumerate(edges):
        for p in range(125):
            M[p, j] = Q[a, p]*abs(Q[b, p])
        M[125+a, j], M[125+b, j] = 1, -1
    U = zeros(250, len(cases))
    for j, terms in enumerate(cases):
        for t in terms:
            assert abs(t) in J
            U[abs(t), j] = 1 if t > 0 else -1
        assert R*U[J, j] == k*U[:127, j]
    # Rational row reduction, setting the free coordinates to zero.
    aug = DomainMatrix.from_list(M.row_join(U).tolist(), ZZ)
    red, den, pivots = aug.rref_den(method="FF")
    assert len(pivots) == 199 and max(pivots) < len(edges)
    rhs = red.to_Matrix()[:len(pivots), -len(cases):]/den
    n = lcm(*(int(x.q) for x in rhs))
    W = zeros(len(edges), len(cases))
    for i, j in enumerate(pivots):
        W[j, :] = n*rhs[i, :]
    assert n == denominator and all(x.is_Integer for x in W)
    assert M*W == n*U
    return W


def roots(v):
    return [pow(zeta, int(x), prime) for x in v]


def line_points(a, r):
    g, h, q, s, _ = roots([x+(r if i in (1, 3) else 0)
                            for i, x in enumerate(P[a])])
    d = degree(P[a], r)
    if d == 0:
        return []
    if d == 2:
        assert g == h and q == s
        vs = [sign*imag*g*pow(q, -1, prime) % prime for sign in (1, -1)]
    else:
        assert d == 1 and g != h and q != s
        vs = [(h-g)*pow(q-s, -1, prime) % prime]
    points = [[g, -h, q*v, -s*v, 0] for v in vs]
    for y in points:
        assert sum(y) % prime == sum(x*x for x in y) % prime == 0
    return points


def evaluate(a, i, j):
    def linear(y):
        val = (y[j]-zeta*y[i]) % prime
        assert val  # This also checks all denominators in the finite field.
        return val
    out = 1
    for t in A:
        if Q[a, t]:
            y = roots([x+u for x, u in zip(P[a], P[t])])
            out *= pow(linear(y), int(m[t]*Q[a, t]), prime)
    for r in (0, 1):
        for y in line_points(a, r):
            out *= pow(linear(y), int(m[125+r]), prime)
    return out % prime


def quadrilateral(edges):
    """Exact evaluation at the four vertices, in Q[z]/(1+z+...+z^4)."""
    from sympy import QQ, symbols, cyclotomic_poly
    K = QQ.alg_field_from_poly(cyclotomic_poly(5, symbols("z"), polys=True), "zeta")
    z = K.unit
    directed = dict(edges)
    directed.update({(b, a): (j, i) for (a, b), (i, j) in edges})
    cycle = [16, 41, 61, 85]
    q = zeros(125, 1)
    sums = []
    for c, a in enumerate(cycle):
        b = cycle[(c+1) % 4]
        out, inc = directed[a, b], directed[a, cycle[c-1]]
        for p in range(125):
            q[p] += Q[a, p]*abs(Q[b, p])

        def exponent(y):
            def linear(edge):
                i, j = edge
                return y[j]-z*y[i]
            value = linear(out)/linear(inc)
            return next(j for j in range(10) if value == (-z)**j)

        value = 0
        for t in A:
            if Q[a, t]:
                y = [z**(x+u) for x, u in zip(P[a], P[t])]
                value += int(m[t]*Q[a, t])*exponent(y)
        for k0 in (0, 1):
            if degree(P[a], k0):
                assert (a, k0) == (41, 0) and degree(P[a], k0) == 1
                g, h, u, s, _ = [z**(x+(k0 if l in (1, 3) else 0))
                                  for l, x in enumerate(P[a])]
                y = [g*(u-s), -h*(u-s), u*(h-g), -s*(h-g), K.zero]
                value += int(m[125+k0])*exponent(y)
        sums.append(value)
    assert sums == [-665, -514, 525, 254] and sum(sums) == -400
    b = zeros(125, 1)
    for j in [12, -23, 25, 26, -31, -47, -56, 68, 91, -95, -106, 111]:
        b[abs(j)] = 1 if j > 0 else -1
    assert q == b and all(q[j] == 0 for j in A)
    print("Quadrilateral, exact exponents:", sums)


def main():
    edges = safe_edges()
    quadrilateral(edges)
    W = circulations(edges)
    values = [evaluate(a, i, j)*pow(evaluate(b, j, i), -1, prime) % prime
              for (a, b), (i, j) in edges]
    products = []
    for col in range(len(cases)):
        val = 1
        for u, w in zip(values, W[:, col]):
            val = val*pow(u, int(w), prime) % prime
        assert val**2 % prime != 1
        products.append(val)
    assert products == [318, 372, 72, 72]
    print("Products mod 401, in the order of the four eight-term relations:", products)


if __name__ == "__main__":
    main()
