"""Rational verification of the Clebsch cycle and the two logarithmic coefficients."""
from collections import Counter

from sympy import Matrix, Rational, zeros
from logarithms import P, Q, N, d, ell, orbits
from schoen import degree


def ij(a):
    return (a[0]-a[1]) % 5, (a[2]-a[3]) % 5


def pair(a):
    b = list(a)
    b[0] += 1
    b[3] -= 1
    return P.index(tuple(x % 5 for x in b))


def lines():
    divisor = Counter()
    for p in P:
        i, j = ij(p)
        if i not in (0, 1):
            continue
        # A line is indexed by two pairs, each with a difference of exponents.
        def add(a, b, c, d0, weight):
            key = (a, b, (p[a]-p[b]) % 5, c, d0, (p[c]-p[d0]) % 5)
            divisor[key] += (-1)**i*weight
        for a, b in [(2, 3), (2, 4), (3, 4)]:
            add(0, 1, a, b, 5*int(j == i)-1)
        add(0, 1, 2, 3, 1)
        add(0, 2, 1, 3, 1)
        add(0, 3, 1, 2, 1)
    assert {x: v for x, v in divisor.items() if v} == {
        (0, 1, 0, 2, 3, 0): 25, (0, 1, 1, 2, 3, 1): -25}


def line_means(k):
    # Rows are (order, constant, log 2, log 5, log phi), before sign and intersection.
    half, quarter = Rational(1, 2), Rational(1, 4)
    total = zeros(5, 1)
    counts = Counter()
    for p in P:
        i, j = ij(p)
        if i not in (0, 1):
            continue
        if i == j == k:
            case, row = 0, [5, -5*half, -4, 0, 0]
        elif i == k:
            sign = 1 if (k-j) % 5 in (1, 4) else -1
            case, row = 1, [-2, 1, -1, half, -sign]
        elif j == k:
            case, row = 2, [0]*5
        elif j == (2*k-i) % 5:
            case, row = 3, [1, -half, 0, -quarter, half]
        elif i == j:
            case, row = 4, [-4, 2, 0, 9*quarter, 5-9*half]
        else:
            assert degree(p, k) == 1
            continue
        counts[case] += 1
        total += (1-degree(p, k))*(-1)**i*Matrix(row)
    assert counts == {0: 5, 1: 20, 2: 5, 3: 5, 4: 5}
    assert total == (-1)**k*Matrix([-50, 25, 0, 0, -5])
    return total[[1, 3, 4], :]


def exceptional():
    src = [i for i, a in enumerate(P) if ij(a) == (0, 0)]
    assert src == [0, 34, 63, 92, 121]
    q = zeros(125, 1)
    for a in src:
        b = pair(P[a])
        assert ij(P[b]) == (1, 1)
        for p in range(125):
            q[p] -= 5*Q[a, p]*abs(Q[b, p])
    assert sum(q) == 0 and N*q+25*d == zeros(24, 1)
    M = zeros(3, 125)
    nu = [0, 1, -1, -1, 1]
    for a, x in enumerate(P):
        i, j = ij(x)
        if i not in (0, 1):
            continue
        for p, y in enumerate(P):
            if not Q[a, p]:
                continue
            l = [s+t for s, t in zip(x, y)]
            D = (l[3]-l[0]-1+2*i) % 5
            U = Matrix([0, 0, nu[(l[0]-l[1]) % 5]])
            V = Matrix([-2*int(not D), int(bool(D)), -2*nu[D]])/4
            M[:, p] -= Q[a, p]*(-1)**i*(4*U-5*V if i == j else -U)
    return q, M


def main():
    lines()
    M_L = line_means(0)-line_means(1)
    q, M = exceptional()
    u = -N.T*(N*N.T).inv()*d
    a = q-25*u
    v = u-Rational(7, 25)*a
    assert 5*(u.dot(u)+2) == 14 and a.dot(a) == 250
    assert N*v+d == zeros(24, 1) and q.dot(v) == -50
    assert M*v == Matrix([-50, -50, 270]) and M_L == Matrix([50, 0, -10])
    psi1 = a.dot((orbits[1]-orbits[2])*v)+(4*ell[0, :]-ell[1, :]).dot(a)
    psi2 = 25*(4*ell[0, :]-ell[1, :]).dot(v-u)
    assert (psi1, psi2) == (200, -1400)
    rho = Matrix([0, -Rational(3, 2)*q.dot(v)-50, 0])
    B = -M*v-M_L-rho
    gamma = (B-Matrix([0, 0, psi1+psi2])/5)/25
    assert B == Matrix([0, 25, -260]) and gamma == Matrix([0, 1, -Rational(4, 5)])
    print("B and gamma (constant, log 5, log phi):", list(B), list(gamma))


if __name__ == "__main__":
    main()
