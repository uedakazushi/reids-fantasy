"""Exact checks for quintic-walks.tex. Python 3.8+, standard library.

Check every local configuration of the 25 lines, the uniform estimates
for the linearized equations, and the primitive cycle counts in small
degrees. No convergence or embeddedness test is inferred from a cutoff.
"""
from fractions import Fraction as Q
from itertools import combinations, permutations, product
from math import prod

A = (1, 1, 1, 1, -4)
C = (0, 1, 3, 7, -11)
roots = range(5)
P = tuple(prod(i-j for j in roots if j != i) for i in roots)
EPS = Q(1, 256)


def cubic(data):
    """Sum data[i] times product of the other four linear factors."""
    coeff = [0]*5
    for i, v in enumerate(data):
        p = [v]
        for j in roots:
            if i != j:
                p = [b-j*a for a, b in zip(p+[0], [0]+p)]
        coeff = [a+b for a, b in zip(coeff, p)]
    assert coeff.pop() == 0
    for j in roots:
        assert sum(u*j**k for k, u in enumerate(coeff)) == data[j]*P[j]
    return coeff


def local_checks():
    print("P' at roots:", P, "cubics (constant first):", cubic(A), cubic(C))
    stars = list(combinations(roots, 1))+list(combinations(roots, 2))
    den = {I: sum(A[i] for i in I) for I in stars}
    height = {I: -Q(sum(C[i] for i in I), den[I]) for I in stars}
    gap = min(abs(height[I]-height[J]) for I, J in combinations(stars, 2))
    assert len(stars) == 15 and gap == Q(1, 12)
    assert min(map(abs, den.values())) == 1
    assert max(map(abs, height.values())) == 7
    row = max(EPS*sum(Q(1, abs(P[i])) for i in I)/abs(den[I]) for I in stars)
    assert row <= Q(1, 512)
    error = Q(7, 511)
    bound = min((abs(A[i]*(height[I]-height[i,]))-abs(A[i])*error
                 - EPS*(7+error)/abs(P[i]))/abs(i-j)
                for I in stars if len(I) == 2 for i, j in (I, I[::-1]))
    assert gap > 2*error and bound > Q(1, 100)
    # At both ends, the two-by-two matrix of an edge is invertible.
    determinants = [A[i]*A[j]-EPS**2/(P[i]*P[j]) for i, j in product(roots, repeat=2)]
    assert all(determinants)
    print("stars", len(stars), "gap", gap, "row norm", row, "smoothing bound", bound)


def turn(j, k):
    if j == k:
        return 0
    s = Q(A[j]*C[k]-A[k]*C[j], (A[j]+A[k])*(k-j))
    assert s != 0
    return 1 if s > 0 else -1


def real_checks():
    negative = [(i, j) for i, j in combinations(roots, 2) if turn(i, j) < 0]
    assert negative == [(2, 4), (3, 4)]
    # Determinant of xI-T by permutations, evaluated at six points.
    for x in range(6):
        value = 0
        for perm in permutations(roots):
            parity = sum(perm[i] > perm[j] for i, j in combinations(roots, 2))
            value += (-1)**parity*prod(x if i == j else -turn(i, j)
                                        for i, j in enumerate(perm))
        assert value == (x+1)**2*(x-3)*(x*x+x-4)
    print("negative turns", negative, "signed characteristic polynomial checked")


def mobius(k):
    result = 1
    p = 2
    while p*p <= k:
        if k % p == 0:
            result = -result
            k //= p
            if k % p == 0:
                return 0
        p += 1
    return -result if k > 1 else result


def cycle_count(m, size=5):
    b = size - 1
    numerator = sum(mobius(m//d)*(b**d+b*(-1)**d)**2
                    for d in range(1, m+1) if m % d == 0)
    assert numerator % (2*m) == 0
    return numerator//(2*m)


def enumerate_cycles(m, size=5):
    """Unoriented necklaces whose vertices alternate between the two parts."""
    good = [w for w in product(range(size), repeat=m)
            if all(w[i-1] != w[i] for i in range(m))]
    b = size - 1
    assert len(good) == b**m+b*(-1)**m
    if size == 5:
        signed = sum(prod(turn(w[i-1], w[i]) for i in range(m)) for w in good)
        u, v = 2, -1
        for _ in range(m):
            u, v = v, 4*u-v
        assert signed == 2*(-1)**m+3**m+u
    total = 0
    for a, b in product(good, repeat=2):
        w = tuple(x for pair in zip(a, b) for x in pair)
        if any(w[k:]+w[:k] == w for k in range(2, 2*m, 2)):
            continue
        v = w[:1]+w[:0:-1]
        orbit = {u[k:]+u[:k] for u in (w, v) for k in range(0, 2*m, 2)}
        assert len(orbit) == 2*m
        total += (w == min(orbit))
    return total


if __name__ == "__main__":
    local_checks()
    real_checks()
    for m in range(1, 7):
        assert cycle_count(m, 3) == enumerate_cycles(m, 3)
    for m in range(1, 21):
        answer = cycle_count(m)
        if m <= 4:
            assert answer == enumerate_cycles(m)
        if m >= 2:
            assert answer*4*m >= 4**(2*m)
        if m <= 6:
            print("degree", 2*m, "rational", 25*4**(2*m-1), "elliptic", answer)
