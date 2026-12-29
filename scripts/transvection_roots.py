"""Exact constructions for the two rank bounds in transvection-roots.tex."""
from math import gcd, lcm
import sympy as s


def cycle(m):
    """Shift on the alternating cycle modulo its radical, in a path basis."""
    r = m-1 if m % 2 else m-2
    Q, R = s.zeros(r), s.zeros(r)
    for i in range(r-1):
        Q[i, i+1], Q[i+1, i] = 1, -1
        R[i+1, i] = 1
    for i in range(0, r, m-r):
        R[i, r-1] = -1
    assert Q.det() == 1 and R.T*Q*R == Q
    assert R**m == s.eye(r)
    return Q, R


def elementary(q, h):
    odd = q % 2
    m = q if odd else 2*q
    Q, R = cycle(m)
    u = -h * (pow(2, -1, q) if odd else 1) % q
    assert gcd(u, m) == 1
    R = R**u
    b = (s.eye(R.rows)-R)*(s.eye(R.rows)-cycle(m)[1]).inv()[:, 0]
    return Q, R, b


def paired(q, h):
    """Two dual summands with self-pairings zero."""
    n = q-1
    A = s.zeros(n)
    for i in range(n-1):
        A[i+1, i] = 1
    A[:, n-1] = -s.ones(n, 1)
    R = s.diag(A, A.inv().T)
    Q = s.zeros(n).row_join(s.eye(n)).col_join((-s.eye(n)).row_join(s.zeros(n)))
    x, y = s.eye(2*n)[:, 0], s.eye(2*n)[:, n]
    cross = q*(x.T*Q*(s.eye(2*n)-R).inv()*y)[0]
    assert gcd(int(cross), q) == 1
    j = next(i for i in range(q) if (2*cross*i-h) % q == 0)
    return Q, R, x+j*y


def construct(n, k, affine=False):
    """Return (M, Q) at the smallest possible rank, or None if infeasible."""
    if n % 2 == 0 and k % 2:
        return None
    d = n//gcd(n, k)
    blocks = []
    for prime, a in s.factorint(n if affine else d).items():
        modulus = n if affine else d
        q = prime**a
        h = (k*modulus//n)*pow(modulus//q, -1, q) % q
        blocks.append(paired(q, h) if affine and k % prime == 0 else elementary(q, h))
    Q = s.diag(*[a for a, _, _ in blocks])
    R = s.diag(*[a for _, a, _ in blocks])
    b = s.Matrix.vstack(*[a for _, _, a in blocks]) if blocks else s.zeros(0, 1)
    p = (s.eye(R.rows)-R).inv()*b
    order = lcm(*[int(s.denom(x)) for x in p])
    assert n % order == 0 and (not affine or order == n)
    a = s.Rational(k, n)-(b.T*Q*p)[0]
    assert a.is_Integer and all(x.is_Integer for x in b)
    # Order (v, L, f), Q(v,f)=1.
    m = R.rows+2
    M, F = s.eye(m), s.zeros(m)
    M[0, -1], M[1:-1, -1], M[1:-1, 1:-1] = a, b, R
    M[0, 1:-1] = b.T*Q*R
    F[1:-1, 1:-1], F[0, -1], F[-1, 0] = Q, 1, -1
    N = s.zeros(m)
    N[0, -1] = 1
    assert M.T*F*M == F and M**n == s.eye(m)+k*N
    if affine:
        # The affine equation for translation v has an integral solution.
        S = sum((M**i for i in range(n)), s.zeros(m))
        assert S[1:, :-1] == s.zeros(m-1)
        assert gcd(*[int(x) for x in S[0, :-1]]) == 1
    return M, F


def rank_four():
    M = s.Matrix([[1, 0, 0, 0], [1, 0, -1, 0], [0, 1, -1, 0], [0, -1, 1, 1]])
    Q = s.Matrix([[0, 0, 0, 1], [0, 0, 1, 0], [0, -1, 0, 0], [-1, 0, 0, 0]])
    assert M.T*Q*M == Q and M**3 == s.eye(4)-s.eye(4)[:, 3]*s.eye(4)[0, :]
    for c, n in [(-1, 3), (0, 4), (1, 6)]:
        A = s.Matrix([[0, -1], [1, c]])
        assert A**n == s.eye(2)
        assert (s.eye(2)-A).inv()[1, 0] == s.Rational(1, 2-c)
    sizes = []
    for m in s.divisors(245):
        size = gcd(m, 28)
        count = ((245//m+1)//2)*(28//size)
        sizes.append((m, count, size))
    assert sizes == [(1, 3444, 1), (5, 700, 1), (7, 72, 7),
                     (35, 16, 7), (49, 12, 7), (245, 4, 7)]
    return sizes


def quotient_counts(k, n):
    """Count odd-width types, checking power maps on signed residue classes."""
    l = gcd(k, n)
    if n//l not in (1, 3):
        return 0, 0
    signs = {min(l*j % k, -l*j % k) for j in range(k//l)}
    image = {l*t % 28 for t in range(28)}
    fibres = 5 if n % 3 == 0 and l == n else 1
    return len(signs)*len(image), fibres*(28//len(image))


def stable_test():
    """Solve the affine congruences directly by integer column reduction at n=12."""
    from functools import lru_cache
    from sympy.matrices.normalforms import hermite_normal_form as hnf
    I, J = s.eye(2), s.Matrix([[0, 1], [-1, 0]])
    v, e1 = s.eye(4)[:, 0], s.eye(4)[:, 1]
    choices = [(I, 0), (-I, 0), (-I, 1)]
    for trace in [-1, 0, 1]:
        R = s.Matrix([[0, -1], [1, trace]])
        choices.extend((A, j) for A in (R, R.inv()) for j in range(2 if trace != 1 else 1))

    @lru_cache(None)
    def systems(level, sign):
        result = []
        for R, j in choices:
            x = j*I[:, 0]
            l = (x.T*J*(I-R).inv()*x)[0] if j else 0
            a = s.Rational(level, 12)-l
            if not a.is_Integer:
                continue
            M = s.eye(4)
            M[0, -1], M[1:3, -1], M[1:3, 1:3] = a, x, R
            M[0, 1:3] = x.T*J*R
            M *= sign
            assert M**12 == s.eye(4)+level*v*s.eye(4)[3, :]
            S = sum((M**i for i in range(12)), s.zeros(4))
            result.append((hnf(4*S), 2*j*S*(v+e1)))
        return result

    tests = 0
    for K in range(1, 16):
        for e in range(1, 13):
            b = 12//gcd(e, 12)
            pos = ((b == 1) or (b == 2 and K % 2 == 0)
                   or (b == 3 and K % 3 != 0) or (b == 4 and K % 4 == 2))
            neg = (K in (1, 2) and 12//gcd(K*e, 12) in (1, 2, 3))
            for U in range(0, 5):
                if gcd(K, U) != 1:
                    continue
                for sign, predicted in [(1, pos), (-1, neg)]:
                    actual = any(hnf(A.row_join(4*U*e*v-c)) == A
                                 for A, c in systems(K*e, sign))
                    assert actual == predicted, (K, U, e, sign)
                    tests += 1
    return tests


if __name__ == "__main__":
    for affine in [False, True]:
        for n in range(1, 13):
            for k in [1, 2, 3, 4, 6, 12]:
                construct(n, k, affine)
    for n, k, affine, rank in [(15, 1, False, 8), (3, 245, True, 4),
                                (5, 245, True, 10), (7, 245, True, 14),
                                (16, 2, False, 16), (35, 1, False, 12),
                                (45, 1, False, 14), (12, 6, True, 12)]:
        assert construct(n, k, affine)[0].rows == rank
    assert quotient_counts(735, 1) == (10304, 1)
    assert quotient_counts(735, 3) == (3444, 5)
    assert quotient_counts(735, 9) == (3444, 1)
    for m, sources, targets in rank_four():
        for n in (m, 3*m):
            assert quotient_counts(245, n) == (sources, targets)
    print("Stable ratios checked at n=12 for both signs:", stable_test())
    print("Linear and affine roots: integral power and form identities verified.")
    print("Quotients in degrees m and 3m (m, sources, targets per source):", rank_four())
