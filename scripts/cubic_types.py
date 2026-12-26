"""Integral cubic forms of the 97-node small resolutions (Python 3, stdlib).

Run from the repository root: python3 scripts/cubic_types.py
All calculations use exact integers. Matrices of symmetric forms follow
small_resolutions.py; linear substitutions are given by their columns.
"""
from collections import Counter
from itertools import combinations_with_replacement, product
from math import isqrt

from small_resolutions import adj, cross, dot, forms, quad, times


BASIS = ((1, 0, 0), (0, 1, 0), (0, 0, 1))
TRIPLES = tuple(combinations_with_replacement(range(3), 3))
MULTIPLICITIES = (40, 12, 1, 40, 1, 3)


def trace_product(U, V):
    a, b, c, d, e, f = U
    g, h, i, j, k, l = V
    return a*g + d*j + f*l + 2*(b*h + c*i + e*k)


def plus(U, V):
    return tuple(x+y for x, y in zip(U, V))


def invariants(T):
    # H(X) = det A_X, A_X = T(X,-,-). Evaluate at the first X from
    # e1, e2, e1+e2 with F(X) != 0. If F(e1)=F(e2)=0, F(e1+e2)=72.
    U, V, W = T
    if U[0]:
        A, F = U, U[0]
    elif V[3]:
        A, F = V, V[3]
    else:
        A = plus(U, V)
        F = quad(A, (1, 1, 0))
        assert F == 72

    # D^2 H(X)[v,v] = 2 tr(adj(A_v) A_X). Polarize this quadratic form.
    def value(M):
        return trace_product(adj(M), A)

    a, b, c = value(U), value(V), value(W)
    B = (2*a, value(plus(U, V))-a-b, value(plus(U, W))-a-c,
         2*b, value(plus(V, W))-b-c, 2*c)
    D = adj(A)
    H = dot(A[:3], D[:3])
    # [t] det(A+tB) = S F, [t^2] det(A+tB) = R F - 6 S H.
    S, r = divmod(trace_product(D, B), F)
    R, s = divmod(trace_product(adj(B), A) + 6*S*H, F)
    assert not r and not s
    return S, R


def triple(T, u, v, w):
    return sum(x*dot(v, times(A, w)) for x, A in zip(u, T))


def diagonal(T, v):
    A = tuple(dot(v, col) for col in zip(*T))
    return quad(A, v), dot(A[:3], adj(A)[:3])


def mod_solutions(T, S, q):
    # Yield det U once per U with U^*T = S and det U = +/-1 modulo q.
    # F and H restrict each column. Compare all mixed tensor entries as
    # well, even if q is divisible by 2 or 3.
    goals = [tuple(a % q for a in diagonal(S, e)) for e in BASIS]
    choices = [[], [], []]
    for v in product(range(q), repeat=3):
        values = tuple(a % q for a in diagonal(T, v))
        for i in range(3):
            if values == goals[i]:
                choices[i].append(v)

    def match(i, j, u, v):
        a, b = BASIS[i], BASIS[j]
        return ((triple(T, u, u, v) - triple(S, a, a, b)) % q == 0 and
                (triple(T, u, v, v) - triple(S, a, b, b)) % q == 0)

    for u in choices[0]:
        vs = [v for v in choices[1] if match(0, 1, u, v)]
        ws = [w for w in choices[2] if match(0, 2, u, w)]
        for v, w in product(vs, ws):
            d = dot(cross(u, v), w) % q
            if (d in (1, q-1) and match(1, 2, v, w)
                    and (triple(T, u, v, w) - triple(S, *BASIS)) % q == 0):
                yield d


def differential_injective(T):
    # Nine rows, each the derivative of U^*T at I in direction E_ab.
    def entry(a, b, indices):
        return sum(triple(T, *(BASIS[a if i == r else j]
                               for i, j in enumerate(indices)))
                   for r, c in enumerate(indices) if c == b)

    A = [[entry(a, b, t) for t in TRIPLES] for a, b in product(range(3), repeat=2)]
    for i in range(9):
        c = next((j for j, x in enumerate(A[i]) if x % 5), None)
        if c is None:
            return False
        for k in range(i+1, 9):
            A[k] = [(A[i][c]*x - A[k][c]*y) % 5 for x, y in zip(A[k], A[i])]
    return True


def check_substitution(T, S, U, r):
    # Verify (U/r)^*T = S and det(U/r) = -1.
    assert dot(cross(U[0], U[1]), U[2]) == -r**3
    for i, j, k in TRIPLES:
        assert (triple(T, U[i], U[j], U[k]) ==
                r**3*triple(S, BASIS[i], BASIS[j], BASIS[k]))


def known_pairs(e):
    return [((2, 0, 0, d, e, 0), (2, 0, 0, 76-d, e, 0)) for d in (36, 37)]


def verify_pairs(pairs):
    pairs = sorted(tuple(sorted(p)) for p in pairs)
    assert len(pairs) == 51
    for q, count in [(4, 33), (7, 13), (9, 7), (19, 5)]:
        pairs = [(n, m) for n, m in pairs if
                 next(mod_solutions(forms(n)[0], forms(m)[0], q), None) is not None]
        print('modulus', q, 'survivors', len(pairs))
        assert len(pairs) == count
    rational = [((5, 0, 1, 0, 0, 2), (13, 0, 0, 0, 0, 3)),
                ((14, 3, 0, 3, 1, 0), (14, 3, 0, 3, 1, 2)),
                ((25, 4, 1, 0, 0, 0), (25, 4, 1, 0, 0, 2))]
    assert pairs == known_pairs(1) + rational
    for (n, m), q in zip(rational, (19, 7, 7)):
        T, S = forms(n)[0], forms(m)[0]
        check_substitution(T, S, ((2, 0, 0), (0, 2, 0), (3, -1, -2)), 2)
        # Any integral solution has det -1. The rational substitution is
        # already the unique such solution mod 5 and lifts uniquely.
        assert list(mod_solutions(T, S, q)) == [q-1]*3
        assert sorted(mod_solutions(T, S, 5)) == [1, 4]
        assert differential_injective(T)


def binary_matrices(A, B, C):
    # Q = Ax^2+Bxy+Cy^2, M = ((p,q),(c,d)), Q M = eps Q.
    # The bound on c is proved in the paper. Evaluate Q on M^-1 e1,
    # then solve the linear identities from M^t Q = eps Q M^-1.
    for c, eps, det in product(range(-800, 801), (-1, 1), (-1, 1)):
        disc = (B*B-4*A*C)*c*c + 4*eps*A*A
        if disc < 0 or isqrt(disc)**2 != disc:
            continue
        for v in {isqrt(disc), -isqrt(disc)}:
            d, r = divmod(B*c + v, 2*A)
            if r:
                continue
            p, r = divmod(det*(2*A*d-B*c) - eps*B*c, 2*eps*A)
            q, s = divmod(-eps*B*d - det*(2*C*c-B*d), 2*eps*A)
            if r or s:
                continue
            assert p*d-q*c == det
            assert A*p*p+B*p*c+C*c*c == eps*A
            assert A*q*q+B*q*d+C*d*d == eps*C
            assert 2*A*p*q+B*(p*d+q*c)+2*C*c*d == eps*B
            yield p, q, c, d, eps


def nodal_group(A, B, C, h, L, N):
    # F = f(x,y) + h z Q(x,y). M as above, z' = eps*(z+s*x+t*y).
    matrices = list(binary_matrices(A, B, C))
    result = []
    for a, d in product(range(N+1), range(41)):
        def f(x, y):
            return (L-d)*x**3 + 33*x*x*y + 39*x*y*y + (8-a)*y**3

        for p, q, c, k, eps in matrices:
            if (p, q, c, k) == (1, 0, 0, 1):
                continue  # mixed coefficients then force s=t=0
            xx, yy = f(p, c), f(q, k)
            both, diff = f(p+q, c+k), f(p-q, c-k)
            u = 33 - ((both-diff)//2 - yy)
            v = 39 - ((both+diff)//2 - xx)
            s, r = divmod(B*u-A*v, h*(B*B-C*A))
            t, j = divmod(B*v-C*u, h*(B*B-C*A))
            if r or j:
                continue
            e, b = L-xx-h*A*s, 8-yy-h*C*t
            if 0 <= e <= 40 and 0 <= b <= N:
                result.append((a, d, b, e, p, q, c, k, eps, s, t))
    print('nodal group', (N+1)*41, 'matrices', len(matrices),
          'nonidentity solutions', len(result))
    return len(matrices), sorted(result)


def main():
    groups = {}
    for n in product(*(range(k+1) for k in MULTIPLICITIES)):
        groups.setdefault(invariants(forms(n)[0]), []).append(n)
    counts = Counter(map(len, groups.values()))
    print('invariant multiplicities', dict(sorted(counts.items())))
    assert counts == {1: 347332, 2: 51, 533: 1, 1681: 1}
    assert next(g for g in groups.values() if len(g) == 1681) == [
        (a, 0, 0, d, 0, 0) for a, d in product(range(41), range(41))]
    assert next(g for g in groups.values() if len(g) == 533) == [
        (0, a, 0, d, 1, 3) for a, d in product(range(13), range(41))]
    verify_pairs(g for g in groups.values() if len(g) == 2)
    assert nodal_group(1, 3, 1, 12, 5, 40) == (
        124, [(2, d, 2, 76-d, -1, 0, 3, 1, 1, 2, 0) for d in range(36, 41)])
    assert nodal_group(4, 7, 2, -6, 4, 12) == (26, [])
    U = ((1, 3, -2), (0, 1, 0), (0, 3, -1))
    pairs = known_pairs(0) + known_pairs(1)
    for n, m in pairs:
        (T, L), (S, K) = forms(n), forms(m)
        check_substitution(T, S, U, 1)
        assert tuple(k-dot(L, u) for k, u in zip(K, U)) == (12, 0, 12)
    print('integral equivalences', pairs)
    print('integral cubic types', sum(k*v for k, v in counts.items()) - len(pairs))


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run without -O to enable the certificate checks.')
    main()
