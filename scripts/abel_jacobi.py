"""The first variation of the normal multiplier in abel-jacobi.tex.

Arithmetic in F_4001.  Uses rational_polygons.py for the node polynomial
and for an independent computation of the six smoothing parameters.
The 30 variables in a block are the six lists (sigma_i, V_i except its
normalized coordinate).  The cross term is also checked by evaluating
all Laurent coefficients in F_4001[t,delta]/(t^2,delta^2).
"""
from itertools import product
from math import prod

from rational_polygons import POLYGON, PRIME, ROOT, interpolate, matrix, solve, vector

p = PRIME
v = [[x.reduce() for x in vector(q)] for q in POLYGON]
F = {tuple(5*int(i == j) for i in range(5)): pow(5, -1, p) for j in range(5)}
F[(1,)*5] = -1
EXPECTED = [0, 3522, 1211, 2620, 2901, 3039, 2605, 2568, 3356, 1266,
            821, 2275, 2647, 1564, 2367, 567, 1480, 3597, 1852, 3047]


def rref(A, columns):
    """Use the first 'columns' columns only for pivots."""
    A = [[x % p for x in row] for row in A]
    pivots = []
    for j in range(columns):
        r = len(pivots)
        k = next((k for k in range(r, len(A)) if A[k][j]), None)
        if k is None:
            continue
        A[k], A[r] = A[r], A[k]
        inv = pow(A[r][j], -1, p)
        A[r] = [x*inv % p for x in A[r]]
        for k in range(len(A)):
            if k != r and A[k][j]:
                A[k] = [(x-A[k][j]*y) % p for x, y in zip(A[k], A[r])]
        pivots.append(j)
    return A, pivots


def restrict(poly, i, diff=()):
    """Evaluate a derivative on v_i + u v_{i+1} (disjoint supports)."""
    out = [0]*6
    x, y = v[i], v[(i+1) % 6]
    for mon, f in poly.items():
        m = list(mon)
        for k in diff:
            f *= m[k]
            m[k] -= 1
        if not f:
            continue
        j = sum(m[k] for k in range(5) if y[k])
        out[j] += f*prod(pow(x[k]+y[k], m[k], p) for k in range(5))
    return [c % p for c in out]


grad = [[restrict(F, i, (k,)) for k in range(5)] for i in range(6)]
hess = [[[restrict(F, i, (j, k)) for k in range(5)] for j in range(5)]
        for i in range(6)]


def add(A, B):
    return [(x+y) % p for x, y in zip(A, B)]


def scale(a, B):
    return [a*x % p for x in B]


def dot(A, B):
    return sum(x*y for x, y in zip(A, B)) % p


def unpack(h, j, lam):
    q, i = divmod(j, 6)
    H = scale(pow(lam, q, p), h[5*i:5*i+5])
    k = POLYGON[i][0]+1
    return H[1:k]+[0]+H[k:], H[0]


def linear(h, i, lam):
    x, s = unpack(h, i, lam)
    y, t = unpack(h, i+1, lam)
    return {-1: scale(s, v[i-1]), 0: x, 1: y, 2: scale(t, v[(i+2) % 6])}


def contract(P, A, j):
    return sum(dot([row[j-k] for row in P], x)
               for k, x in A.items() if 0 <= j-k < 6) % p


def cross(i, h, k, lam, G):
    """Order t*delta in F+tG, with h periodic and k twisted."""
    H, K = linear(h, i, 1), linear(k, i, lam)

    def node(a, b):
        return add(scale(unpack(h, a, 1)[1], unpack(k, b, lam)[0]),
                   scale(unpack(k, a, lam)[1], unpack(h, b, 1)[0]))

    R = {-1: node(i, i-1), 2: node(i+1, i+2)}
    gradG = [restrict(G, i, (j,)) for j in range(5)]
    out = [contract(grad[i], R, j)+contract(gradG, K, j) for j in range(5)]
    for r, x in H.items():
        for s, y in K.items():
            for j in range(5):
                if 0 <= j-r-s <= 3:
                    out[j] += sum(x[a]*y[b]*hess[i][a][b][j-r-s]
                                  for a, b in product(range(5), repeat=2))
    return [c % p for c in out]


def jac(lam):
    cols = []
    for k in range(30):
        e = [int(j == k) for j in range(30)]
        cols.append([contract(grad[i], linear(e, i, lam), j)
                     for i in range(6) for j in range(5)])
    return [list(row) for row in zip(*cols)]


def kernel(A):
    R, pivots = rref(A, 30)
    assert len(pivots) == 29
    j = next(k for k in range(30) if k not in pivots)
    K = [int(i == j) for i in range(30)]
    for i, u in enumerate(pivots):
        K[u] = -R[i][j] % p
    assert all(dot(row, K) == 0 for row in A)
    return K


def multiply(P, Q):
    """Keys are (power of u, mask), with t = 1 and delta = 2 in the mask."""
    R = {}
    for (i, a), x in P.items():
        for (j, b), y in Q.items():
            if a & b:
                continue
            key = i+j, a | b
            R[key] = (R.get(key, 0)+x*y) % p
    return {key: x for key, x in R.items() if x}


def verify(h, k, m, lam, derivative, G):
    """Substitute the solved data, including the derivative of the twist."""
    def variable(j, a):
        q, i = divmod(j, 6)
        f = pow(lam, q, p)
        return {(0, 0): v[i][a] if a >= 0 else 0,
                (0, 1): unpack(h, i, 1)[0][a] if a >= 0 else h[5*i],
                (0, 2): f*(unpack(k, i, 1)[0][a] if a >= 0 else k[5*i]),
                (0, 3): f*((unpack(m, i, 1)[0][a] if a >= 0 else m[5*i]) +
                           q*derivative*(unpack(k, i, 1)[0][a] if a >= 0 else k[5*i]))}

    for i in range(6):
        X = []
        for a in range(5):
            pieces = [multiply(variable(i, -1), variable(i-1, a)),
                      variable(i, a), variable(i+1, a),
                      multiply(variable(i+1, -1), variable(i+2, a))]
            X.append({(j, m): x for j, r in enumerate(pieces, -1)
                      for (_, m), x in r.items() if x % p})
        res = {}
        for flag, poly in enumerate((F, G)):
            for mon, c in poly.items():
                P = {(0, flag): c}
                for coords, exp in zip(X, mon):
                    for _ in range(exp):
                        P = multiply(P, coords)
                for key, x in P.items():
                    res[key] = (res.get(key, 0)+x) % p
        assert not any(res.values())


def twist(lam):
    J = jac(lam)
    k = kernel(J)
    left_kernel = kernel(list(zip(*J)))
    J1 = jac(1)
    # J(z) is affine in z in our choice of 30 equations.
    dJk = scale(pow(1-lam, -1, p), [dot(row, k) for row in J1])
    den = dot(left_kernel, dJk)
    assert den
    values = []
    left, right = matrix()
    for index in range(20):
        G = interpolate(index//4, (index//2) % 2, index % 2)
        rhs = [-x for i in range(6) for x in restrict(G, i)[:5]]
        A, pivots = rref([a+[b] for a, b in zip(J1, rhs)], 30)
        assert len(pivots) == 30
        h = [row[-1] for row in A]
        assert h[::5] == solve(left, right, G)
        B = [z for i in range(6) for z in cross(i, h, k, lam, G)]
        d = -dot(left_kernel, B)*pow(den*lam, -1, p) % p
        values.append(d)
        rhs = add(scale(-1, B), scale(-d*lam, dJk))
        R, pivots = rref([a+[b] for a, b in zip(J, rhs)], 30)
        assert len(pivots) == 29 and not any(R[-1])
        m = [0]*30
        for row, col in zip(R, pivots):
            m[col] = row[-1]
        verify(h, k, m, lam, d, G)
    print("Multiplier", lam, "logarithmic derivatives", values)
    return values


if __name__ == "__main__":
    lam = (1+ROOT**2) % p
    ds = twist(lam)
    dt = twist(pow(lam, -1, p))
    assert ds == EXPECTED and len(set(ds)) == 20
    assert all((x+y) % p == 0 for x, y in zip(ds, dt))
    print("All 40 mixed deformations checked, including Laurent coefficients.")
