"""Small exact linear algebra certificates for rational quartics, Python 3.8+."""
from itertools import combinations_with_replacement

P = 1009
TYPES = ((5,), (2, 4), (3, 3), (2, 2, 3), (2, 2, 2, 2))


def rref(rows):
    a = [list(x) for x in rows]
    pivots = []
    for j in range(len(a[0])):
        k = len(pivots)
        i = next((i for i in range(k, len(a)) if a[i][j] % P), None)
        if i is None:
            continue
        a[k], a[i] = a[i], a[k]
        inv = pow(a[k][j], -1, P)
        a[k] = [(inv*x) % P for x in a[k]]
        for i in range(len(a)):
            if i != k and a[i][j] % P:
                factor = a[i][j]
                a[i] = [(x-factor*y) % P for x, y in zip(a[i], a[k])]
        pivots.append(j)
    return pivots, a


def rank(rows):
    return len(rref(rows)[0])


def kernel(rows, values):
    cols = len(rows[0])
    pivots, a = rref(rows)
    v = [next(values) if j not in pivots else 0 for j in range(cols)]
    for j, row in zip(pivots, a):
        v[j] = -sum(x*y for x, y in zip(row, v)) % P
    assert all(sum(x*y for x, y in zip(row, v)) % P == 0 for row in rows)
    return v, len(pivots)


def stream(seed):
    while True:
        seed = (seed*1103515245+12345) % (2**31)
        yield seed % P


def mult(f, g):
    out = [0]*(len(f)+len(g)-1)
    for i, x in enumerate(f):
        for j, y in enumerate(g):
            out[i+j] = (out[i+j]+x*y) % P
    return out


def add(f, g, c=1):
    assert len(f) == len(g)
    return [(x+c*y) % P for x, y in zip(f,g)]


def row(a, v, values):
    # Coordinate f_i is t^i for i=0,...,4, and 0 for i>4.
    n, m = len(v)-1, 4*a+1
    f = [[int(i == j) for j in range(5)] for i in range(n+1)]
    words = list(combinations_with_replacement(range(n+1), a))
    jets = []
    for word in words:
        u, w, z = [1], [0], [0]
        for j in word:
            z = add(mult(z, f[j]), mult(w, v[j]))
            w = add(mult(w, f[j]), mult(u, v[j]))
            u = mult(u, f[j])
        jets.append((u+w, z))
    # Impose F(f) = dF_f(v) = 0. Full rank lifts the example to Q.
    coeff, h = kernel(list(zip(*(u for u, z in jets))), values)
    assert h == 2*m, (a, 'constraints', h)
    quad = [0]*m
    grad = [[0]*(m-4) for _ in f]
    for c, word, (_, z) in zip(coeff, words, jets):
        quad = add(quad, z, c)
        for j in word:
            rest = list(word)
            rest.remove(j)
            if max(rest) < 5:
                grad[j][sum(rest)] += c
    cols = [[0]*k+g+[0]*(4-k) for g in grad for k in range(5)]
    return list(zip(*cols)), quad, coeff


def check(degrees, seed=1):
    r = len(degrees)
    values = stream(seed)
    v = [[next(values) for _ in range(5)] for _ in range(r+4)]
    jac, obstruction, coeff = [], [], []
    for a in degrees:
        block, quad, form = row(a, v, values)
        jac.extend(block)
        obstruction.extend(quad)
        if a == 2:
            words = list(combinations_with_replacement(range(r+4), 2))
            coeff.append([x for x, word in zip(form, words) if max(word) < 5])
    if coeff:
        assert rank(coeff) == len(coeff)
    psi, h = kernel(list(zip(*jac)), iter([1]))
    assert h == len(jac)-1, (degrees, 'rank', h)
    pairing = sum(x*y for x, y in zip(psi, obstruction)) % P
    assert pairing != 0
    ranks = []
    for j in (1, 2):
        mat, offset = [], 0
        for a in degrees:
            for k in range(4*(a-j)+1):
                mat.append(psi[offset+k:offset+k+4*j+1])
            offset += 4*a+1
        ranks.append(rank(mat))
    print(degrees, 'rank', h, 'pairing', pairing, 'ranks', ranks)
    assert ranks == [5, min(9, sum(4*(a-2)+1 for a in degrees))]


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Please enable assertions.")
    assert all(P % i for i in range(2, 32))
    for degrees in TYPES:
        check(degrees)
