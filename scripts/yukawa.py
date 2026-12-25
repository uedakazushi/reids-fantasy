"""Regular Yukawa tensor for the twelve-term quadrangle, in the polynomial directions."""
from fractions import Fraction
from collections import Counter
from itertools import combinations, islice, product

import numpy as np
from sympy import GF, Matrix, zeros
from sympy.polys.matrices import DomainMatrix
from firstjet import J, N, P, h, d, m
from logarithms import orbits, ell, bounds

b = zeros(125, 1)
for j in [12, -23, 25, 26, -31, -47, -56, 68, 91, -95, -106, 111]:
    b[abs(j)] = 1 if j > 0 else -1
assert N*b == zeros(24, 1) and sum(b) == 0
indices = [i for i in range(125) if b[i] == 0]
I = [indices[j] for j in N[:, indices].rref()[1]]
assert N[:, I].det(method="domain-ge") == -1
v = m[:125, :]
for i, t in zip(I, N[:, I].inv()*d):
    v[i] += h*t
assert N*v == zeros(24, 1) and all(x*y == 0 for x, y in zip(b, v))
assert all((x-y) % 27 == 0 for x, y in zip(m, [*v, 0, 0]))
print("Unimodular complement:", I)


def char(a):
    return tuple((x-a[4]) % 5 for x in a)


mon = {char(a): a for a in product(range(4), repeat=5) if sum(a) == 5}
assert len(mon) == 101


# Coefficients in Z[z]/(z^5-1), without the denominator 125.
def fourier(w):
    out = {}
    for a in mon.values():
        f = [0]*5
        for x, p in zip(w, P):
            f[-sum(i*j for i, j in zip(a, p)) % 5] += int(x)
        out[a] = f
    return out


def mul(x, y):
    return [sum(x[i]*y[(j-i) % 5] for i in range(5)) for j in range(5)]


def reduce(f, den):
    # Descend to Q[z]/(1+z+z^2+z^3+z^4).
    return [Fraction(x-f[4], den*125**3) for x in f[:4]]


fb, fv = fourier(b), fourier(v)
jac, correction = [0]*5, [0]*5
for a in mon.values():
    for c in mon.values():
        g = mon.get(char(tuple(-i-j for i, j in zip(a, c))))
        if g is None:
            continue
        r = (a[4]+c[4]+g[4]) % 5
        assert all((i+j+k) % 5 == r for i, j, k in zip(a, c, g))
        for i, t in enumerate(mul(mul(fb[a], fv[c]), fv[g])):
            jac[i] += (3-r)*t
            correction[i] += sum((x-1)**2 for x in a)*t

jac, correction = reduce(jac, 1), reduce(correction, 10)
assert [x*3125 for x in jac] == [-229234, 851932, 141588, -468206]
assert [x*625 for x in correction] == [11349, 0, 22698, 22698]
res = [x-y for x, y in zip(jac, correction)]
assert [x*3125 for x in res] == [-285979, 851932, 28098, -581696]
red = [x.numerator*pow(x.denominator, -1, 27) % 27 for x in res]
assert red == [7, 23, 9, 5]
print("Jacobian term, pole correction:", jac, correction)
print("Difference and reduction mod 27:", res, red)

# The four coefficient rows of 10 * 125^3 * (J-H), evaluated formally
# at m_E. Here the linear argument is allowed to vary on all 101 labels.
def test_rows(overlap=False):
    fm = fourier(m[:125, :])
    weights = {a: [0]*5 for a in mon.values()}
    for a in mon.values():
        for c in mon.values():
            g = mon.get(char(tuple(-i-j for i, j in zip(a, c))))
            if g is None:
                continue
            r = (a[4]+c[4]+g[4]) % 5
            t = (3-r)*10 - sum((x-1)**2 for x in a)
            if overlap:
                t += 5-sum((x-1)**2 for x in c)-sum((x-1)**2 for x in g)
            for l, val in enumerate(mul(fm[c], fm[g])):
                weights[a][l] += t*val
    rows = zeros(4, 125)
    for i in (range(125) if overlap else J):
        poly = [0]*5
        for a, wt in weights.items():
            s = -sum(x*y for x, y in zip(a, P[i])) % 5
            for j, z in enumerate(wt):
                poly[(s+j) % 5] += z
        for j in range(4):
            rows[j, i] = poly[j]-poly[4]
    return rows


def pivots(coeff):
    return DomainMatrix.from_Matrix(coeff).convert_to(GF(3)).rref()[1]


def ternary_matrix():
    U = test_rows()
    assert [int(z)*pow(10*125**3, -1, 27) % 27 for z in U*b] == red
    psi = m[:125, :].T*(orbits[1]-orbits[2])+h*(4*ell[0, :]-ell[1, :])
    G = Matrix.vstack(N, Matrix([[1]*125]), psi)
    assert G*b == zeros(26, 1)
    cols = [J[i] for i in pivots(G[:, J])]
    assert len(cols) == 26
    for i in J:
        if i not in cols:
            outside = [j for j in range(125) if j not in cols and j != i]
            assert len(pivots(N[:, outside])) == 24
    C = G.col_join(U)[:, J]
    assert len(pivots(C)) == 30
    print("Ranks modulo 3, number of complementary bases:", 26, 30, 101-len(cols))
    return np.array((C % 27).tolist(), dtype=int)


def information_sets(coeff):
    # Row-reduce at three disjoint sets of pivot columns.
    unused = list(range(101))
    for _ in range(3):
        arr = coeff.copy()
        piv = []
        for i in unused:
            j = len(piv)
            candidates = np.flatnonzero(arr[j:, i])
            if not candidates.size:
                continue
            p = j+candidates[0]
            arr[[j, p]] = arr[[p, j]]
            arr[j] = arr[j]*arr[j, i] % 3
            col = arr[:, i].copy()
            col[j] = 0
            arr = (arr-col[:, None]*arr[j]) % 3
            piv.append(i)
            if len(piv) == 30:
                break
        assert np.array_equal(arr[:, piv], np.eye(30))
        unused = [i for i in unused if i not in piv]
        yield arr.astype(np.int8)


def polygons(coeff, limit):
    from phase import safe_edges
    from firstjet import Q
    psi = m[:125, :].T*(orbits[1]-orbits[2])+h*(4*ell[0, :]-ell[1, :])
    weights = np.array(psi[:, J].tolist(), dtype=np.int64)[0]
    adj = [[] for _ in range(125)]
    edges = {}
    for (i, j), _ in safe_edges():
        e = np.array([int(Q[i, p]*abs(Q[j, p])) for p in J], dtype=np.int16)
        edges[i, j], edges[j, i] = e, -e
        adj[i].append(j)
        adj[j].append(i)
    table = np.zeros((limit+1, 5), dtype=np.int64)

    def walk(path, partial):
        n = len(path)
        a, z = path[0], path[-1]
        if n >= 3 and path[1] < z and (z, a) in edges:
            table[n, 0] += 1
            c = partial+edges[z, a]
            if np.abs(c).max() == 1:
                table[n, 1] += 1
                if weights @ c == 0:
                    assert not np.any(coeff[:26] @ c % 3)
                    table[n, 2] += 1
                    if not np.any(coeff[26:] @ c % 3):
                        table[n, 3] += 1
                        print("Survives mod 3:", path, "length of support:",
                              np.count_nonzero(c), "U mod 27:", coeff[26:] @ c % 27)
                        if not np.any(coeff[26:] @ c % 27):
                            table[n, 4] += 1
        if n == limit:
            return
        for j in adj[z]:
            if j > a and j not in path:
                if n == limit-1 and (j <= path[1] or (j, a) not in edges):
                    continue
                walk(path+[j], partial+edges[z, j])
    for start in range(125):
        walk([start], 0)
    return table[3:].tolist()


def small_weights(coeff):
    seen = set()
    for arr in information_sets(coeff % 3):
        for l in range(1, 6):
            signs = np.array([[1, *t] for t in product([-1, 1], repeat=l-1)], dtype=np.int8)
            sets = combinations(range(30), l)
            # Each signed sum is between -10 and 10 before reduction.
            while (indices := list(islice(sets, 512))):
                values = (signs @ arr[indices]) % 3
                for x in values[np.count_nonzero(values, axis=2) < 18]:
                    seen.add(min(x.tobytes(), ((3-x) % 3).tobytes()))
    count = Counter(101-x.count(0) for x in seen)
    assert count == {12: 1, 14: 2, 16: 1, 17: 9}
    print("Weights below 18 up to sign:", count)
    return sorted(count.elements())


def second_bounds():
    coeff = ternary_matrix()
    table = polygons(coeff, 10)
    assert table == [
        [17, 17, 0, 0, 0], [55, 55, 1, 0, 0], [170, 170, 1, 0, 0],
        [773, 700, 3, 0, 0], [2747, 1937, 6, 0, 0], [9108, 5673, 14, 0, 0],
        [32494, 15284, 26, 0, 0], [120526, 43663, 88, 1, 0]]
    print("Simple cycles, coefficients in 0/+1/-1, G=0, mod 3, mod 27:", table)
    weights = small_weights(coeff)
    sizes = []
    for r in range(1, 6):
        n = (3**r-1)//2
        mass = sum(weights[:n])+max(0, n-len(weights))*18
        sizes.append((mass+3**(r-1)-1)//3**(r-1))
    assert sizes == [12, 19, 24, 26, 27]
    total, last = bounds()
    terms = [last]
    for k, delta in enumerate(reversed(sizes), 15):
        terms.append((terms[-1]*delta+k)//(k+1))
        total += terms[-1]
    assert total == 1918929353387225614
    assert total+5783540632-596691 == 1918929359170169555
    print("Ranks 15 to 20, bounds:", terms)
    print("Same period and global bounds:", total, total+5783540632-596691)


if __name__ == "__main__":
    second_bounds()
