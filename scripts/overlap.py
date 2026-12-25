"""The common line contribution and the 81 tests for width 155825."""
import random
import sys
from itertools import product
from math import comb
from fractions import Fraction
from subprocess import check_output

from sympy import Matrix, zeros

from firstjet import J, N, d, m, h, R, k
from logarithms import integral_rows, orbits, ell
from yukawa import test_rows, pivots, b, red


def reduce27(A):
    return A.applyfunc(lambda x: int(x.p)*pow(int(x.q), -1, 27) % 27)


def rows():
    unused = list(range(125))
    for last in (38, 62, 88):
        I = [unused[i] for i in pivots(N[:, unused])]
        assert len(I) == 24 and N[:, I].det(method="domain-ge") == 1 and I[-1] == last
        unused = [i for i in unused if i not in I]
    u = -N.T*(N*N.T).inv()*d
    assert sum(u) == 0 and all(25*x == int(25*x) for x in u)
    q = R/k
    assert all(x.q % 3 for x in q)
    pure = q[:125, :]-u*q[125, :]
    assert N*pure == zeros(24, 101)
    U = test_rows(overlap=True)
    data = reduce27(U*reduce27(pure))
    assert [int(z)*pow(10*125**3, -1, 27) % 27 for z in data*b[J, :]] == red
    H = integral_rows()
    C = H.col_join(data).col_join(reduce27(q[125, :]))
    print("21 pivots:", [J[i] for i in pivots(C)])
    assert len(pivots(C)) == 21
    examples(H, q, data)
    return C % 3


def distributions(path, C):
    text = " ".join(str(x) for x in C)
    counts = [list(map(int, line.split())) for line in
              check_output([path], input=text.encode()).splitlines()]
    assert len(counts) == 243 and all(len(row) == 102 and sum(row) == 3**16
                                      for row in counts)
    for u in product(range(3), repeat=4):
        weights = [0]*102
        for i, v in enumerate(product(range(3), repeat=4)):
            j = sum(a*b for a, b in zip(u, v)) % 3
            weights = [x+y for x, y in zip(weights, counts[3*i+j])]
        assert weights[0] == 1 and sum(weights) == 3**20
        yield u, weights


def dependencies(weights):
    # Number of projective dependencies of each weight on the 101 columns.
    z = []
    for j in range(21):
        a = sum(w*sum(comb(t, l)*(-1)**l*comb(101-t, j-l)*2**(j-l)
                      for l in range(j+1)) for t, w in enumerate(weights))
        n, r = divmod(a, 3**20)
        assert not r
        if j:
            assert n >= 0 and n % 2 == 0
            z.append(n//2)
        else:
            assert n == 1
            z.append(0)
    return z


samples = [
        [-15,22,23,-25,28,35,-36,37,-40,49,53,54,-55,65,-69,-70,72,81,-82,-89,
         92,95,104,108,111,114,120],
        [-4,-18,19,20,-22,-24,-32,-45,46,-50,55,56,-57,-62,-68,-73,81,82,
         -84,85,-86,88,-94,-101,104,-106,-107,111,-113,-119,-120],
        [-6,19,22,23,-29,35,-36,46,-47,-48,49,54,-55,58,59,-61,65,-70,81,86,92,
         102,104,108,111,114,-119]]


def examples(H, q, data):
    from phase_full import g_full
    from ajflops import keys, relation_data
    indices, labels = relation_data()
    assert indices == J
    K = Matrix(keys(labels)[:-1]).T
    for sample, words in enumerate(samples):
        x = zeros(101, 1)
        for i in words:
            x[J.index(abs(i))] = 1 if i > 0 else -1
        assert sum(abs(v) for v in x) == len(words)
        assert H*x == zeros(16, 1) and all(y%5 == 0 for y in K*x)
        assert (K*x)[0] == 0
        a = q*x
        assert (a[1], a[125]) == {27: (-1, 0), 31: (-5, -1)}[len(words)]
        assert (g_full*a[:125, :])[0] % 5 == (1, 0, 0)[sample]
        assert list(data*x % 27) == ([11,15,15,23], [6,9,3,6], [7,8,15,18])[sample]
        print("Size, line, overlap, U mod 27:", len(words), a[125],
              [(i, a[i]) for i in range(125) if i not in J and a[i]],
              list(data*x % 27))


def estimates(z):
    ind = [comb(101, i)-sum(z[j]*comb(101-j, i-j) for j in range(1, i+1))
           for i in range(21)]
    assert min(ind) > 0
    nbc = []
    for i in range(1, 20, 2):
        a = Fraction(ind[i])
        for h in range(1, i+1):
            M = sum(Fraction(j*z[j]*comb(101-j, i+1-j)*comb(h, j-1), comb(i, j-1))
                    for j in range(2, h+2))
            a *= Fraction(h*ind[i], h*ind[i]+M)
        nbc.append(-(-a.numerator//a.denominator))
    return ind, nbc


def verify(path):
    results = []
    for u, weights in distributions(path, rows()):
        z = dependencies(weights)
        assert z[:3] == [0, 0, 0]
        ind, nbc = estimates(z)
        results.append((u, sum(ind), 2*sum(nbc), ind[20], nbc[-1]))
    for i in range(1, 5):
        print(i, min(results, key=lambda r: r[i]))
    actual = next(r for r in results if r[0] == (1, 0, 2, 1))
    total, single = actual[1:3]
    assert actual[1:] == (509794653046746819081, 56549620857443358284,
                          329543282550752283100, 22053749844489184005)
    assert [min(r[i] for r in results) for i in range(1, 5)] == [
        509517984935597916094, 56440321150775036396,
        329313701021786010465, 22005682276157107224]
    assert results[60][0] == (2, 0, 2, 0)
    assert all(results[60][i] == min(r[i] for r in results) for i in range(1, 5))
    print(total, single, total+5783540632-596691)


def write_sums(path):
    # Any additive projection is sufficient when the projected sums are distinct.
    rnd = random.Random(282452)
    psi = m[:125, :].T*(orbits[1]-orbits[2])+h*(4*ell[0, :]-ell[1, :])
    U = test_rows()[:, J]
    C = N.col_join(psi)[:, J]
    w = Matrix([[rnd.getrandbits(64) for _ in range(25)]])*C
    with open(path, "w", encoding="ascii") as out:
        for j in range(101):
            print(int(w[j]) % (1 << 64), *(U[:, j] % 27), file=out)


if __name__ == "__main__":
    verify(sys.argv[1])
    if len(sys.argv) > 2:
        write_sums(sys.argv[2])
