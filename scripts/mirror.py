"""Check the torus coordinates and two lines in mirror-model.tex."""
from itertools import combinations
from sympy import Matrix, Poly, ones, prod, symbols

a, b, c, d, e = x = symbols('a b c d e')
A = Matrix([[int(t) for t in row]
            for row in ('00005', '00230', '01220', '22100', '32000')])
assert A * ones(5, 1) == A.T * ones(5, 1) == 5 * ones(5, 1)
assert (A - ones(5))[:4, :4].det() == -1
assert all(list(A[:, i]).count(0) >= 2 for i in range(5))
assert all(min(A[:, i]+A[:, j]) == 0 for i, j in combinations(range(5), 2))
F = e**5 + c**2*d**2*(d+b) + a**2*b**2*(c+a) - a*b*c*d*e
assert (F + prod(x) - sum(prod(t**k for t, k in zip(x, row))
                         for row in A.tolist())).expand() == 0
L1 = Matrix([[3, 2], [3, 4], [4, 4]])
L2 = Matrix([[1, 4], [5, 1], [1, 5]])
assert (L1-L2)[:2, :].det() % 7 != 0
for L, det in ((L1, 4), (L2, 6)):
    line = dict(zip((c, d, e), L * Matrix([a, b])))
    assert Poly(F.subs(line), a, b, modulus=7).is_zero
    columns = [Poly((h * F.diff(y)).subs(line), a, b, modulus=7)
               for y in (c, d, e) for h in (a, b)]
    jac = Matrix([[f.nth(5-i, i) for f in columns] for i in range(6)])
    assert jac.det() % 7 == det
print('Mirror quintic: torus determinant -1, skew lines, Jacobians 4 and 6 mod 7')
