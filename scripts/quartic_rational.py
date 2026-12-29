"""Cross-check Proposition 3.1 over Q by interpolation. Python 3.8+, SymPy 1.14."""
from itertools import combinations_with_replacement
from math import prod

import sympy as sp
from sympy.polys.matrices import DomainMatrix

from quartic_folds import TYPES, stream


P = 1009
EXPECTED = (291, 491, 896, 826, 531)


def reduce_mod_p(value):
    num, den = sp.Rational(value).as_numer_denom()
    return int(num)*pow(int(den), -1, P) % P


def data_at(t, n, vec, words):
    """Values, first variation, and quadratic coefficient at one integer t."""
    f = [t**j if j < 5 else 0 for j in range(n+1)]
    v = [sum(x*t**j for j, x in enumerate(p)) for p in vec]
    base, first, second = [], [], []
    for word in words:
        base.append(prod(f[j] for j in word))
        first.append(sum(v[j]*prod(f[l] for c, l in enumerate(word) if c != k)
                         for k, j in enumerate(word)))
        second.append(sum(v[j]*v[h]*prod(f[l] for c, l in enumerate(word)
                                         if c not in (i, k))
                          for k, j in enumerate(word) for i, h in enumerate(word[:k])))
    return f, base, first, second


def check(degrees, expected):
    n = 3+len(degrees)
    values = stream(1)
    vec = [[next(values) for _ in range(5)] for _ in range(n+1)]
    jac, quad, restrictions = [], [], []
    for d in degrees:
        b = 4*d+1
        words = list(combinations_with_replacement(range(n+1), d))
        table = [data_at(t, n, vec, words) for t in range(b)]
        interp = sp.Matrix([[t**j for j in range(b)] for t in range(b)]).inv()
        constraints = sp.Matrix([row[i] for i in (1, 2) for row in table])
        # The Vandermonde determinant is invertible mod P as b < P.
        _, piv = DomainMatrix.from_Matrix(constraints).convert_to(sp.GF(P)).rref()
        assert len(piv) == 2*b
        coeff = sp.Matrix([0 if i in piv else next(values)
                           for i in range(constraints.cols)])
        basis = constraints[:, list(piv)]
        solution = -basis.inv(method="DM")*(constraints*coeff)
        for i, x in zip(piv, solution):
            coeff[i] = x
        assert constraints*coeff == sp.zeros(constraints.rows, 1)
        if d == 2:
            restrictions.append([x for word, x in zip(words, coeff) if max(word) < 5])
        quad.extend(interp*sp.Matrix([row[3] for row in table])*coeff)
        rows = []
        for t, (f, _, _, _) in enumerate(table):
            grad = [0]*(n+1)
            for word, x in zip(words, coeff):
                for i, l in enumerate(word):
                    grad[l] += x*prod(f[j] for j in word[:i]+word[i+1:])
            rows.append([z*t**j for z in grad for j in range(5)])
        jac.extend((interp*sp.Matrix(rows)).tolist())
    matrix = sp.Matrix(jac)
    assert DomainMatrix.from_Matrix(sp.Matrix(restrictions)).rank() == len(restrictions)
    assert matrix*sp.Matrix(sum(vec, [])) == sp.zeros(matrix.rows, 1)
    assert matrix.cols == matrix.rows+4
    psi = DomainMatrix.from_Matrix(matrix.T).to_field().nullspace().to_Matrix().T
    assert psi.cols == 1
    psi = psi / next(x for x in reversed(list(psi)) if x)
    val = (psi.T*sp.Matrix(quad))[0]
    assert val != 0 and reduce_mod_p(val) == expected
    ranks = []
    for s in (1, 2):
        rows, k = [], 0
        for d in degrees:
            rows += [list(psi[k+t:k+t+4*s+1]) for t in range(4*(d-s)+1)]
            k += 4*d+1
        ranks.append(DomainMatrix.from_Matrix(sp.Matrix(rows)).rank())
    assert ranks == [5, min(9, sum(4*(d-2)+1 for d in degrees))]
    print(degrees, 'Q rank', matrix.rows-1, 'nonzero obstruction mod 1009',
          reduce_mod_p(val), 'ranks', ranks)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError("Please enable assertions.")
    assert len(TYPES) == len(EXPECTED)
    for case, value in zip(TYPES, EXPECTED):
        check(case, value)
