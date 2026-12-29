"""Reproduce the linear models and the degree operations in sliding-lines.tex.

All matrix and degree tests use exact arithmetic. The all-length result,
passage through a vertex and continuation of the markings use the paper.
"""
from itertools import combinations_with_replacement, product
from math import gcd
from collections import Counter
from fractions import Fraction
import sympy as sp

t = sp.symbols("t")


def check_square(name, left, right, transfers, directions):
    """Equations on edge zero are left*Z0+right*Z1=0.

    directions[i] is the kernel of the joining functional at vertex i.
    """
    assert left.det() != 0 and right.det() != 0
    L, R = [m.subs(t, 0) for m in (left, right)]
    assert L.rank() == R.rank() == 1
    assert L.row_join(R).rank() == 2
    U, V = L.nullspace()[0], R.nullspace()[0]
    assert U.row_join(directions[0]).rank() == 1
    assert V.row_join(directions[1]).rank() == 2
    for g in transfers:
        assert g.det() != 0 and g.det().subs(t, 0) != 0
    # Check all intervals left after cutting at every visit to edge zero.
    for i, start in [(1, V)]+[(j, directions[j]) for j in (1, 2, 3)]:
        v = start
        for k in range(i, 4):
            v = transfers[k-1].subs(t, 0)*v
            assert v.row_join(directions[(k+1) % 4]).det() != 0
    # The graph of one circuit has a finite small eigenvalue and a pole.
    # In the quintic case keep ker(ell_0) invariant by varying b_0.
    loop = -right.inv()*left
    if name == "5":
        b = sp.Symbol("b")
        adjusted = left + sp.Matrix([[0, b], [0, 0]])
        loop = -right.inv()*adjusted
    for g in transfers:
        loop = g*loop
    if name == "5":
        value, = sp.solve(loop[0, 1], b)
        assert sp.limit(value, t, 0) == 0
        loop = sp.simplify(loop.subs(b, value))
        assert loop[0, 1] == 0
    residue = sp.limit(t*loop.trace(), t, 0)
    limit_det = sp.limit(loop.det(), t, 0)
    assert residue.is_finite and residue != 0
    assert limit_det.is_finite and limit_det != 0
    print(name, "det(L),det(R):", sp.factor(left.det()), sp.factor(right.det()),
          "trace residue and determinant limit:", residue, limit_det)


def examples():
    I = sp.eye(2)
    # Quintic: e_0=t, b_0=0, a_0=1.
    g = sp.Matrix([[2, -5], [-1, 2]])
    check_square("5", sp.diag(1, t), sp.Matrix([[0, t], [1, 1]]),
                 [g]*3, [I[:, 1]]*4)
    # Two rows: evaluate the divisibility constraints at the two roots.
    rows = sp.Matrix([[1, -1], [1, -1+t]])
    for name, ratios in (("2,4", [(2, sp.Rational(1, 2))]*4),
                         ("3,3", [(1, 2)]*3+[(1, sp.Rational(1, 8))])):
        maps = [sp.diag(x, y) for x, y in ratios]
        check_square(name, -maps[0]*rows, rows, maps[1:],
                     [sp.Matrix([1, a]) for a in (1, 7, 11, 13)])
    # Cubic row: the two middle coefficients in B(p)*Z.
    e = sp.eye(3)
    K = [e[:, [1-i % 2, 2]] for i in range(4)]
    eqs = []
    for i in range(4):
        x, y = e[i % 2, :], e[1-i % 2, :]
        c = e[2, :]+y if i else t*e[2, :]
        eqs.append((c.col_join(y)*K[i], x.col_join(c)*K[(i+1) % 4]))
    maps = [-b.inv()*a for a, b in eqs[1:]]
    assert maps == [sp.Matrix([[-1, -1], [-1, 0]])]*3
    check_square("2,2,3", *eqs[0], maps,
                 [I[:, 1]]+[sp.Matrix([1, a]) for a in (7, 11, 13)])
    # Two further quadrics: middle coefficients, with the varying K_1.
    e = sp.eye(4)
    B = [e[[1, 2], :], e[3, :].col_join(e[1, :]+t*e[0, :]),
         e[[0, 2], :], e[3, :].col_join(e[0, :]+e[1, :])]
    K = [e[:, [0, 3]], (e[:, 0]-t*e[:, 1]).row_join(e[:, 2]),
         e[:, [1, 3]], (e[:, 0]-e[:, 1]).row_join(e[:, 2])]
    assert all(b*k == sp.zeros(2) for b, k in zip(B, K))
    eqs = [(B[(i+1) % 4]*K[i], B[i]*K[(i+1) % 4]) for i in range(4)]
    maps = [-b.inv()*a for a, b in eqs[1:]]
    z = I[:, 0]
    for i, target in enumerate([-e[:, 3], e[:, 0]-e[:, 1], e[:, 3]]):
        z = maps[i].subs(t, 0)*z
        assert K[(i+2) % 4]*z == target
    check_square("2,2,2,2", *eqs[0], maps,
                 [I[:, 0]]+[sp.Matrix([1, a]) for a in (7, 11, 13)])


def repeated_folds():
    # Independently accumulate the three coefficients by gluing at each cut.
    for lam, nu in [(Fraction(1, 7), Fraction(1, 7)),
                    (Fraction(-2, 11), Fraction(1, 9)),
                    (Fraction(1, 4), Fraction(-1, 13))]:
        A, D, E = 0, 0, 0
        seen = set()
        for j in range(128):
            A = A/nu + lam**(2*j)
            D = D/nu + lam**j
            E = E/nu + 1
            k = j + 1
            coeff = D*D/(A*E)
            base = (1-lam*lam*nu)*(1-nu)/(1-lam*nu)**2
            extra = (1-lam**k)**2*nu**k/((1-(lam*lam*nu)**k)*(1-nu**k))
            assert coeff == base*(1+extra)
            assert coeff not in seen
            seen.add(coeff)
    print("Curvatures: three rational pairs, k=1 through 128, exact and distinct.")


def orbit_sizes():
    for d in range(4, 1025):
        q, r = divmod(d-1, 4)
        visits = [q+int(i < r) for i in range(4)]
        # Count the reachable marked tails for each possible edge carrying J.
        count = 1
        for starts in [(0, 1, 2, 3), (0, 1, 2), (0, 2), (0,)]:
            tails = set(starts) | {(i+1) % 4 for i in starts}
            extra = max(sum(visits[(e-i) % 4] for i in tails) for e in range(4))
            count *= len(starts) + extra
        assert count == (d+3)*(d+2)*(d+1)*(1+2*q+min(2, r))
        if d == 4:
            assert count == 630
    print("Ordered orbit bounds d=4 to 1024 checked.")


def three_marks():
    pts = sp.Matrix([2, 3, 7])
    # Three constants and three smoothing parameters, ordered in pairs.
    conditions = sp.zeros(6)
    k = 0
    for j, tj in enumerate(pts):
        for i, ti in enumerate(pts):
            if i != j:
                conditions[k, 2*j] = 1
                conditions[k, 2*j+1] = 1/(ti-tj)
                k += 1
    determinant = conditions.det()
    print("Three marks:", pts.T, "det:", determinant)
    assert determinant != 0


def reduce_marks(marks):
    """Use actual labels (start mod 4, degree), keeping a set at each step."""
    size = len(marks)
    assert gcd(*(d for _, d in marks)) == 1
    stats = Counter()
    while (a := min(d for _, d in marks if d % 2)) > 1:
        b = max(d for _, d in marks if d % a)
        while True:
            i = min(i for i, d in marks if d == b)
            if (i, a) not in marks:
                j = min(j for j, d in marks if d == a)
                marks.remove((j, a))
                marks.add((i, a))
                stats["move"] += 1
            lo, hi = sorted((a, b))
            assert (i, lo) in marks and (i, hi) in marks
            assert lo % 4 or hi % 4
            dest = ((i+lo) % 4, hi-lo)
            if dest in marks:
                stats["occupied"] += 1
            else:
                marks.remove((i, hi))
                marks.add(dest)
                stats["subtract"] += 1
            assert len(marks) == size
            assert gcd(*(d for _, d in marks)) == 1
            if hi == a or (hi-lo < a and (hi-lo) % 2):
                break
            b = hi-lo
        assert min(d for _, d in marks if d % 2) < a
    assert any(d == 1 for _, d in marks)
    return stats


def degree_tests():
    for length, bound in ((2, 64), (3, 13)):
        n = 0
        stats = Counter()
        for ds in combinations_with_replacement(range(2, bound+1), length):
            if gcd(*ds) > 1:
                continue
            # Fix the initial phase by cyclic symmetry.
            for starts in product(range(4), repeat=length-1):
                marks = list(zip((0,)+starts, ds))
                if len(set(marks)) < length:
                    continue
                stats.update(reduce_marks(set(marks)))
                n += 1
        print("Ordered phase tests", length, bound, n, dict(stats))
    marks = set(product(range(4), range(5, 107)))
    stats = reduce_marks(marks)
    assert stats["occupied"] > 0
    print("Four copies of every degree 5 to 106:", dict(stats))


if __name__ == "__main__":
    examples()
    repeated_folds()
    orbit_sizes()
    three_marks()
    degree_tests()
