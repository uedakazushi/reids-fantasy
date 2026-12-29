"""Line/conic counts and the square on a quintic, curve-exchange.tex.

The fixed point sums are taken on Grassmannians and the bundle of plane
quadrics.  No multiple-cover contribution is subtracted.  Uses SymPy.
"""
from fractions import Fraction
from itertools import combinations, combinations_with_replacement
from math import gcd, prod
from collections import defaultdict
from pathlib import Path
import re

import sympy as sp


def low_counts(degrees, base):
    # x are weights of the coordinate functions, dual to the vector space.
    x = [base**i for i in range(4 + len(degrees))]
    line = conic = Fraction(0)
    for k in (2, 3):
        for I in combinations(x, k):
            den = prod(a-b for a in I for b in x if b not in I)
            if k == 2:
                num = prod(sum(m) for d in degrees for m in
                           combinations_with_replacement(I, d))
                line += Fraction(num, den)
            else:
                pairs = list(combinations_with_replacement(I, 2))
                for q in pairs:
                    vertical = prod(sum(v)-sum(q) for v in pairs if v != q)
                    num = 1
                    for d in degrees:
                        for m in combinations_with_replacement(I, d):
                            if any(m.count(t) < q.count(t) for t in q):
                                num *= sum(m)
                    conic += Fraction(num, den*vertical)
    assert line.denominator == conic.denominator == 1
    return int(line), int(conic)


def transfer(a, b, e=1):
    return sp.Matrix([[a, a*b-e**2], [-1, -b]]) / e


def edge():
    S, T, a, b, e, s, t = sp.symbols('S T a b e s t')
    variables = l0, l1, r0, r1, zl, zr = sp.symbols('l0 l1 r0 r1 zl zr')
    F = (T**3*(T*(l0*S+l1*T) + s*S**2) + S**3*(S*(r0*S+r1*T) + t*T**2)
         + (zl*S+zr*T)*(a*S**3*T+e*S**2*T**2+b*S*T**3))
    coeff = sp.Matrix([sp.expand(F).coeff(T, j).coeff(S, 5-j) for j in range(6)])
    M = coeff.jacobian(variables)
    assert sp.simplify(M.det() - (e**2-a*b)) == 0
    assert coeff[2:4, :] == sp.Matrix([t+e*zl+a*zr, s+b*zl+e*zr])
    response = sp.solve(list(coeff), variables)
    assert sp.simplify(response[zl]-(a*s-e*t)/(e**2-a*b)) == 0
    assert sp.simplify(response[zr]-(b*t-e*s)/(e**2-a*b)) == 0
    solve = sp.solve(list(coeff), (l0, l1, r0, r1, t, zr))
    assert sp.simplify(sp.Matrix([solve[t], solve[zr]]) -
                       transfer(a, b, e)*sp.Matrix([s, zl])).is_zero_matrix
    # Congruence invariants are free, via an involution of triples.
    delta = e**2-a*b
    f = sp.Matrix([a, b, e])/delta
    assert sp.simplify(f/(f[2]**2-f[0]*f[1]) - sp.Matrix([a, b, e])).is_zero_matrix
    assert transfer(a, b, e).det().simplify() == -1
    print("Edge determinant", sp.factor(M.det()), "and transfer", transfer(a, b, e))


def folds():
    A = sp.Matrix([[1, 1], [1, 1]])
    assert A.rank() == 1
    assert (A*sp.Matrix([1, -1])).is_zero_matrix
    # z^2*S^2*T: coefficients of S^3*T^2 and S^2*T^3.
    def correction(l, r):
        return sp.Matrix([2*l*r, r**2])
    assert (sp.Matrix([[1, -1]])*correction(1, -1))[0] == -3
    M = transfer(2, -2)
    D = transfer(1, 1)
    C = transfer(2, 3)
    b = sp.symbols('b')
    assert sp.expand((transfer(2, b)*M)[0, 1]) == 4*b-12
    ordinary = sp.Matrix([[1, 2], [-2, 1]])
    special = sp.Matrix([[1, 2], [3, 1]])
    Z = -ordinary.inv()*sp.Matrix([1, 0])
    V = -special.inv()*sp.Matrix([0, 1])
    assert Z[1] == V[0] == -sp.Rational(2, 5)
    assert (-ordinary.inv()*sp.Matrix([0, 1]))[1] == -sp.Rational(1, 5)
    assert (-ordinary.inv()*correction(*Z))[1] == -sp.Rational(12, 125)
    print('Conic kernel', tuple(Z), tuple(V), 'change', -sp.Rational(12, 125))
    for E, critical, trace in ((D, (0, 1), 85), (C, (3, 2), -38)):
        assert (M**3*E).trace() == trace
        print('Fold', critical, 'lap trace', trace)
        for i in range(4):
            U = sp.eye(2)
            vals = []
            for j in range(16):
                U = (E if (i+j) % 4 == 0 else M)*U
                y = U[0, 1]
                vals.append(y)
                assert bool(y == 0) == ((i, j+1) == critical)
            for j in range(4):
                assert abs(vals[j+4]) > abs(vals[j])
            for j in range(8):
                assert vals[j+8] == trace*vals[j+4]-vals[j]
            print('  ', i, *vals[:8])


def test_equivalence(paths):
    """Does the lifted 4-periodic graph relate two integers at distance 1 or 2?"""
    graph = defaultdict(list)
    for i, d in paths:
        j = (i+d) % 4
        graph[i].append((j, d))
        graph[j].append((i, -d))
    seen = set()
    for root in graph:
        if root in seen:
            continue
        x = {root: 0}
        todo = [root]
        g = 0
        while todo:
            i = todo.pop()
            for j, d in graph[i]:
                if j not in x:
                    x[j] = x[i]+d
                    todo.append(j)
                g = gcd(g, x[i]+d-x[j])
        seen.update(x)
        assert g % 4 == 0
        for a, b in combinations(x.values(), 2):
            if g == 0:
                if abs(a-b) in (1, 2):
                    return True
            elif (a-b) % g in (1, 2, g-1, g-2):
                return True
    return False


def explore_swaps(k, start_bound, bound):
    """Directly search swaps of triangles, independently of the gain test."""
    # Index d>=1, i in Z/4 as 4*(d-1)+i.
    steps = defaultdict(list)
    for i in range(4):
        for a in range(1, bound):
            for b in range(1, bound-a+1):
                if a % 4 == 0 and b % 4 == 0:
                    continue
                triple = (4*a-4+i, 4*b-4+(i+a) % 4, 4*(a+b)-4+i)
                assert len(set(triple)) == 3
                for z in triple:
                    pair = tuple(sorted(t for t in triple if t != z))
                    steps[pair].append(z)
    seen = {}
    total = pos = 0
    for initial in combinations(range(8, 4*start_bound), k):
        if initial not in seen:
            todo = [initial]
            component = {initial}
            ok = False
            while todo:
                state = todo.pop()
                if state[0] < 8:
                    ok = True
                    break
                for pair in combinations(state, 2):
                    for z in steps.get(pair, ()):
                        if z in state:
                            continue
                        for old in pair:
                            new = tuple(sorted(z if x == old else x for x in state))
                            if new in seen:
                                ok = seen[new]
                                if ok:
                                    break
                            elif new not in component:
                                component.add(new)
                                todo.append(new)
                        if ok:
                            break
                    if ok:
                        break
                if ok:
                    break
            seen.update(dict.fromkeys(component, ok))
        labels = [(i % 4, 1+i//4) for i in initial]
        expected = test_equivalence(labels)
        assert seen[initial] == expected, (labels, expected)
        pos += int(expected)
        total += 1
    print("Swap test: size", k, "through", start_bound, "with cap", bound,
          "low degree reachable", pos, "of", total)
    return pos, total


def verify_tex():
    src = (Path(__file__).resolve().parents[1] /
           'papers/sections/exchange-quintic.tex').read_text(encoding='utf-8')
    raw = src.split(r'\begin{array}{c|r|rrrr|rrrr}')[1].split(r'\end{array}')[0]
    lines = [list(map(int, re.findall(r'-?\d+', line))) for line in
             raw.splitlines() if '&' in line and 'i&' not in line]
    assert len(lines) == 8
    for j, row in enumerate(lines):
        i = j % 4
        M = transfer(2, -2)
        A = transfer(1, 1) if j < 4 else transfer(2, 3)
        result = [i]
        for d in range(1, 9):
            U = sp.prod(A if (i+h) % 4 == 0 else M for h in reversed(range(d)))
            result.append(U[0, 1])
        assert result == row
    print("All 64 transfer entries agree with the TeX table.")


if __name__ == '__main__':
    edge()
    folds()
    for ds in ((5,), (2, 4), (3, 3), (2, 2, 3), (2, 2, 2, 2)):
        counts = low_counts(ds, 7)
        assert counts == low_counts(ds, 11)
        print(ds, *counts)
        if ds == (5,):
            assert counts == (2875, 609250)
            assert sum(counts) + 101 == 612226
    verify_tex()
    explore_swaps(2, 32, 96)
    explore_swaps(3, 8, 32)
