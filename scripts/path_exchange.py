"""Checks for the exchange of paths on a square in curve-exchange.tex.

Requires SymPy.  The infinite-length arguments in the paper use density,
an exact second-order recurrence, and connectivity of an infinite graph.
Finite enumerations below are additional checks, not substitutes for them.
"""
from collections import deque
from itertools import combinations, product
from functools import reduce
from math import gcd
from pathlib import Path
import re
import sympy as sp


def matrix(e, a=1, b=0):
    # Edge data P=ST(S^2+eST+T^2), A=aS^2T+bST^2, B=S^3+T^3.
    # The coefficients are those of S^3T,S^2T^2,ST^3 after elimination
    # of W via W(1,0)=-s and W(0,1)=-t.
    return sp.Matrix([[1, a, 0, e, -1], [e, b, a, 1, 1], [1, 0, b, -1, e]])


def transfer(M):
    # Free variables (s, Z_left); solve for (l, t, Z_right).
    return -(M[:, [0, 4, 2]].inv()*M[:, [3, 1]])[1:, :]


def response(M, rhs):
    return -(M[:, :3].inv()*sp.Matrix(rhs))[1:, :]


def dominance():
    e = sp.symbols('e:4')
    k = sp.symbols('k:4')
    v = [e[i-1]**2+e[i] for i in range(4)]
    w = [-(e[i]+1) for i in range(4)]
    M = matrix(e[0])
    assert sp.simplify(transfer(M)-sp.Matrix([
        [1, 1/(e[0]+1)], [(e[0]+1)*(e[0]-2), e[0]-1]])).is_zero_matrix
    assert response(M, [0, 1, 0]) == sp.Matrix([0, -1])
    # All four congruence invariants and the eight original entries.
    ratios = sp.Matrix([w[i]**2/(v[i]*v[(i+1) % 4]) for i in range(4)])
    entry = sp.Matrix([k[i]**2*v[i] for i in range(4)] +
                      [k[i]*k[(i+1) % 4]*w[i] for i in range(4)])
    base = {**dict.fromkeys(e, 2), **dict.fromkeys(k, 1)}
    d4 = ratios.jacobian(e).subs(base).det()
    d8 = entry.jacobian(e+k).subs(base).det()
    assert d4 == -sp.Rational(5, 6912) and d8 == -19440
    print('Two Jacobian determinants', d4, d8)


def folds():
    # A line acquiring a second solution.
    e = sp.Symbol('e')
    A = matrix(e, 1, 2)
    F = A.subs(e, sp.Rational(5, 2))
    assert A[:, :3].det() == 5-2*e
    u = sp.Matrix([1, -1, -sp.Rational(1, 2)])
    v = sp.Matrix([[2, -1, sp.Rational(1, 2)]])
    assert (F[:, :3]*u).is_zero_matrix and (v*F[:, :3]).is_zero_matrix
    assert (v*sp.Matrix([1, 1, sp.Rational(1, 4)]))[0] == sp.Rational(9, 8)
    D = transfer(F)
    M = transfer(matrix(3))
    assert D[0, 1] == 0 and D[0, 0] > 0 and min(M*D) > 0
    # A conic acquiring a second solution.
    C = transfer(matrix(-9))
    assert (C*M)[0, 1] == 0
    assert (C*M)[0, 0] == sp.Rational(1, 2)
    assert sp.simplify((transfer(matrix(e))*M)[0, 1]-(e+9)/(4*(e+1))) == 0
    assert response(matrix(3), [16, 64, 64])[1] == 128
    tex = (Path(__file__).resolve().parents[1] /
           'papers/sections/exchange-paths.tex').read_text(encoding='utf-8')
    table = tex.split(r'\begin{array}{c|rrrr|rrrr}')[1].split(r'\end{array}')[0]
    rows = [list(map(int, re.findall(r'-?\d+', row)))
            for row in table.splitlines() if '&' in row]
    assert len(rows) == 4
    for P, label, critical in ((D, 'line', (0, 1)), (C, 'conic', (3, 2))):
        trace = (M**3*P).trace()
        print(label, 'transfer', P, 'one lap trace', trace)
        assert trace > 2
        for i in range(4):
            prod = sp.eye(2)
            y = []
            for d in range(1, 17):
                prod = (M if (i+d-1) % 4 else P)*prod
                y.append(prod[0, 1])
                assert bool(y[-1] == 0) == ((i, d) == critical)
            for j in range(4):
                assert abs(y[j+4]) > abs(y[j]) and y[j]*y[j+4] >= 0
                assert y[j+8] == trace*y[j+4]-y[j]
            if label == 'conic':
                assert [i, *(8*z for z in y[:8])] == rows[i]
            print('  start', i, 'first eight', *y[:8])


def triples(limit):
    # Generic recurrence in an eigenbasis, specialized over Q.  After
    # multiplication by lambda^k each row has no denominators.
    lam = 31
    points = (2, 3, 5, 7)
    seen = {}
    for start in range(4):
        for j, h in combinations(range(start+1, start+limit+1), 2):
            pos = [start, j, h]
            if len({i % 4 for i in pos}) == 1:
                continue
            rows = [(points[i % 4]*lam**(2*(i//4)), lam**(i//4)) for i in pos]
            eq = [0]*4
            for a in range(3):
                coeff = rows[(a+1) % 3][0] - rows[(a+2) % 3][0]
                assert coeff != 0
                eq[pos[a] % 4] += coeff*rows[a][1]
            div = reduce(gcd, eq)
            if next(x for x in eq if x) < 0:
                div = -div
            normalized = tuple(x//div for x in eq)
            assert normalized not in seen, (seen.get(normalized), pos)
            seen[normalized] = pos
    assert len(seen) == 4*(limit*(limit-1)//2 - (limit//4)*(limit//4-1)//2)
    print('Distinct three-point conditions up to span', limit, len(seen))


def moves():
    # Vertices (start,length) with length in [3,5], four starts.
    V = list(product(range(4), range(3, 6)))
    edges = [(i, j) for i, (a, n) in enumerate(V)
             for j, (b, m) in enumerate(V) if m == n+1 and (b-a) % 4 in (0, 3)]
    seen = set()
    for size in range(len(V)+1):
        q = deque([(1 << size)-1])
        while q:
            mask = q.popleft()
            if mask in seen:
                continue
            assert mask.bit_count() == size
            seen.add(mask)
            for i, j in edges:
                if ((mask >> i) ^ (mask >> j)) & 1:
                    q.append(mask ^ (1 << i) ^ (1 << j))
    assert len(seen) == 2**len(V)
    print('All', len(seen), 'subsets connected at fixed size in degrees 3-5.')


if __name__ == '__main__':
    dominance()
    folds()
    triples(80)
    moves()
