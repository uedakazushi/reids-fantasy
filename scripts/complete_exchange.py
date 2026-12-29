"""Checks for sections 18--21 and Theorems 1.5--1.6 of curve-exchange.tex.

Compute the edge transports, the lap traces, and examples with just one
short kernel.  Count with the two sets of torus weights already used for
the quintic.  The proof of the all-length statement is in the paper.
"""
import re
from math import gcd
from pathlib import Path

import sympy as sp

from quintic_exchange import low_counts, test_equivalence, transfer

U = sp.Symbol("u")
I = sp.eye(2)
ROOT = Path(__file__).resolve().parents[1] / "papers"


def models():
    # Two cubics. Values of the linear factors at the vertices are 1 and h_i.
    h = [1, 2, 4, 8, 1]
    cubic = []
    for i in range(4):
        left = sp.Matrix([[1, 1], [U, U+1]]) if i == 0 else I
        slopes = sp.diag(1, sp.Rational(h[i+1], h[i]))
        t = sp.simplify(left.inv()*slopes*left)
        # Divisibility by L_a, evaluated at its root.
        assert sp.simplify(left*t-slopes*left) == sp.zeros(2)
        cubic.append(t)
    yield (3, 3), cubic, [I]*4

    # Two quadrics and a cubic, in the coordinates (b_{i+1},e_3^*).
    b = sp.eye(3)
    frames = [b[:, [(i+1) % 2, 2]] for i in range(4)]
    maps = []
    for i in range(4):
        x, y = b[i % 2, :], b[(i+1) % 2, :]
        middle = b[2, :]+U*y
        here = sp.Matrix.vstack(middle, y)*frames[i]
        nxt = sp.Matrix.vstack(x, middle)*frames[(i+1) % 4]
        maps.append(-nxt.inv()*here)
    assert all(t == sp.Matrix([[-U, -1], [-1, 0]]) for t in maps)
    yield (2, 2, 3), maps, frames

    # Four quadrics. Solve the middle two coefficients at each edge.
    a = sp.Matrix([[1, U], [0, 1]])
    d = sp.Matrix([[1, 0], [1, 1]])
    zero = sp.zeros(2)
    rows = [sp.Matrix.hstack(*pair)
            for pair in ((zero, I), (I, zero), (zero, a), (d, zero))]
    frames = [sp.eye(4)[:, i % 2*2:i % 2*2+2] for i in range(4)]
    maps = []
    for i in range(4):
        j = (i+1) % 4
        assert rows[i]*frames[i] == zero
        maps.append(-(rows[i]*frames[j]).inv()*rows[j]*frames[i])
    assert maps == [-I, -a, -a.inv()*d, -d.inv()]
    yield (2, 2, 2, 2), maps, frames


def check_fold(ds, maps, frames, j, bound=128):
    ts = [t.subs(U, 10) for t in maps]
    v = [sp.Matrix([1, n]) for n in (5, 11, 17, 31)]
    state = v[0]
    kernel = [frames[0]*state]
    for i in range(j):
        state = ts[i]*state
        kernel.append(frames[i+1]*state)
    v[j] = state
    if len(ds) == 3 and j == 3:
        for i in (0, 1):
            assert sp.Matrix.hstack(*kernel[i:i+3]).rank() == 3
    elif len(ds) == 2:
        assert all(sp.Matrix.hstack(x, y).rank() == 2
                   for x, y in zip(kernel, kernel[1:]))
    else:
        assert sp.Matrix.hstack(*kernel).rank() == j+1
    zeros = []
    for i, line in enumerate(v):
        cur = line
        for length in range(1, bound+1):
            cur = ts[(i+length-1) % 4]*cur
            end = v[(i+length) % 4]
            if cur[0]*end[1]-cur[1]*end[0] == 0:
                zeros.append((i, length))
    assert zeros == [(0, j)], (ds, j, zeros)


def check_cubics():
    # A concrete set of four frames in the quintic case.
    diag = sp.diag(2, sp.Rational(1, 2))
    frames = [sp.Matrix([[x, 1], [x*y-(-1)**i, y]])
              for i, (x, y) in enumerate([(3, 4), (1, 5), (7, 9), (3, 5)])]
    frames.append(frames[0]*diag)
    ts = []
    for i in range(4):
        t = frames[i+1]*frames[i].inv()
        assert t.det() == -1 and t[1, 0] != 0
        e = -1/t[1, 0]
        assert t == transfer(t[0, 0]*e, -t[1, 1]*e, e)
        ts.append(t)
    state = sp.Matrix([0, 1])
    for t in ts[:3]:
        state = t*state
        assert state[1] != 0
    assert state[0] == 0
    for i in range(4):
        state = sp.Matrix([0, 1])
        for j in range(1, 129):
            state = ts[(i+j-1) % 4]*state
            assert (state[0] == 0) == ((i, j) == (0, 3))
    # Each (2,4) edge has independently chosen reciprocal eigenvalues.
    maps = [sp.diag(j, sp.Rational(1, j)) for j in range(2, 6)]
    check_fold((2, 4), maps, [I]*4, 3)
    for i in range(4):
        for j in range(4):
            assert not test_equivalence([(i, 3), (j, 8)])
    # Move the cubic to the initial three edges, retain it, subtract it.
    tests = 0
    for d in range(4, 257):
        if gcd(3, d) != 1:
            continue
        for i in range(4):
            length, start = d, i
            while length > 3:
                assert (start+3) % 4 != start
                start, length = (start+3) % 4, length-3
            assert length in (1, 2)
            tests += 1
    print("folds (5),(2,4), and cubic reductions checked:", tests)


def check_counts():
    tex = (ROOT / "curve-exchange.tex").read_text()
    aux = (ROOT / "sections" / "exchange-three.tex").read_text()
    for ds, h in [((5,), 101), ((2, 4), 89), ((3, 3), 73),
                  ((2, 2, 3), 73), ((2, 2, 2, 2), 65)]:
        a, b = low_counts(ds, 7)
        assert (a, b) == low_counts(ds, 11)
        label = '('+','.join(map(str, ds))+')'
        row = f"{label}&N-{h}&{a}&{b}&4&{a+b+h}"
        assert row in re.sub(r'\s+', '', tex), row
        if ds not in [(5,), (2, 4)]:
            assert f"{label}&{a}&{b}&{a+b+h}" in re.sub(r'\s+', '', aux)
        assert 2*len(ds)-ds.count(2) >= 2
        print(f"{label}: {a} lines, {b} conics, N <= {a+b+h}")


if __name__ == "__main__":
    check_counts()
    check_cubics()
    for ds, maps, frames in models():
        lap = sp.prod(reversed(maps))
        assert sp.simplify(lap.det()) == 1
        trace = sp.simplify(lap.trace())
        assert U in trace.free_symbols and abs(trace.subs(U, 10)) > 2
        if len(ds) == 3:
            assert trace == U**4+4*U**2+2
        if len(ds) == 4:
            assert trace == U**2+2
        for j in (1, 2, 3):
            check_fold(ds, maps, frames, j)
        print(ds, "trace", trace, "three kernels checked through 128 edges")
