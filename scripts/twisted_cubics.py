"""Exact checks for twisted-cubics.tex.

Ellingsrud--Strømme, alg-geom/9411005v1, Props. 3.1 and 3.8--3.11.
Use the actual Hilbert scheme, including the non-CM fixed points.
No stable-map multiple-cover subtraction is used.
"""
from collections import Counter
from fractions import Fraction
from itertools import combinations, combinations_with_replacement, permutations
from math import comb, prod
from pathlib import Path
import re

from quintic_exchange import low_counts

TYPES = {(5,): (101, 317206375), (2, 4): (89, 15655168), (3, 3): (73, 6424326),
         (2, 2, 3): (73, 1611504), (2, 2, 2, 2): (65, 416256)}
GENS = [('01', '12', '23'), ('01', '12', '02'), ('01', '22', '02'),
        ('00', '01', '11')] + [('00', '01', '02', m) for m in ('123', '122', '223', '222')]
CUBIC = ('111', '112', '113', '122', '123', '222', '223')


def ideals():
    for case, gens in enumerate(GENS):
        found = set()
        for p in permutations(range(4)):
            ideal = tuple(sorted(tuple(sorted(p[int(i)] for i in m)) for m in gens))
            if ideal not in found:
                found.add(ideal)
                yield case, p, ideal
        assert len(found) == (12, 4, 24, 6, 12, 24, 24, 24)[case]


def fiber_weights(w, case, p, ideal):
    def wt(m):
        return sum(w[i] for i in m)

    if case < 4:
        # F is the kernel of E ⊗ S_1 -> S_3.  Count duplicate monomials.
        e = list(map(wt, ideal))
        all3 = [tuple(sorted(m+(i,))) for m in ideal for i in range(4)]
        f = list(map(wt, (Counter(all3)-Counter(set(all3))).elements()))
        assert len(f) == 2
        t = Counter(x+a-y for x in e for y in f for a in w)
        t[0] += 1
        t.subtract(x-y for v in (e, f) for x in v for y in v)
        assert min(t.values()) >= 0
        result = list(t.elements())
    else:
        v = [w[i] for i in p]
        mu = wt(next(m for m in ideal if len(m) == 3))
        b = [sum(v[int(i)] for i in m) for m in CUBIC]
        b.remove(mu)
        result = ([x-v[0] for x in v[1:]] + [x-v[3] for x in v[1:3]] +
                  [x-mu for x in b] + [mu-sum(v[:3])])
    assert len(result) == 12 and 0 not in result
    return result


def basis(ideal, d):
    avoid = [Counter(m) for m in ideal]
    keep = [m for m in combinations_with_replacement(range(4), d)
            if all(not (g <= Counter(m)) for g in avoid)]
    assert len(keep) == 3*d+1
    return keep


def count(ds, base):
    n = 3+len(ds)
    weights = [base**i for i in range(n+1)]
    value = Fraction()
    for case, p, ideal in ideals():
        sections = [m for d in ds for m in basis(ideal, d)]
        for subset in combinations(weights, 4):
            gr = [x-y for x in subset for y in weights if y not in subset]
            tangent = gr + fiber_weights(subset, case, p, ideal)
            assert len(tangent) == len(sections) == 4*n
            value += Fraction(prod(sum(subset[i] for i in m) for m in sections), prod(tangent))
    return value


def dimensions(ds):
    r, q = len(ds), ds.count(2)
    # C not contained in H. m=len(C∩H), s=len(C∩Δ).
    for m in range(4):
        if r == 1 and m < 3:
            continue
        for s in range(m+1):
            cost = (r-1)*m+2*s
            loss = r*s+q*max(0, m-s-1)
            if cost == 0:
                assert loss == 0
            else:
                assert cost > loss, (ds, m, s)
    # A twisted cubic inside H.
    for s in range(7):
        free = 6 if s == 6 else 12-min(s, 3)
        assert 16-s > free and 2*min(8, 10-s) > free
    # A line or another nondegenerate cubic in the span of a ramified cubic.
    for s in range(3):
        codim = sum(a+1-s for a in ds)-(4-s)-(q if s == 0 else 0)
        assert codim >= 2, (ds, s, codim)
    if r <= 2:
        for s in range(6):
            rank = sum(min(2*(3*a-5), 3*a+1-s) if a >= 3 else 2 for a in ds)
            assert rank >= 12-s+2
    else:
        assert (q-1)*2 >= 2


def main():
    tex = (Path(__file__).resolve().parents[1]/'papers'/'twisted-cubics.tex')
    for ds, (h, expected) in TYPES.items():
        dimensions(ds)
        lines, conics = low_counts(ds, 7)
        a, b = count(ds, 7), count(ds, 11)
        assert a == b == expected
        nmax = a+lines+conics+h
        label = '('+','.join(map(str, ds))+')'
        row = f'{label}&{h}&{lines}&{conics}&{a}&{nmax}'
        print(row, '  fixed points:', 130*comb(len(ds)+4, 4), flush=True)
        if tex.is_file():
            assert row in re.sub(r'\s+', '', tex.read_text())


if __name__ == '__main__':
    main()
