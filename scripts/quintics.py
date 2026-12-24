"""Recompute the two tables of projective inputs in Section 5 over Z."""
from itertools import combinations_with_replacement as ordered
from pathlib import Path
import re
from sympy import Poly, discriminant, prod, symbols

sections = Path(__file__).resolve().parents[1] / "papers" / "sections"


def rows(name, n):
    source = (sections / name).read_text()
    pattern = r"^\s*" + r"\s*&\s*".join([r"(-?\d+)"] * n) + r"(?:\\\\)?\s*$"
    return re.findall(pattern, source, re.M)


def split_table():
    h, x = symbols("h x")
    for s in range(2, 6):
        seq = list(ordered(range(6-s), s))
        for a in seq:
            for b in seq:
                if b[0] or sum(a) + sum(b) != 5-s:
                    continue
                d = tuple(1+i for i in a)
                num = prod(1+i*h for i in d)
                den = prod(1-j*h for j in b)
                c = Poly((num/den).series(h, 0, 5).removeO(), h)
                assert c.nth(1) == 5
                e, f, g = (c.nth(i) for i in (2, 3, 4))
                r = e**2-5*f
                delta = discriminant(5*x**3+3*e*x**2+3*f*x+g, x)
                yield ("".join(map(str, d)), "".join(map(str, b)),
                       str(r), str(102-r), str(delta))


det = list(split_table())
assert sorted(rows("determinants.tex", 5)) == sorted(det)
assert len(set((r, delta) for _, _, r, _, delta in det)) == len(det) == 14
planes = []
for m in range(2, 5):
    r = 16*m - m*(m-1)//2
    planes.append(tuple(map(str, (m, r, m+1, 101+m-r))))
assert rows("planes.tex", 4) == planes
types = [(1, 101, 0)] + [(2, int(k), int(r)) for _, _, r, k, _ in det]
types += [(int(p), int(k), int(r)) for _, r, p, k in planes]
assert len({(p, k) for p, k, _ in types}) == 12
assert all(1+k+(r+2)-p == 103 for p, k, r in types)
print("18 inputs, 12 Betti pairs, N=103 for each")
