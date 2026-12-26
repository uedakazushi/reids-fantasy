"""Enumerate necessary CM fields for the reducible-fibre case of Section 9.

Python >= 3.8, no data files or external packages.  The third entry is the
order of the torsion in the local coinvariants, not its exponent.  The
enumeration uses only the Kodaira table, not a realization of fibre lists.
"""
from math import isqrt


def squarefree_part(n):
    for a in range(2, isqrt(n) + 1):
        while n % (a * a) == 0:
            n //= a * a
    return n


def kodaira_rows():
    # (Euler number, rank of A-1, determinant of root lattice)
    for n in range(1, 25):
        yield n, 1, n  # I_n
    for n in range(19):
        yield n + 6, 2, 4  # I_n^*
    for e, d in [(2, 1), (3, 2), (4, 3), (8, 3), (9, 2), (10, 1)]:
        yield e, 2, d


def possible_products():
    rows = tuple(kodaira_rows())

    def products(start, euler, rank):
        if rank == 0:
            if euler == 0:
                yield 1
            return
        for i in range(start, len(rows)):
            e, r, d = rows[i]
            if e <= euler and r <= rank:
                for rest in products(i, euler - e, rank - r):
                    yield d * rest

    return {d for d in products(0, 24, 6) if d % 4 in (0, 3)}


if __name__ == "__main__":
    products = possible_products()
    fields = sorted({squarefree_part(n) for n in products})
    assert (len(products), min(products), max(products), len(fields)) == (188, 3, 4096, 35)
    print(len(products), "possible products after the congruence test")
    print(len(fields), "squarefree radicands for Q(sqrt(-m))")
    print(*fields)
    # All other nontrivial local monodromies have |D_x| = 1.
    single = {(e, r, d) for e, r, d in kodaira_rows()
              if d > 1 and e - r in (2, 10, 18)}
    assert len(single) == 6
    restricted = sorted({squarefree_part(d) for e, r, d in single})
    assert restricted == [1, 3, 11, 19]
    print("Under the additional assumptions of Corollary 9.11:", *restricted)
