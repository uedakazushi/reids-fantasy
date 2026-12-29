"""Check the counts and parity in point-monodromy.tex (Python >= 3.9).

Göttsche--Pandharipande, alg-geom/9611012, Theorem 3.6, R(m).
The second index records multiplicity at a single blow-up center.
"""

from math import comb


def choose(n, i):
    return comb(n, i) if 0 <= i <= n else 0


def invariants(bound):
    counts = {(1, 0): 1, (1, 1): 1, (1, 2): 0}
    for d in range(2, bound + 1):
        for a in range(3):
            k = 3*d - a - 4
            total = 0
            for e in range(1, d):
                f = d - e
                for b in range(a + 1):
                    c = a - b
                    if b > e or c > f:
                        continue
                    r = 3*e - b - 1
                    factor = e*f*choose(k, r-1) - e*e*choose(k, r)
                    total += counts[e, b]*counts[f, c]*(e*f-b*c)*factor
            counts[d, a] = total
    return counts


def main():
    bound = 45
    numbers = invariants(bound)
    print("degree   through 3d-1 points   with prescribed node")
    for d in range(1, bound + 1):
        n, m = numbers[d, 0], numbers[d, 2]
        assert n == numbers[d, 1]
        assert (n % 2 == 1) == (d <= 2)
        assert (m % 2 == 1) == (d == 3)
        if d <= 7:
            print(f"{d:6}   {n:20}   {m:20}")
    assert [numbers[d, 0] for d in range(1, 7)] == [1, 1, 12, 620, 87304, 26312976]
    assert [numbers[d, 2] for d in range(1, 5)] == [0, 0, 1, 96]
    for d, w in enumerate((1, 1, 8, 240), 1):
        assert (numbers[d, 0]-w) % 4 == 0
    print(f"Verified equalities and parities up to degree {bound}.")


if __name__ == "__main__":
    main()
