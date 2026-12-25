"""§5. Complete intersections singular along a line. Python 3, no dependencies."""
from collections import defaultdict
from fractions import Fraction
from itertools import combinations
from math import comb, factorial

# Degrees -> (h, Grassmann integral, lines meeting A, disjoint lines)
EXPECTED = {
    (5,): (101, 2875, 186, 2439),
    (2, 4): (89, 1280, 72, 1104),
    (3, 3): (73, 1053, 76, 885),
    (2, 2, 3): (73, 720, 40, 624),
    (2, 2, 2, 2): (65, 512, 34, 436),
}


def product_of_forms(factors):
    """Expand the product of a*x + b*y + c*z for each (a,b,c)."""
    terms = {(0, 0, 0): 1}
    for a, b, c in factors:
        expanded = defaultdict(int)
        for (i, j, k), coeff in terms.items():
            expanded[i + 1, j, k] += a * coeff
            expanded[i, j + 1, k] += b * coeff
            expanded[i, j, k + 1] += c * coeff
        terms = expanded
    return terms


def hilbert(degrees, n, t):
    return sum((-1)**i * comb(n + t - sum(part), n)
               for i in range(len(degrees) + 1)
               for part in combinations(degrees, i) if sum(part) <= t)


def flag_integral(n, a, b, j):
    """Integrate h^a t^b B^j on the blown-up flag variety."""
    assert a + b + j == n
    if j == 0:
        return {0: -1, 1: 1}.get(a, 0)
    # On B = P^1 x P^(n-2), t=-h, B=-h-eta.
    return (-1)**(b + j - 1) * comb(j - 1, n - 2)


def compute(degrees):
    n, k = len(degrees) + 3, degrees[-1]
    assert sum(degrees) == n + 1
    h = sum(hilbert(degrees, n, d) for d in degrees) - (n + 1)**2 + 1
    grassmann = [(i, d - i, 0) for d in degrees for i in range(d + 1)]
    g = product_of_forms(grassmann + [(1, -1, 0)])[n, n - 1, 0]
    flag = []
    scale, correction = 1, Fraction(-k)
    for index, d in enumerate(degrees):
        mult = 2 if index == len(degrees) - 1 else 1
        flag.extend((d - i, i, -mult) for i in range(mult, d + 1))
        scale *= factorial(d)
        correction += sum(Fraction(d - i, i) for i in range(1, d + 1))
    tau = sum(c * flag_integral(n, *powers)
              for powers, c in product_of_forms(flag).items())
    assert tau == scale * correction + 2**(k - 1)
    return h, g, tau, g - 2 * tau - 2**(k + 1)


if __name__ == "__main__":
    lower, upper = [], []
    print("degrees   h  g  tau  s   N_min  N_max  lines_for_103")
    for degrees, expected in EXPECTED.items():
        result = compute(degrees)
        assert result == expected, (degrees, result)
        h, g, tau, s = result
        lower.append(h + 2)
        upper.append(h + s)
        print(degrees, h, g, tau, s, h + 2, h + s, 103 - h)
    assert (max(lower), min(upper)) == (103, 501)
    # Bidegree (2,4) on P^1 x P^3, 16 vertical and two horizontal lines.
    h = 3 * comb(7, 3) - 1 - 3 - 15
    vertical = 4**3 - 2**3
    assert (h, vertical, h + 1 + 16 + 2 - 2) == (86, 56, 103)
