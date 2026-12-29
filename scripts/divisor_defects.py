"""Cross-check Proposition 7.1 of smoothing-divisors.tex on the sextic del Pezzo.

Use Python >= 3.9. No linear algebra of either smoothing is used by h1().
Represent sH - sum m_i E_i by (s, m) and A = -K by (3, (1, 1, 1)).
"""

from itertools import combinations, permutations


def sections(s, m):
    """Degree s monomials whose exponents satisfy all three vanishing orders."""
    if s < 0:
        return 0
    bounds = [s - max(0, v) for v in m]
    if min(bounds) < 0:
        return 0
    a, b, c = sorted(bounds)
    return sum(max(0, min(b, s - x) - max(0, s - x - c) + 1) for x in range(a + 1))


def h1(s, m):
    euler = 1 + (s * (s + 3) - sum(v * (v + 1) for v in m)) // 2
    value = sections(s, m) + sections(-s - 3, [-v - 1 for v in m]) - euler
    assert value >= 0
    return value


def length(s, m):
    # Outside this range the divisor or its Serre dual is nef: it has
    # nonnegative intersections with the six (-1)-curves. Then use Kodaira.
    intersections = list(m) + [s - a - b for a, b in combinations(m, 2)]
    return sum(
        h1(s + 3 * n, [v + n for v in m])
        for n in range(-max(intersections), -min(intersections))
    )


def first_defect(a, b, c):
    assert a <= b <= c
    return sum(
        max(b - a + 1 - 2 * r, 0) * max(c - a + 1 - 2 * r, 0)
        for r in range(1, c - a + 1)
    )


def binomial(v):
    return max(0, v) * max(0, v - 1) // 2


def second_defect(m):
    return sum(
        3 * binomial(t + 1) - binomial(3 * t - m + 2) for t in range(1, m // 2)
    ) + (binomial((m + 1) // 2) if m % 2 else 0)


def main():
    first = set()
    total = 0
    for c in range(33):
        for b in range(c + 1):
            excess = length(b + c, (0, b, c))
            total += 1
            assert excess == first_defect(0, b, c) + first_defect(-c, -b, 0)
            if not excess:
                first.update(permutations((0, b, c)))
    second = set()
    for m in range(-64, 65):
        excess = length(m, (0, 0, 0))
        assert excess == 2 * second_defect(abs(m))
        if not excess:
            second.add(m)
    assert len(first) == 13 and second == {-2, -1, 0, 1, 2}
    assert first_defect(0, 2, 2) == 1 and first_defect(-2, -2, 0) == 0
    print(f"First sweep: {total} ordered triples up to permutation and shift.")
    print("Second sweep: 129 signed multiples of H.")
    print(f"MCM classes within the tested ranges: {len(first)}, {len(second)}.")


if __name__ == "__main__":
    main()
