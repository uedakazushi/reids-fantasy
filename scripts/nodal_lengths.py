"""Check the cyclic lengths and the two differential identities in nodal-lengths.tex."""

from itertools import combinations, product


def block_data(length, heights, k):
    """Use d(t^h v)=t^k u as an extension relation. Return the elementary divisors."""
    if len(heights) == 1:
        (h,) = heights
        return h + length - k, k
    g, h = heights
    return h + length - k, g + k


def relation_orders(length, heights, exponents):
    """Smith orders of the presentation, from minors of a matrix with only monomials.

    Columns are u, x_1, ...; each row after the first has entries only
    in column zero and on its own diagonal. Every minor has at most
    one nonzero term. Infinite order is represented by absence.
    """
    rows = [{0: length}]
    for i, (h, k) in enumerate(zip(heights, exponents), 1):
        rows.append({0: k, i: h})
    values = [0]
    for r in range(1, len(rows) + 1):
        terms = (
            sum(row[c] for row, c in zip(selected, cols))
            for selected in combinations(rows, r)
            for cols in product(*selected)
            if len(set(cols)) == r
        )
        values.append(min(terms))
    return tuple(values[j] - values[j - 1] for j in range(len(rows), 0, -1))


def check_table(limit):
    total = kept = 0
    for h, length in product(range(1, limit + 1), repeat=2):
        for g in range(h):
            heights = (g, h) if g else (h,)
            for k in range(int(g > 0), min(h - g, length)):
                exponents = (0, k) if g else (k,)
                total += 1
                p, q = block_data(length, heights, k)
                assert relation_orders(length, heights, exponents) == (p, q) + (0,) * (
                    len(heights) - 1
                )
                # f_h and the projected coefficients of kappa(u).
                z = tuple(r - a - 1 for r, a in zip(heights, exponents))
                c = max(r - v for r, v in zip(heights, z))
                assert c == k + 1
                for i, (r, a) in enumerate(zip(heights, exponents)):
                    for j, (s, v) in enumerate(zip(heights, z)):
                        if i == j:
                            assert a + v == r - 1
                        else:
                            assert a + v >= min(r, s)
                # Work at every n until all kernels have stabilized.
                for n in range(1, p + 2):
                    image_order = min(
                        a + max(0, n - r) for r, a in zip(heights, exponents)
                    )
                    dim = sum(min(n, r) for r in heights) + min(n, length, image_order)
                    assert dim == min(n, p) + min(n, q)
                    if n <= length:
                        # f_n(t^(L-n) kappa(u)), with unit factors set to one.
                        image = {}
                        for r, a, v in zip(heights, exponents, z):
                            power = length - n + v
                            assert power >= max(0, r - n)
                            degree = power - max(0, r - n) + a + max(0, n - r)
                            if degree < n:
                                image[degree] = image.get(degree, 0) + r
                        assert image == (
                            {} if n < length else {length - 1: sum(heights)}
                        )
                compatible = q <= length and c <= max(1, length - q)
                assert compatible == (length >= g + 2 * k + 1)
                if compatible:
                    kept += 1
                    assert p > length and sum(heights) == p + q - length
                    if q:
                        assert length >= q + 2 and p >= q + 3
    print(
        "One or two cyclic summands, algebraic and Lie-compatible tables:", total, kept
    )


def check_vanishing(limit):
    cases = 0
    for h, length in product(range(1, limit + 1), repeat=2):
        for d in range(h):
            m = h - d
            for a in range(max(0, h - length), h):
                for b in range(min(m, length)):
                    if not (a + b == h - 1 if d == 0 else a + b >= m):
                        continue
                    for n in range(1, length - max(1, d) + 1):
                        power = length - n + a
                        assert power >= max(d, h - n)
                        result = power - d - max(m - n, 0) + max(n - m, 0) + b
                        assert result == length - h + a + b and result >= n
                        cases += 1
    print("Projections of the composite on a thickening:", cases)


if __name__ == "__main__":
    check_table(24)
    check_vanishing(18)
    for minimum, expected in ((25, 5), (4152067083387459, 519008385423434)):
        assert 8 * (expected - 2) < minimum <= 8 * (expected - 1)
    print("Nine ends with vanishing relative differential:", 5, 519008385423434)
