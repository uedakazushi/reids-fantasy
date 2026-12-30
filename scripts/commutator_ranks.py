"""Exhaustive checks for commutator-ranks.tex, Python 3.9+ standard library."""

from functools import lru_cache
from itertools import combinations_with_replacement, product


def word_profiles(counts, boxes):
    """Assign every letter in all ways up to permutation of boxes."""
    states = {((-1, 0),) * boxes}
    for n, count in enumerate(counts, 1):
        for _ in range(count):
            nxt = set()
            for state in states:
                for i, (last, size) in enumerate(state):
                    if last + 2 <= n:
                        changed = state[:i] + ((n, size + 1),) + state[i + 1 :]
                        nxt.add(tuple(sorted(changed)))
            states = nxt
    return {tuple(sorted(size for _, size in state)) for state in states}


def max_letters(counts, boxes):
    a, b = 0, 0
    for count in counts:
        a, b = b, min(b + count, a + boxes)
    return b


def check_limits():
    boxes = 6
    caps = list(combinations_with_replacement(range(5), boxes))
    # Encode all cap vectors dominating a given profile in one bit mask.
    dominant = {
        p: sum(1 << i for i, c in enumerate(caps) if all(x <= y for x, y in zip(p, c)))
        for p in combinations_with_replacement(range(4), boxes)
    }
    tested = 0
    for counts in product(range(3), repeat=6):
        profiles = word_profiles(counts, boxes)
        brute = 0
        for p in profiles:
            brute |= dominant[p]
        total = sum(counts)
        needed = [total - max_letters(counts, r) for r in range(boxes + 1)]
        adjacent = max(sum(counts[i : i + 2]) for i in range(len(counts)))
        assert min(boxes - p.count(0) for p in profiles) == adjacent
        for i, c in enumerate(caps):
            expected = all(sum(c[: boxes - r]) >= d for r, d in enumerate(needed))
            assert expected == bool(brute & (1 << i)), (counts, c)
            tested += 1
    assert tested == 153090
    print("Capacity assignments on six letters:", tested)


# Binary matrices are tuples of columns, each column an integer bit mask.
def add(a, b):
    return tuple(x ^ y for x, y in zip(a, b))


def vector(a, v):
    result = 0
    while v:
        result ^= a[(v & -v).bit_length() - 1]
        v &= v - 1
    return result


def mul(a, b):
    return tuple(vector(a, x) for x in b)


def identity(n):
    return tuple(1 << i for i in range(n))


def rank(a):
    pivots = {}
    for v in a:
        while v:
            i = v.bit_length()
            if i not in pivots:
                pivots[i] = v
                break
            v ^= pivots[i]
    return len(pivots)


def polynomial(f, t):
    unit = identity(len(t))
    ans = (0,) * len(t)
    for c in bin(f)[2:]:
        ans = mul(t, ans)
        if c == "1":
            ans = add(ans, unit)
    return ans


def primary_forms():
    """One matrix of each rational canonical type of dimensions 1 through 3."""
    blocks = [(0,), (1,), (2, 0), (3, 2), (2, 4, 0), (3, 6, 4)]
    # Companion matrices for x^2+x+1, x^3+x+1 and x^3+x^2+1.
    blocks += [(2, 3), (2, 4, 3), (2, 4, 5)]
    for length in (1, 2, 3):
        for parts in combinations_with_replacement(blocks, length):
            if sum(map(len, parts)) <= 3:
                t = ()
                for b in parts:
                    t += tuple(x << len(t) for x in b)
                yield t


def formula(u, v, b):
    """Compute graded ranks on the original spaces, with no choice of Jordan basis."""
    width = 0
    size = 0
    for f in (0b10, 0b11, 0b111, 0b1011, 0b1101):
        deg = f.bit_length() - 1
        x, y = polynomial(f, u), polynomial(f, v)
        xn, yn = identity(len(u)), identity(len(v))
        prev = 0
        for n in range(1, min(len(u), len(v)) // deg + 1):
            xn = mul(x, xn)
            ker = tuple(i for i in range(1 << len(u)) if vector(xn, i) == 0)
            image = mul(yn, mul(b, ker))
            yn = mul(y, yn)
            value = (rank(yn + image) - rank(yn)) * (n % 2)
            assert value % deg == 0
            size += value
            width = max(width, prev + value // deg)
            prev = value // deg
    return width, size


@lru_cache(None)
def scores(v, r):
    span = r
    for _ in range(len(v) - 1):
        span = r + mul(v, span)
    return rank(r), rank(span)


def check_matrices():
    forms = list(primary_forms())
    assert [sum(len(t) == n for t in forms) for n in (1, 2, 3)] == [2, 6, 14]
    checked = entries = 0
    for u, v in product(forms, repeat=2):
        offsets = set()
        intertwiners = []
        for s in product(range(1 << len(v)), repeat=len(u)):
            comm = add(mul(s, u), mul(v, s))
            offsets.add(comm)
            if not any(comm):
                intertwiners.append(s)
        for b in intertwiners:
            possible = {scores(v, add(b, c)) for c in offsets}
            expected = formula(u, v, b)
            assert expected in possible
            assert all(a >= expected[0] and d >= expected[1] for a, d in possible)
            checked += 1
            entries += len(offsets)
    assert (checked, entries) == (3440, 112232)
    print(
        "F_2 pairs, intertwiners, distinct offsets per intertwiner summed:",
        len(forms) ** 2,
        checked,
        entries,
    )


def check_adjacent():
    """F_3, t e0 = e1. Test every subspace of allowed columns."""
    zero, e1, e2 = (0, 0, 0), (0, 1, 0), (0, 0, 1)
    vectors = list(product(range(3), repeat=3))

    def t(a):
        return (0, a[0], 0)

    def plus(a, b, sign=1):
        return tuple((x + sign * y) % 3 for x, y in zip(a, b))

    def extend(w, x):
        return w | {plus(y, x, sign) for y in w for sign in (1, -1)}

    spaces = {frozenset([zero])}
    for x in vectors:
        spaces.update({extend(w, x) for w in spaces})
    assert len(spaces) == 28
    params = []
    for w in spaces:
        stable = extend(w, e1) if any(y[0] for y in w) else w
        params.append((w, e2 in extend(stable, e1), e1 in stable))

    comms, bs = set(), []
    for a in product(vectors, repeat=3):
        c = tuple(plus(y, t(x), -1) for x, y in zip(a, (a[1], zero, zero)))
        comms.add(c)
        if c == (zero, zero, zero):
            bs.append(a)
    tests = 0
    for b in bs:
        possible = [tuple(plus(x, y) for x, y in zip(b, c)) for c in comms]
        for w, good1, good2 in params:
            computed = any(all(x in w for x in r) for r in possible)
            expected = (not b[2][2] or good1) and (not b[0][0] or good2)
            assert expected == computed
            tests += 1
    assert (len(comms), len(bs), tests) == (81, 243, 6804)
    print("F_3 adjacent blocks, fixed column spaces:", tests)


if __name__ == "__main__":
    check_limits()
    check_matrices()
    check_adjacent()
