"""Integral invariants of the 97-node small resolutions. Python 3, no packages.

Symmetric matrices use entries 11,12,13,22,23,33. The two invariants in
frame are basis independent. We test integrality of all isometries
between colliding inputs, and all possible nonidentity stabilizers.
"""
from collections import Counter
from itertools import product


def forms(n):
    a, b, c, d, e, f = n
    # The slices T(e_i,-,-) and the functional -p1/4, in H,L,D.
    return (((5-d-e, 11, 1-d, 13, 5, -3-d),
             (11, 13, 5, 8-a-b-8*c, 9+b+4*c, -1-b-2*c),
             (1-d, 5, -3-d, 9+b+4*c, -1-b-2*c, -7+b+c-d+f)),
            (25+d+e, 28+a+b+2*c, 13-b-c+d-f))


def adj(t):
    a, b, c, d, e, f = t
    return d*f-e*e, c*e-b*f, b*e-c*d, a*f-c*c, b*c-a*e, a*d-b*b


def quad(t, v):
    a, b, c, d, e, f = t
    x, y, z = v
    return a*x*x + d*y*y + f*z*z + 2*(b*x*y + c*x*z + e*y*z)


def frame(T, L):
    values = [quad(adj(t), L) for t in T]

    def polar(i, j):
        s = tuple(a+b for a, b in zip(T[i], T[j]))
        return quad(adj(s), L) - values[i] - values[j]

    B = 2*values[0], polar(0, 1), polar(0, 2), 2*values[1], polar(1, 2), 2*values[2]
    A = adj(B)
    key = dot(B[:3], A[:3]), quad(A, L)
    e = times(A, L)
    P = tuple(quad(t, e) for t in T)
    w = cross(L, P)
    Q = times(B, w)
    return key, (L, P, Q), dot(w, Q), sum(x*quad(t, w) for t, x in zip(T, w))


def dot(x, y):
    return sum(a*b for a, b in zip(x, y))


def cross(u, v):
    a, b, c = u
    x, y, z = v
    return b*z-c*y, c*x-a*z, a*y-b*x


def times(t, v):
    a, b, c, d, e, f = t
    x, y, z = v
    return a*x+b*y+c*z, b*x+d*y+e*z, c*x+e*y+f*z


def auxiliary(T):
    # Polarize 6 det(T(x,-,-)) by third finite differences.
    def h(*indices):
        t = tuple(map(sum, zip(*(T[i] for i in indices))))
        return dot(t[:3], adj(t)[:3])

    def mixed(i, j, k):
        return h(i, j, k)-h(i, j)-h(i, k)-h(j, k)+h(i)+h(j)+h(k)

    ij = ((0, 0), (0, 1), (0, 2), (1, 1), (1, 2), (2, 2))
    return tuple(tuple(6*a+mixed(i, j, k) for (j, k), a in zip(ij, row))
                 for i, row in enumerate(T))


def data(n):
    T, L = forms(n)
    key, C, det, value = frame(T, L)
    if det:
        return key, C, value, False
    _, C, det, value = frame(auxiliary(T), L)
    assert det
    return key, C, value, True


def integral(source, target, sign):
    # target^{-1} diag(1,1,sign) source
    u, v, w = target
    columns = cross(v, w), cross(w, u), cross(u, v)
    det = dot(u, columns[0])
    return all((a*x+b*y+sign*c*z) % det == 0
               for a, b, c in zip(*columns) for x, y, z in zip(*source))


def main():
    groups = {}
    collisions = reflections = fallback = 0
    for n in product(*(range(k+1) for k in (40, 12, 1, 40, 1, 3))):
        key, C, value, extra = data(n)
        fallback += extra
        if not value:
            reflections += 1
            assert not integral(C, C, -1), n
        group = groups.setdefault(key, [])
        for m in group:
            _, D, _, _ = data(m)
            collisions += 1
            for sign in (1, -1):
                assert not integral(C, D, sign), (n, m, sign)
        group.append(n)
    sizes = Counter(map(len, groups.values()))
    print('group sizes and frequencies', dict(sorted(sizes.items())))
    print('auxiliary cubics, unordered pairs, reflections', fallback, collisions, reflections)
    assert sizes == {1: 347998, 2: 784, 3: 2, 4: 19}
    assert (fallback, collisions, reflections) == (51, 904, 111)
    print('inequivalent inputs with trivial stabilizer:', sum(map(len, groups.values())))


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError("Run without -O to enable the certificate checks.")
    main()
