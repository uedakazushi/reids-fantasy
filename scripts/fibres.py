"""Count contracted labels, certify their clique bound, and extend independent sets."""
from math import comb, lcm
from subprocess import check_output
import sys

import numpy as np
from sympy import Matrix
from sympy.matrices.normalforms import hermite_normal_form

from firstjet import m, h, J, N
from logarithms import orbits, ell
from support import constraints, ellipsoid


def exclude_cliques(edges, target):
    # Vertices are numbered from zero. Each integer bit set records neighbours.
    def search(subset, needed):
        if needed == 0:
            return False
        if subset.bit_count() < needed:
            return True
        # Greedy colouring by independent sets.
        todo = subset
        colours = 0
        order = []
        while todo:
            block = todo
            colours += 1
            while block:
                bit = block & -block
                i = bit.bit_length()-1
                todo ^= bit
                block &= ~(edges[i] | bit)
                order.append((colours, i))
        for col, i in reversed(order):
            if col < needed:
                break
            subset ^= 1 << i
            if not search(subset & edges[i], needed-1):
                return False
        return True

    return search((1 << len(edges))-1, target)


def certificates(C, rhs):
    # Floats only propose dual vectors. All exclusions are checked over integers.
    a = np.asarray(C.tolist(), dtype=float)
    t = np.linalg.solve(a @ a.T, a)
    p = t.T @ a
    w = np.asarray(rhs.tolist(), dtype=float) @ t
    x = v = w
    for i in range(750):
        u = v+w-np.clip(v, -1, 1) @ p
        v, x = u+i/(i+3)*(u-x), u
    return np.rint(10**6*(v @ t.T)).astype(np.int64).tolist()


def fibre_bound(C, D, W):
    t = C.T*(C*C.T).inv()
    d = -D*W.T
    p = t*d
    scale = lcm(*(a.q for a in p))
    pi = [list(map(int, row)) for row in (p*scale).tolist()]
    g = p.T*p
    small = []
    count = 0
    for z, rho in ellipsoid(g, 101):
        if not any(z) or next(x for x in z if x) < 0:
            continue
        count += 1
        z = tuple(map(int, z))
        if sum(abs(sum(i*j for i, j in zip(row, z))) for row in pi) >= rho*scale:
            small.append(z)
    assert (count, len(small)) == (9430, 1171)
    rhs = Matrix(small)*d.T
    y = Matrix(certificates(C, rhs))
    rate = lcm(*(a.q for a in C))
    # Integers of arbitrary size, including for the last row of C.
    lhs = (y*(C*rate)).tolist()
    good = []
    for z, row, r, a in zip(small, lhs, rhs.tolist(), y.tolist()):
        if sum(map(abs, row)) >= rate*sum(i*j for i, j in zip(r, a)):
            good.append(z)
    pool = set(good) | {tuple(-i for i in z) for z in good}
    edges = [0]*len(good)
    for i, x in enumerate(good):
        for j, z in enumerate(good[:i]):
            if tuple(a-b for a, b in zip(x, z)) in pool:
                edges[i] |= 1 << j
                edges[j] |= 1 << i
    size = sum(t.bit_count() for t in edges)//2
    print("Half ellipsoid, first test, dual test, edges:", count, len(small), len(good), size)
    assert (len(good), size) == (542, 23804)
    assert exclude_cliques(edges, 18)
    assert not exclude_cliques(edges, 17)
    return 18


def light_words(path):
    from yukawa import information_sets, ternary_matrix
    data = ''.join(''.join(map(str, x))+'\n'
                   for basis in information_sets(ternary_matrix() % 3) for x in basis)
    dist = list(map(int, check_output([path], input=data.encode()).split()))
    print("Light ternary words, up to sign:", dist)
    assert dist == [0]*12+[1, 0, 2, 0, 1, 9, 21, 31, 45, 40, 9, 12, 29, 66, 172]
    return dist


def binary_weights(C):
    # G has rationally the same row space as C. Work in a basis of its column lattice.
    psi = m[:125, :].T*(orbits[1]-orbits[2])+h*(4*ell[0, :]-ell[1, :])
    G = Matrix.vstack(N[:, J], Matrix([[1]*101]), psi[:, J])
    pivots = list(G.rref()[1])
    assert len(pivots) == 26 and C[:, pivots]*G[:, pivots].inv()*G == C
    B = hermite_normal_form(G).inv()*G
    assert all(a.is_Integer for a in B)

    def span(start):
        masks = [sum(int(B[i, j])%2 << j for j in range(101))
                 for i in range(start, start+13)]
        words = [0]
        for a in masks:
            words += [x ^ a for x in words]
        return np.array([[x % 2**64, x >> 64] for x in words], dtype=np.uint64)

    left, right = span(0), span(13)
    counts = np.zeros(102, dtype=np.int64)
    if not hasattr(np, "bitwise_count"):
        lut = np.array([bin(i).count("1") for i in range(65536)], dtype=np.uint8)
    for i in range(0, len(left), 32):
        xor = left[i:i+32, None, :] ^ right[None, :, :]
        if hasattr(np, "bitwise_count"):
            w = np.bitwise_count(xor).sum(axis=2, dtype=np.int16)
        else:
            w = lut[xor.view(np.uint16)].sum(axis=2, dtype=np.int16)
        counts += np.bincount(w.ravel(), minlength=102)
    assert counts[0] == 1 and sum(counts) == 2**26
    return list(map(int, counts))


def verify(path):
    C, D, W, _ = constraints()
    bound = fibre_bound(C, D, W)
    weights = binary_weights(C)
    lower = []
    for k in range(26):
        total = comb(101, k)
        num, rem = divmod(sum(a*comb(101-w, k) for w, a in enumerate(weights)), 2**(26-k))
        assert rem == 0 and total <= num <= 2*total
        lower.append(2*total-num)
    dist = light_words(path)
    for k, s in enumerate((27, 27, 27, 19, 12), 25):
        r = 30-k
        cost = sum((s-i)*a*comb(101-i, k) for i, a in enumerate(dist[:s]))
        num = lower[-1]*s*((3**r-1)//2)-cost
        den = (k+1)*3**(r-1)
        lower.append((num+den-1)//den)
    total = sum(lower)
    result = (total+bound-1)//bound
    print("Ranks 0 to 25 together, 25 to 30 separately:", sum(lower[:26]), lower[25:])
    print("Augmented, same period, global:", total, result, result+5783540632-596691)
    assert total == 833618927585903906310817


if __name__ == "__main__":
    verify(sys.argv[1])
