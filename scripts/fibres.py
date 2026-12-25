"""Partition by the contracted coefficients, then bound the number of parts per germ."""
from math import comb

import numpy as np
from sympy import Matrix
from sympy.matrices.normalforms import hermite_normal_form

from firstjet import m, h, J, N
from logarithms import orbits, ell
from support import constraints, ellipsoid


def fibre_bound(C, D, W):
    G = W*D.T*(C*C.T).inv()*D*W.T
    rows = sorted((rho, z) for z, rho in ellipsoid(G, 41)
                  if any(z) and next(x for x in z if x) > 0)
    assert len(rows) == len(set(rho for rho, z in rows)) == 120
    # Use a basis defined by the quadratic form itself, up to signs.
    indices = [1, 4, 12, 9, 20, 72, 11, 21, 116, 90]
    V = Matrix.hstack(*(rows[i][1] for i in indices))
    assert abs(V.det()) == 1
    diags = (V.T*G*V).LDLdecomposition(hermitian=False)[1].diagonal()
    # Unit of squared distance 1/200, translation mesh on [0,1/2] of step 1/400.
    scale = 200
    cap = 101*scale//4
    f = np.ones(cap+1, dtype=np.int64)
    bounds = []
    for d in diags:
        assert d*25 > 101
        stage = np.zeros_like(f)
        for u in range(scale):
            g = np.zeros_like(f)
            for n in range(-2, 3):
                dist = max(0, 2*scale*n-u-1, u-2*scale*n)
                cost = int(d.p*dist**2//(4*scale*d.q))
                if cost <= cap:
                    g[cost:] += f[:cap+1-cost]
            stage = np.maximum(stage, g)
        f = stage
        bounds.append(int(f[-1]))
    print("Successive fibre bounds:", bounds)
    assert bounds == [3, 7, 11, 18, 38, 62, 80, 115, 115, 122]
    return bounds[-1]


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


def verify():
    C, D, W, _ = constraints()
    bound = fibre_bound(C, D, W)
    weights = binary_weights(C)
    lower = []
    for k in range(26):
        total = comb(101, k)
        num, rem = divmod(sum(a*comb(101-w, k) for w, a in enumerate(weights)), 2**(26-k))
        assert rem == 0 and total <= num <= 2*total
        lower.append(2*total-num)
    # The five generalized weight bounds are checked by yukawa.py.
    for k, d in enumerate((27, 26, 24, 19, 12), 25):
        lower.append((d*lower[-1]+k)//(k+1))
    total = sum(lower)
    result = (total+bound-1)//bound
    print("Ranks 0 to 25 together, 25 to 30 separately:", sum(lower[:26]), lower[25:])
    print("Augmented, same period, global:", total, result, result+5783540632-596691)
    assert total == 419015070507361457142240


if __name__ == "__main__":
    verify()
