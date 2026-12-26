"""Exact coordinates for the second elliptic pencil in Q(zeta_15)."""
from itertools import combinations, permutations
from sympy import Poly, QQ, cyclotomic_poly, symbols
from specialization import point

t = symbols('t')
# Reduce polynomials in a primitive fifteenth root. All equalities are exact.
modulus = Poly(cyclotomic_poly(15, t), t, domain=QQ)
root = Poly(t, t, domain=QQ)
one = root**0


def powers():
    p = [one]
    for _ in range(14):
        p.append((p[-1]*root) % modulus)
    return p


def check():
    power = powers()
    w, z = power[5], power[3]
    ids = [42, 44, 108, 107, 116, 117, 38, 39]
    labels = 'ABCDEFGH'
    coordinates = {i: [power[3*j] for j in point(i)]
                   for i in ids + [47, 48, 111, 113]}

    def coplanar(items):
        s = 0*one
        for perm in permutations(range(4)):
            k = sum(point(i)[j] for i, j in zip(items, perm))
            inv = sum(x > y for j, y in enumerate(perm) for x in perm[:j])
            s += (-1)**inv * power[3*(k % 5)]
        return s.is_zero

    assert all(sum((a*b for a,b in zip(coordinates[i], coordinates[j])),
                   0*one) % modulus != 0*one for i,j in combinations(ids, 2))
    planes = [''.join(labels[ids.index(i)] for i in group)
              for group in combinations(ids, 4) if coplanar(group)]
    assert planes == ['ABCD','ABEF','ABGH','ACEG','BDFH','CDEF','CDGH','EFGH']

    def linear(i):
        a,b,c,d,e = coordinates[i]
        return (b+w*c+w**2*d) % modulus

    q = (linear(47)*linear(39).invert(modulus)) % modulus
    expected = [w**2*q, w**2, w*q, w**2, w, w**2*q, w, q]
    for i, y in zip(ids+[47,48,111,113], expected+[one,w*q,q,one]):
        ref = 47 if point(i)[0] == 1 else 113
        assert (y*linear(i)-linear(ref)) % modulus == 0*one
    assert (q**4-q**3-9*q*q-q+one) % modulus == 0*one
    assert ((q*q+one)+(one+3*(z+z**4))*q) % modulus == 0*one
    print('Eight conics, two component coordinates and quartic unit verified.')


if __name__ == '__main__':
    check()
