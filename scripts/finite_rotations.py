"""Local identities and finite checks for finite-rotations.tex. Run with Python 3 and SymPy."""

from itertools import combinations_with_replacement, permutations
from fractions import Fraction
from collections import Counter
from sympy import Matrix, I, eye, symbols, simplify, sqrt, zeros


def signatures(nmax):
    found = {}
    for sig in combinations_with_replacement(range(2, nmax + 1), 3):
        area = sum(Fraction(1, a) for a in sig) - 1
        if area > 0:
            found[sig] = 2 / area
    expected = {(2, 2, n): 2*n for n in range(2, nmax + 1)}
    expected.update({(2, 3, 3): 12, (2, 3, 4): 24, (2, 3, 5): 60})
    assert found == expected
    return len(found)


def six_points():
    # First four coordinates in the basis [e_i+e_4] of even vectors modulo ones.
    def coordinates(i, j):
        bits = [(a == i) ^ (a == j) for a in range(6)]
        return tuple(int(x ^ bits[5]) for x in bits[:4])
    images = set()
    forms = [[int(i != j) for j in range(4)] for i in range(4)]
    triples = Counter()
    for s in permutations(range(6)):
        cols = tuple(coordinates(s[i], s[4]) for i in range(4))
        images.add(cols)
        for i, x in enumerate(cols):
            for j, y in enumerate(cols):
                assert sum(a*b for a,b in zip(x,y)) % 2 == (sum(x)*sum(y) + forms[i][j]) % 2
        if any(s[i] != i for i in range(6)) and all(s[s[s[i]]] == i for i in range(6)):
            fixed = sum(s[i] == i for i in range(6))
            vectors = [u for u in range(16) if all(
                sum(((u >> i) & 1)*cols[i][j] for i in range(4)) % 2 == (u >> j) & 1
                for j in range(4))]
            triples[(fixed,len(vectors))] += 1
    assert len(images) == 720 and triples == {(3,4):40,(0,1):40}
    return len(images), triples


def neck():
    # b -> conjugate(a cross b) is antilinear. Test the identity before normalizing a.
    x,y,z = symbols('x y z', complex=True)
    a = Matrix([x,y,z])
    cross = Matrix([[0,-z,y],[z,0,-x],[-y,x,0]])
    assert cross.conjugate()*cross == a*a.H - (a.H*a)[0]*eye(3)
    assert (a.H*cross.conjugate()).expand() == zeros(1,3)
    # Infinitesimal SO(3)-equivariance for a basis of so(3).
    for i in range(3):
        u = eye(3).col(i)
        gen = Matrix.hstack(*(u.cross(eye(3).col(j)) for j in range(3)))
        assert gen*cross-cross*gen == Matrix.hstack(
            *((gen*a).cross(eye(3).col(j)) for j in range(3)))


def lefschetz():
    x = symbols('x')
    for l in ((-1+I*sqrt(3))/2,(-1-I*sqrt(3))/2):
        at_point = (1-l)**(-3)
        # Dual normal Chern characters modulo x^2.
        b, c = l*(1-x), (1+x)/l
        for j, num, expected in [(0,1,0), (1,1+b+c,1/l)]:
            on_curve = (num/((1-b)*(1-c))).diff(x).subs(x,0)
            assert simplify((3*l)**j*at_point + on_curve - expected) == 0
    v = symbols('v', nonzero=True)
    w = -1/v
    contribution = lambda a,b: 1/(2*(1-a)*(1-b))
    assert simplify(contribution(v,w)-contribution(-1/v,-1/w)) == 0
    assert simplify(contribution(v,w)+contribution(1/v,1/w)) == 0


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError("Please enable assertions.")
    print('spherical triples of orders at most 60:', signatures(60))
    print('six-point images and order-three counts (fixed points, invariant vectors):', six_points())
    neck()
    lefschetz()
    print('neck identities and local Lefschetz contributions checked')
