"""Exact local and arithmetic checks for algebraic-dimension, section 15."""
from math import gcd

from sympy import Matrix, Rational, factorint, prod, simplify, symbols


def check_period():
    p, u, x1, x2, y1, y2, h, y, s = symbols("p u x1 x2 y1 y2 h y s", real=True)
    # h denotes Im h. Solve Re and Im of r(A)=0 without using R.
    r1, r2 = Matrix([[p, 1], [u, 0]]).inv() * (
        -s * Matrix([x1 - p*x2 + u*y2, y1 - p*y2 - u*x2]))
    phi = -h + x1*y2 - x2*y1
    R = phi + ((y1-p*y2)**2 + u**2*y2**2)/u
    assert simplify(r1*y1 + r2*y2 + s*(h+y) - s*(y-R)) == 0


def check_primitive_counts(limit):
    for a in range(1, limit+1):
        direct = sum(gcd(a, b, j) == 1 for b in range(a) for j in range(a))
        formula = a*a * prod(1 - Rational(1, p*p) for p in factorint(a))
        assert direct == formula, (a, direct, formula)


if __name__ == "__main__":
    check_period()
    check_primitive_counts(128)
    print("Period identity and primitive residue counts for 1 <= a <= 128 verified.")
