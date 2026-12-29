"""Two-degree quintic test for period-cones.tex. Python 3, exact rationals."""
from fractions import Fraction as F
from itertools import combinations, combinations_with_replacement
from math import factorial, prod


def weights(plane, degree):
    return [sum(m) for m in combinations_with_replacement(plane, degree)]


def fixed_points(chars):
    """Top Chern integrals on Gr(2,5) and P(Sym^2 U*) over Gr(3,5)."""
    lines = conics = F(0)
    for dim in (2, 3):
        for plane in combinations(chars, dim):
            tangent = prod(x-y for x in plane for y in chars if y not in plane)
            numer = prod(weights(plane, 5))
            if dim == 2:
                lines += F(numer, tangent)
            else:
                quadrics = weights(plane, 2)
                assert len(set(quadrics)) == 6
                for a in quadrics:
                    fiber = prod(b-a for b in quadrics if b != a)
                    sub = prod(a+b for b in weights(plane, 3))
                    conics += F(numer, tangent * fiber * sub)
    return lines, conics


def harmonic(n):
    return sum(F(1, k) for k in range(1, n+1))


def b_periods():
    """Use the Frobenius solutions to order x^2 and then change to q."""
    a, b = [F(factorial(5*j), factorial(j)**5) for j in (1, 2)]
    # log(q/x) = u x + v x^2
    u = 5*a*(harmonic(5)-harmonic(1))
    v = 5*b*(harmonic(10)-harmonic(2))-a*u
    # Denominator (1-5^5 x) I0^2 (d log q / d log x)^3
    t = 5**5
    d1 = -t+2*a+3*u
    d2 = a*a+2*b+6*v+3*u*u+6*a*u-t*(2*a+3*u)
    return -5*d1, 5*(d1*d1-d2+u*d1)


if __name__ == "__main__":
    n1, n2 = fixed_points((1, 2, 4, 8, 16))
    assert (n1, n2) == fixed_points((1, 3, 9, 27, 81))
    y1, y2 = b_periods()
    assert (n1, n2) == (2875, 609250)
    assert (y1, y2) == (n1, n1 + 8*n2)
    assert (y1, (y2-y1)/8) == (n1, n2)
    print(f"n1={n1}, n2={n2}, Yukawa=5+{y1}q+{y2}q^2+O(q^3)")
