"""Exact local and arithmetic checks for algebraic-dimension, section 15."""
from math import factorial, gcd

from sympy import Matrix, Rational, expand, factorint, prod, simplify, symbols


def check_period():
    p, u, x1, x2, y1, y2, h, y, s = symbols("p u x1 x2 y1 y2 h y s", real=True)
    # h denotes Im h. Solve Re and Im of r(A)=0 without using R.
    r1, r2 = Matrix([[p, 1], [u, 0]]).inv() * (
        -s * Matrix([x1 - p*x2 + u*y2, y1 - p*y2 - u*x2]))
    phi = -h + x1*y2 - x2*y1
    R = phi + ((y1-p*y2)**2 + u**2*y2**2)/u
    assert simplify(r1*y1 + r2*y2 + s*(h+y) - s*(y-R)) == 0


def check_inverse_jets(order):
    """Use t = w exp(z G(t)) directly, without inversion by residues."""
    z = symbols("z")
    gamma = (0,) + symbols(f"g1:{order+1}")
    # Coefficients of t(w)^p, G(t(w)) and exp(z G(t(w))).
    powers = [[0]*(order+1) for _ in range(order+1)]
    powers[0][0] = 1
    composed = [0]*(order+1)
    exponential = [1] + [0]*order
    for n in range(1, order+1):
        for p in range(1, n+1):
            powers[p][n] = expand(sum(exponential[j-1]*powers[p-1][n-j]
                                       for j in range(1, n+1)))
        composed[n] = expand(sum(gamma[p]*powers[p][n] for p in range(1, n+1)))
        exponential[n] = expand(z*sum(j*composed[j]*exponential[n-j]
                                      for j in range(1, n+1))/n)
        integral = sum(Rational(p*q, p+q)*gamma[p]*gamma[q]*powers[p+q][n]
                       for p in range(1, n) for q in range(1, n-p+1))
        jet = expand(composed[n] - z*integral)
        assert jet.coeff(z, 0) == gamma[n]
        first = sum(p*p*gamma[p]*gamma[n-p] for p in range(1, n))
        assert expand(n*jet.coeff(z, 1) - first) == 0
        lead = Rational(n)**(n-2)*gamma[1]**n/factorial(n)
        assert jet.coeff(z, n-1) == lead
        assert jet.as_poly(z).degree() == n-1


def check_primitive_counts(limit):
    for a in range(1, limit+1):
        direct = sum(gcd(a, b, j) == 1 for b in range(a) for j in range(a))
        formula = a*a * prod(1 - Rational(1, p*p) for p in factorint(a))
        assert direct == formula, (a, direct, formula)


if __name__ == "__main__":
    check_period()
    check_inverse_jets(7)
    print("Constant, linear and leading inverse-period coefficients verified to order 7.")
    check_primitive_counts(128)
    print("Period identity and primitive residue counts for 1 <= a <= 128 verified.")
