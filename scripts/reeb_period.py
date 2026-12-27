"""Exact local and arithmetic checks for algebraic-dimension, section 15."""
from collections import Counter
from math import factorial, gcd

from sympy import Matrix, Rational, expand, factorint, prod, simplify, solve, symbols


def check_period():
    p, u, x1, x2, y1, y2, h, y, s = symbols("p u x1 x2 y1 y2 h y s", real=True)
    # h denotes Im h. Solve Re and Im of r(A)=0 without using R.
    r1, r2 = Matrix([[p, 1], [u, 0]]).inv() * (
        -s * Matrix([x1 - p*x2 + u*y2, y1 - p*y2 - u*x2]))
    phi = -h + x1*y2 - x2*y1
    R = phi + ((y1-p*y2)**2 + u**2*y2**2)/u
    assert simplify(r1*y1 + r2*y2 + s*(h+y) - s*(y-R)) == 0


def check_period_hessian():
    """In the frame (r,e1,e2), d2P = Im(c U tensor U), U=(0,tau,1)."""
    p, t, re, im, d, P, l1, l2 = symbols("p t c_re c_im D P l1 l2", real=True)
    H = Matrix([[0, 0, 0],
                [0, (p*p-t*t)*im + 2*p*t*re, p*im+t*re],
                [0, p*im+t*re, im]])
    grad = Matrix([P, l1, l2])
    determinant = (d*H + d**2*grad*grad.T).det()
    assert expand(determinant + d**4*P**2*t**2*(re**2+im**2)) == 0

    # Recover the slope and the constant phase from the first two modes.
    A, Dh, J, Ch, delta = symbols("A Dh J Ch delta", nonzero=True)
    D, C, z, V = symbols("D C z V")
    # V = U_0 * gamma'_1 / gamma_1, with U_0 not necessarily of norm one.
    solutions = solve([D-Dh*A*V, D-Dh*J*V**2, A*C-J*Ch,
                       D*C-Dh*(A*Ch+z*delta/2)], [D, C, z, V], dict=True)
    assert {tuple(s[t] for t in (D, C, z, V)) for s in solutions if s[D] != 0} == {
        (Dh*A**2/J, J*Ch/A, 0, A/J)}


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


def check_additive_energy():
    """Test the local density and the ordered count on formal mirror pairs."""
    for p in (2, 3, 5, 7, 11, 13, 17, 19):
        count = sum(sum(gcd(a, b, j, p) == 1
                        for a in range(p) for b in range(p))**2
                    for j in range(p))
        assert count == p**5 - 2*p**2 + 1
    for sizes in ((1,), (2,), (0, 3, 1), (4, 2, 3, 1), (5, 0, 1, 5, 2)):
        # Widely spaced powers encode independent centers exactly.
        values = []
        for j, n in enumerate(sizes, 1):
            for _ in range(n):
                center = 100**(len(values)//2 + 1)
                values.extend((center-j, center+j))
        sums = Counter(a+b for a in values for b in values)
        total = sum(m*m for m in sums.values())
        N = len(values)
        assert total - (2*N*N-N) == 4*sum(n*(n-1) for n in sizes)


if __name__ == "__main__":
    check_period()
    check_period_hessian()
    print("Bordered determinant and Fourier scaling identities verified.")
    check_inverse_jets(7)
    print("Constant, linear and leading inverse-period coefficients verified to order 7.")
    check_primitive_counts(128)
    print("Period identity and primitive residue counts for 1 <= a <= 128 verified.")
    check_additive_energy()
    print("Local factors through p=19 and ordered mirror-pair counts verified.")
