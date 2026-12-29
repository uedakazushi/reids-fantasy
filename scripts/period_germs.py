"""Identity and lattice checks for period-germs.tex.  All arithmetic is exact."""
from math import gcd
from itertools import product
import sympy as s

T = s.symbols('t', positive=True)
J2 = s.Matrix([[0, 1], [-1, 0]])
Q = s.Matrix([[0, 0, 0, 1], [0, 0, 1, 0], [0, -1, 0, 0], [-1, 0, 0, 0]])
E41 = s.eye(4)[:, 3]*s.eye(4)[0, :]


def normal_form():
    # Basis (w, w-bar, u, v) extended over C. Formal jet, arbitrary k.
    a, b, c, k = s.symbols('a b c k')
    z = a*T+b*T**2+c*T**5
    P = k/(2*s.pi)*s.integrate(z/T, (T, 0, T))
    J = -k/(2*s.pi)*s.integrate(s.expand(z**2)/T, (T, 0, T))
    Y = k*s.log(T)/(2*s.pi*s.I)
    F = s.Matrix([1, J, 0, s.I*P])
    G = s.Matrix([0, P, 1, Y])
    W = F+z*G
    Q0 = s.diag(-s.I*J2, -J2)
    assert s.simplify(F.diff(T)+z*G.diff(T)) == s.zeros(4, 1)
    assert s.simplify((F.T*Q0*G)[0]) == 0
    yukawa = (W.T*Q0*W.diff(T, 3))[0]
    assert s.simplify(2*s.pi*s.I*T*yukawa-k*z.diff(T)**2) == 0
    y = Y+s.I*P/z
    assert s.simplify((z*y).diff(T)-Y*z.diff(T)) == 0
    assert s.simplify((J+z*P).diff(T)-s.I*z**2*y.diff(T)) == 0


def matrix(R, p, shift):
    """Induce R on the split plane and u -> u+shift*v. Order f,e1,e2,-v."""
    b = p-R*p
    M = s.eye(4)
    M[1:3, 0], M[1:3, 1:3] = b, R
    M[3, 0] = (b.T*J2*p)[0]-shift
    M[3, 1:3] = -b.T*J2*R
    return M


def eisenstein_example():
    i = s.I
    tau = (1+i*s.sqrt(3))/2
    R = s.Matrix([[0, -1], [1, -1]])
    p = s.Matrix([2, 1])/3
    v = -s.eye(4)[:, 3]
    u = s.Matrix([1, *p, 0])
    w = s.Matrix([0, 1, tau, p[1]-p[0]*tau])/s.root(3, 4)
    M = matrix(R, p, s.Rational(1, 3))
    assert M == s.Matrix([[1, 0, 0, 0], [1, 0, -1, 0], [0, 1, -1, 0], [0, -1, 1, 1]])
    assert M.T*Q*M == Q and M**3 == s.eye(4)-E41
    assert s.simplify(i*(w.T*Q*w.conjugate())[0]) == 1
    assert s.simplify(M*w+tau*w) == s.zeros(4, 1)
    assert M*u == u+v/3
    S = M*(s.eye(4)+E41/3)
    assert S**3 == s.eye(4) and S != s.eye(4)
    # Published finite part (5.29), and an integral monodromy of order-six type.
    assert -S == s.Matrix([[-1, 0, 0, 0], [-1, 0, 1, 0], [0, -1, 1, 0],
                           [-s.Rational(1, 3), 1, -1, -1]])
    assert (-M)**6 == s.eye(4)-2*E41
    t, y = s.symbols('t y')

    def omega(t, y):
        return w+t*u+(t**2/(4*s.pi))*w.conjugate()+t*(y+i/(2*s.pi))*v
    # zeta=tau**2 and zeta**(-1)=-tau.
    assert s.simplify(M*omega(t, y)+tau*omega(t*tau**2, y+s.Rational(1, 3))) == s.zeros(4, 1)
    C = s.Matrix([[1, 0], [-1, 1]])
    assert C*p == s.Matrix([2, -1])/3
    assert (C*R*C.inv()) == s.Matrix([[-1, -1], [1, 0]])


def fixed_groups():
    """All fixed points for each order and each choice of primitive eigenvalue."""
    counts = {}
    tests = 0
    for n, trace in [(2, -2), (3, -1), (4, 0), (6, 1)]:
        R0 = -s.eye(2) if n == 2 else s.Matrix([[0, -1], [1, trace]])
        for m in range(1, n):
            if gcd(n, m) != 1:
                continue
            R = R0**m
            fixed = []
            for x, y in product(range(n), repeat=2):
                p = s.Matrix([x, y])/n
                if all(z.is_Integer for z in p-R*p):
                    fixed.append(p)
            counts[n, m] = len(fixed)
            assert len(fixed) == (s.eye(2)-R).det()
            for p in fixed:
                target = 0 if p.is_zero_matrix else {2: 0, 3: m, 4: 2}[n]
                for K in range(1, 2*n+1):
                    M = matrix(R, p, s.Rational(K, n))
                    assert M.T*Q*M == Q and M**n == s.eye(4)-K*E41
                    assert all(z.is_Integer for z in M) == (K % n == target)
                    tests += 1
    return counts, tests


def contact(k1, z1, k2, z2, shift, phase):
    """Puiseux orders on all branches t2**k2 = exp(2*pi*i*shift)*t1**k1."""
    l = s.ilcm(k1, k2)
    orders = []
    for j in range(k2):
        xi = s.exp(2*s.pi*s.I*(shift+j)/s.Integer(k2))
        diff = z2.subs(T, xi*T**(l//k2))-phase*z1.subs(T, T**(l//k1))
        poly = s.Poly(s.expand_complex(diff).expand(), T)
        orders.append(s.oo if poly.is_zero else min(u[0] for u in poly.monoms())/s.Integer(l))
    return orders


if __name__ == '__main__':
    normal_form()
    eisenstein_example()
    groups, number = fixed_groups()
    print('Horizontal equations, Yukawa, example (6.1) and fixed groups:', groups)
    print('Checks of the integral congruence table:', number)
    assert contact(2, T+T**3, 4, T**2+T**6, 0, 1) == [s.oo, s.Rational(1, 2)]*2
    assert max(contact(2, T+T**3, 4, T**2+T**8, 0, 1)) == s.Rational(3, 2)
    assert contact(245, T, 1, T, 0, 1) == [s.Rational(1, 245)]
    assert contact(1, T, 1, T, s.Rational(1, 3), s.exp(2*s.pi*s.I/3)) == [s.oo]
    print('Puiseux tests passed.')
