"""Symbolic checks of trace identities for period-covers.tex §3.

Requires SymPy. All identities are polynomial over Q. Geometric
hypotheses such as definiteness and the order of a loop are used in
the proof, not inferred from the checks.
"""
from sympy import Matrix, symbols, eye, zeros, diag, expand, trace


def zero(x):
    if isinstance(x, Matrix):
        assert all(expand(t) == 0 for t in x)
    else:
        assert expand(x) == 0


def fricke():
    # Cayley-Hamilton identity for three traceless 2-by-2 matrices.
    a, b, c, d, e, f, g, h, i = symbols('a b c d e f g h i')
    A = Matrix([[a, b], [c, -a]])
    B = Matrix([[d, e], [f, -d]])
    C = Matrix([[g, h], [i, -g]])
    M = [A, B, C]
    gram = Matrix(3, 3, lambda i, j: -trace(M[i]*M[j])/2)
    zero(trace(A*B*C)**2 - 4*gram.det())
    zero(B*A*B - trace(A*B)*B - B.det()*A)
    print("Three half-turns: Gram determinant and change of generators.")


def split():
    a, b, c, d, e = symbols('a b c d e')
    L = Matrix([[a, b], [c, e]])
    M = L.adjugate()
    t = symbols('t')
    B = diag(eye(2), Matrix([[0, -1], [1, t]]))
    D = Matrix.vstack(Matrix.hstack(-d*eye(2), M),
                      Matrix.hstack(L, d*eye(2)))
    zero(D**2 - (d**2+L.det())*eye(4))
    P = B*D
    zero(trace(P) - (t-2)*d)
    zero(trace(P**2) - (2*t*L.det()+t**2*d**2))
    zero((P**2-B-D*B*D+eye(4)).subs(d, 0)
         - (L.det()-1)*(B-eye(4)))
    print("Split involution and a fixed plane: block traces and congruence.")


def twist():
    """Diagonalize the separating loop and keep both signs of the angles."""
    from sympy import cancel
    a, b, c, l, r, s = symbols('a b c l r s', nonzero=True)
    x, d = l+1/l, l-1/l
    p, u = (x+a)/d, (x*b+2*c)/(2*d)
    t, h = p**2/r, (1+u**2-b**2/4)/s
    tau = Matrix([[1+p, r], [-t, 1-p]])
    beta = Matrix([[b/2-u, s], [-h, b/2+u]])
    sigma = -diag(l, 1/l)
    gamma = beta.adjugate()*sigma.adjugate()
    for y in (tau.det()-1, beta.det()-1, trace(sigma.adjugate()*tau)-a,
              trace(gamma)-c, trace(gamma*sigma)-b, gamma[0, 1]-l*s,
              gamma[1, 0]+h/l, s*h*d**2-x**2+4-b**2-c**2-x*b*c,
              b-trace(tau*beta)-2*p*u-r*h-t*s,
              (s*h*d**2)/(x+2)-(x-2+b*c+(b-c)**2/(x+2))):
        assert cancel(y) == 0
    print("Second arc: diagonalization, translation step and square root.")


def rotations():
    from sympy import sqrt, Rational as R
    x, y, z, t, d = symbols("x y z t d")
    L = Matrix([[x, y], [z, t]])
    cases = [(sqrt(2)/2, -sqrt(2)/2, -R(1,2), 0, -2+2*d**2+trace(L.T*L)),
             ((sqrt(5)-1)/4, -(sqrt(5)+1)/4, -sqrt(5)/4, -1,
              -1+sqrt(5)*trace(L.T*L)/2),
             (R(1,2), -R(1,2), -R(3,4), -2, -1-d**2+3*trace(L.T*L)/2)]
    for u, v, prod, tr2, target in cases:
        a = symbols("a", nonzero=True)
        R1, R2 = Matrix([[u, -a], [a, u]]), Matrix([[v, -prod/a], [prod/a, v]])
        val = d**2*tr2+2*trace(R1*L*R2*L.adjugate())
        zero(val-target-4*u*v*(L.det()-1+d**2))
        zero((1-u**2)*(1-v**2)-prod**2)
    print("Orders 4,5,6: two rotation planes with opposite sines.")


def cyclic(f, g):
    # Darboux basis from a cyclic vector on the Lagrangian plane.
    return Matrix([[0, 0, 0, -1], [1, 0, 0, f],
                   [0, 1, f, -g], [0, 0, 1, 0]])


def short_traces():
    a, b, c, d, e, k = symbols('a b c d e k')
    J = zeros(2).row_join(-eye(2)).col_join(eye(2).row_join(zeros(2)))
    D = Matrix([[-e, c, 0, -b], [a, e, b, 0],
                [0, -d, -e, a], [d, 0, c, e]])
    scalar = a*c-b*d+e**2
    zero(D.T*J - J*D)
    zero(D**2 - scalar*eye(4))
    v = Matrix(symbols('v:4'))
    w = D*v

    def Q(u, z):
        return (u.T*J*z)[0]

    def wedge(A):
        return (trace(A)**2-trace(A*A))/2

    def invol(expr):
        zero(expand(expr).as_poly(e).rem((scalar-1).as_poly(e)).as_expr())

    zero(Q(v, w))
    T = eye(4) + k*v*v.T*J
    for f, g in ((0, 0), (-1, 1), (0, 1)):
        B = cyclic(f, g)
        zero(B.T*J*B-J)
        P = B*D
        U = P*T
        zero(2*k*Q(v, U**2*v) - trace(U**2)+trace(P**2)-(trace(U)-trace(P))**2)
        p, q, r, s = Q(v, B*v), Q(v, B*w), Q(w, B*v), Q(w, B*w)
        u = sum(Q(t, (f*B-B**2)*t) for t in (v, w))
        invol(Q(v, (P+D*B)**2*v)-trace(P)*(q+r)-f*(p+s))
        invol(Q(v, P**2*v)+Q(w, P**2*w)-trace(P)*(q+r)-u)
        minus = P*(eye(4)-k*w*w.T*J)
        plus = B*(eye(4)+k*(v*v.T+w*w.T)*J)
        invol(trace(minus)-trace(U)+k*(q+r))
        invol(wedge(minus)-wedge(U)-k*u)
        zero(wedge(plus)-g-k*u-k**2*(p*s-q*r))
    print("All three spectra: both exterior traces and the determinant.")


def compression():
    f, g, x, y, z = symbols("f g x y z")
    a, b, c, l, k = symbols('a b c l k')
    B = cyclic(f, g)
    Q = Matrix.vstack(zeros(2).row_join(-eye(2)), eye(2).row_join(zeros(2)))
    zero(B.T*Q*B - Q)
    zero(B**4-f*B**3+g*B**2-f*B+eye(4))
    d = Matrix([[a, b], [c, -a]])
    E = Matrix([[0, l], [-l, 0]])
    D = Matrix.vstack(d.row_join(E), zeros(2).row_join(d.T))
    zero(D.T*Q - Q*D)
    zero(D**2 - (a**2+b*c)*eye(4))
    V = Matrix([x, y, 0, 0])
    W = D*V
    P = B*D*(eye(4)+k*V*V.T*Q)
    q = (V.T*Q*B*W)[0]
    r = (W.T*Q*B*V)[0]
    n = q+r
    U = (V.T*V+W.T*W)[0]
    zero(U - sum((t.T*Q*(f*B-B**2)*t)[0] for t in (V, W)))
    delta = r-q
    zero(delta - x*W[1]+y*W[0])
    zero(n+c*x**2+b*y**2)
    l0 = f*a+(1-g)*b+c+k*q-z
    zero(trace(P) - z - l0 + l)

    def invol(poly):
        zero(expand(poly).as_poly(a).rem((a**2+b*c-1).as_poly(a)).as_expr())

    invol(b*delta - x**2 + W[0]**2)
    invol(c*delta - W[1]**2 + y**2)
    exterior = (trace(P)**2-trace(P**2))/2
    invol(2*exterior.subs(l, l0) + k*(U+(b+c)*n)
          - 2*(f*a*(b-c)-b**2-c**2+g*b*c+z*(b+c)-g))
    print("General reciprocal quartic: compression and final identity.")


if __name__ == '__main__':
    fricke()
    split()
    twist()
    rotations()
    short_traces()
    compression()
