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


def sharp():
    a, b, c, d, e, k = symbols('a b c d e k')
    B = Matrix([[0, 0, 0, -1], [1, 0, 0, 0],
                [0, 1, 0, 0], [0, 0, 1, 0]])
    J = B**2
    D = Matrix([[-e, c, 0, -b], [a, e, b, 0],
                [0, -d, -e, a], [d, 0, c, e]])
    scalar = a*c-b*d+e**2
    zero(D.T*J - J*D)
    zero(D**2 - scalar*eye(4))
    P = B*D
    zero(trace(P) - (a-d+c+b))
    zero(trace(P**2) - (a-c)**2 - (b+d)**2)
    zero((P+D*B).subs({c: a, b: -a, d: a}))
    assert all((i*i+j*j) % 7 for i in range(7) for j in range(7) if i or j)
    v = Matrix(symbols('v:4'))
    w = D*v

    def Q(u, v):
        return (u.T*J*v)[0]
    zero(Q(v, w))
    p, q, r, s = Q(v, B*v), Q(v, B*w), Q(w, B*v), Q(w, B*w)
    T = eye(4) + k*v*v.T*J
    U = P*T
    zero(trace(U) - trace(P) - k*q)
    zero(2*k*Q(v, U**2*v) - (trace(U**2)-trace(P**2)+k**2*q**2))
    # These identities use D^2=I, imposed by reduction modulo scalar-1.
    def on_involution(expr):
        zero(expand(expr).as_poly(e).rem((scalar-1).as_poly(e)).as_expr())

    for sig in (-1, 1):
        z = (v + sig*w)/2
        # Compress B to one of the two eigenspaces of D.
        on_involution(Q(z, (P+D*B)**2*z) - 2*sig*trace(P)*Q(z, B*z))
    u = Q(v, B**2*v)+Q(w, B**2*w)
    on_involution(Q(v, (P+D*B)**2*v)-Q(v, P**2*v)-Q(w, P**2*w)-u)
    Uminus = P*(eye(4)-k*w*w.T*J)
    Uplus = B*(eye(4)+k*(v*v.T+w*w.T)*J)
    on_involution(trace(Uminus**2)-trace(U**2) -
                  2*k*(u-Q(v, (P+D*B)**2*v))-k**2*(r**2-q**2))
    zero(trace(Uplus**2)-2*k*u-k**2*(p**2+s**2+2*q*r))
    print("Primitive eighth roots: trace of squares and both short loops.")


if __name__ == '__main__':
    fricke()
    split()
    sharp()
