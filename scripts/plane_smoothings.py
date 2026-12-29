"""Symbolic checks for plane-smoothings.tex, using only exact arithmetic."""

from itertools import combinations
from math import prod

import sympy as sp


def zero(expr):
    assert sp.cancel(expr) == 0, expr


def interpolation():
    # In the universal splitting ring Y_i' = -u_i/P'(Y_i),
    # where u_i stands for the partial derivative P_W(Y_i).
    y = sp.symbols("y:4")
    u = sp.symbols("u:4")
    ind = range(4)
    deriv = [prod(y[i] - y[j] for j in ind if i != j) for i in ind]
    discr = prod((y[i] - y[j])**2 for i, j in combinations(ind, 2))
    zero(discr - prod(deriv))
    summand = [-u[i] * prod((y[a] - y[b])**2
                            for a, b in combinations(ind, 2) if i not in (a, b))
               for i in ind]
    for i in ind:
        zero(summand[i]*deriv[i]**2 + u[i]*discr)
        for j in ind:
            num = summand[j]*(y[i] - y[j])
            assert sp.rem(num, deriv[i], y[i]) == 0
    # Identity with a second divided difference, independent velocities.
    a, b, c = y[:3]
    p, q, r = sp.symbols("p q r")
    div2 = ((p-q)/(a-b) - (q-r)/(b-c))/(a-c)
    zero(div2 - sum(v*(x-y[3])/d for x, v, d in zip(y, (p, q, r), deriv)))
    print("quartic interpolation, 16 divisibilities and divided difference: OK")


def invariants():
    x, a, b, c, d, e = sp.symbols("X a b c d e")
    i = 12*a*e - 3*b*d + c**2
    j = 72*a*c*e + 9*b*c*d - 27*a*d**2 - 27*b**2*e - 2*c**3
    quartic = a*x**4 + b*x**3 + c*x**2 + d*x + e
    zero(27*sp.discriminant(quartic, x) - (4*i**3-j**2))
    cubic = x**3 + a*x**2 + b*x + c
    u, v = a**2 - 3*b, 2*a**3 - 9*a*b + 27*c
    zero(27*sp.discriminant(cubic, x) - (4*u**3 - v**2))
    # Initial term under splitting a double root.
    t, s, q, m = sp.symbols("t S Q m")
    f = (x**2 - t*m)*(x**2 + 4*s*x + q)
    zero(sp.discriminant(f, x).coeff(t, 1) - 16*(4*s**2-q)*q**4*m)
    zero(x*sp.diff(x-t/x**3, x) - sp.diff(x**2/2-3*t/(2*x**2), x))
    # The reciprocal square completion in order three.
    S = c/(2*d)
    Q = b-d*S**2
    R = a-Q*S
    U = x*(x-S) + Q/(2*d)
    H = 1-Q**2/(4*d)-R*S
    zero(d*U**2+H-R*(x-S) - (1-a*x+b*x**2-c*x**3+d*x**4))
    zero(sp.limit(d**4*(S*H+R*Q/(2*d)), d, 0) + 7*(c/2)**5/4)
    print("binary invariants, splitting and reciprocal square: OK")


def residues():
    s, a = sp.symbols("s a")
    c = sp.symbols("c:3")
    poles = (-sp.Integer(1), sp.Integer(1), a)
    rho = (s**2-1)*(s-a)*(s+1/a)
    lam = -2*(a**2-1)/a
    for root in poles[:2]:
        zero(rho.diff(s).subs(s, root)-lam)
    zero(rho.diff(s).subs(s, a) + (a**2+1)*lam/2)
    equations, values = [], []
    for i, root in enumerate(poles):
        # W = c_i/v + B + A*v + ... where v=s-a_i.
        others = [(c[j], root-r) for j, r in enumerate(poles) if i != j]
        B = root + sum(z/d for z, d in others)
        A = 1 - sum(z/d**2 for z, d in others)
        equations.append(rho.diff(s, 3).subs(s, root)*c[i]/6
                         - 2*rho.diff(s).subs(s, root)*A)
        values.append(lam*B - c[i]*rho.diff(s, 2).subs(s, root)/2)
    equations.append(values[0]-values[1])
    M, d = sp.linear_eq_to_matrix([sp.cancel(z) for z in equations], c)
    det = sp.factor(M.row_join(d).det(method="domain-ge"))
    zero(det + 64*(a**2+3)**2/a**2)
    print("augmented determinant:", det)
    # Independent Laurent expansion at a concrete configuration.
    data = {a: 3, c[0]: 2, c[1]: 5, c[2]: 7}
    W = (s+sum(z/(s-r) for z, r in zip(c, poles))).subs(data)
    Y = lam.subs(data)*W+rho.subs(data)*W.diff(s)
    for i, r in enumerate(poles):
        t = r.subs(data)
        zero(sp.residue(Y*W.diff(s), s, t) - data[c[i]]*equations[i].subs(data))
        if i < 2:
            zero(sp.limit(Y, s, t) - values[i].subs(data))
    print("Laurent check, all three residues and both values: OK")


def cubic_identities():
    y, x, t, e, a, b, c = sp.symbols("Y X T e A B C")
    p, h, r, dp, dh, dr, da, db, dc = sp.symbols("p c r dp dc dr dA dB dC")
    f = y**3 + a*y**2 + b*y + c
    M = b**2 - 4*a*c
    E = M*b + 8*c**2
    zero(16*c**2*sp.discriminant(f, y) - b**3*E + 2*b**2*M**2
         - M**3 + 72*b*M*c**2 + 432*c**4)
    H = p*y + h*(y**2 + a*y + b/2) + r
    def deriv(g):
        return sum(g.diff(q)*v for q, v in
                   zip([a, b, c, p, h, r], [da, db, dc, dp, dh, dr]))
    rem = sp.rem((deriv(H)-y)*f.diff(y)-H.diff(y)*deriv(f), f, y)
    zero(rem.subs(y, 0) - (M*dh/2 + deriv(M)*h/4 + b*dr - 3*c*(dp-1) - dc*p))
    shifted = {a: -x-3*t, b: 2*x*t+3*t**2-e**2, c: -(x+t)*(t**2-e**2)}
    zero(f.subs(shifted) - ((y-t)**2-e**2)*(y-x-t))
    zero(M.subs(shifted) + 4*x*t**3 + 3*t**4 - (4*x**2+12*x*t+6*t**2)*e**2-e**4)
    q = H.subs(shifted)
    mean = (q.subs(y, t+e)+q.subs(y, t-e))/2
    zero(mean - (p*t+h*(e**2-t**2)/2+r))
    zero(q.subs(y, x+t)-mean - ((p-h*t)*x-h*e**2))
    print("cubic discriminant, primitive and two jet identities: OK")


def monomials(n):
    return [(n-2*j-3*l, j, l) for l in range(n//3+1)
            for j in range((n-3*l)//2+1)]


def prime_rank(rows, prime):
    pivots = {}
    for row in rows:
        row = [z % prime for z in row]
        for i in range(len(row)):
            if row[i] == 0:
                continue
            if i in pivots:
                row = [(x-row[i]*y) % prime for x, y in zip(row, pivots[i])]
            else:
                inv = pow(row[i], -1, prime)
                pivots[i] = [(x*inv) % prime for x in row]
                break
    return len(pivots)


def cubic_jets(k):
    # U and V at infinity, weighted variables u,v,w of weights 1,2,3.
    prime = 101
    variables = sp.symbols("u v w")

    def poly(x):
        return sp.Poly(x, *variables, modulus=prime)

    def coeff(f, h, j):
        return sum((f[i]*h[j-i] for i in range(max(0, j+1-len(h)),
                                                  min(len(f), j+1))), poly(0))

    a = pow(k+1, -1, prime)
    l = -2-a
    g = [poly(l-a)] + list(map(poly, variables))
    U, V = [poly(1)], [poly(1)]
    for j in range(1, k+3):
        gu = [coeff(g, U, i) for i in range(j+1)]
        # Omitted top coefficient on the right is moved to the left.
        U.append(coeff(gu, U, j)*(1+j)*pow(2*(1+(1+j)*a), -1, prime))
        gu[j] += g[0]*U[j]
        V.append(-coeff(gu, V, j)*(k+1-j)*pow(1-(k+1-j)*a, -1, prime))
        for f in [U[j], V[j]]:
            assert f.eval(dict.fromkeys(variables, 0)) == 0
    vu3 = V
    for _ in range(3):
        vu3 = [coeff(vu3, U, i) for i in range(k)]
    basis = monomials(12)
    rows = []
    for j in range(k-5, k):
        assert all(i+2*m+3*n == j for i, m, n in vu3[j].monoms())
        for mon in monomials(12-j):
            f = vu3[j]*poly(prod(z**e for z, e in zip(variables, mon)))
            rows.append([int(f.coeff_monomial(m)) for m in basis])
    rank = prime_rank(rows, prime)
    print(f"k={k}, weight 12: {len(rows)} by {len(basis)}, rank {rank} mod {prime}")
    assert len(basis) == rank == 19


if __name__ == "__main__":
    interpolation()
    invariants()
    residues()
    cubic_identities()
    for contact in range(8, 12):
        cubic_jets(contact)
