"""Exact algebra checks for pfaffian-boundaries.tex (requires SymPy).

Use the three disjoint strata a != 0, a = 0, b != 0, and a = b = 0
only to locate support. Local lengths are computed in open affine charts.
"""
from itertools import combinations
import sympy as sp


def alternating(entries):
    matrix = sp.zeros(5)
    for ij, value in entries.items():
        i, j = divmod(ij, 10)
        assert i < j
        matrix[i-1, j-1], matrix[j-1, i-1] = value, -value
    return matrix


def pfaffians(matrix):
    return [sp.expand(matrix[i, j]*matrix[k, l]-matrix[i, k]*matrix[j, l]
                      + matrix[i, l]*matrix[j, k])
            for i, j, k, l in combinations(range(5), 4)]


a, b, c, d = sp.symbols('a b c d')


def ideal(eqs, coord, expected):
    others = [t for t in (a, b, c, d) if t != coord]
    left = sp.groebner([p.subs(coord, 1) for p in eqs], *others)
    assert left == sp.groebner(expected, *others)


def sections():
    twice = pfaffians(alternating({12: a, 34: b, 13: c+d, 45: c, 25: d}))
    ideal(twice, a, [b, c, d**2])
    ideal(twice, b, [a, d, c**2])
    ideal(twice, c, [a, b, 1+d])
    ideal(twice, d, [a, b, 1+c])

    triple = pfaffians(alternating({12: a, 34: b, 25: b, 45: c, 23: c, 13: d, 24: d}))
    ideal(triple, a, [b-d**2, c, d**3])
    ideal(triple, b, [a, d, c**2+1])
    ideal(triple, c, [a, d, b**2+1])
    ideal(triple, d, [1])
    assert sp.discriminant(c**2+1, c) != 0

    single = pfaffians(alternating({12: a, 34: b, 15: b, 45: c, 23: c, 13: d, 25: d}))
    ideal(single, a, [b, c, d**2])
    ideal(single, b, [a, c-d**2, d**3+1])
    ideal(single, c, [a, b-d**2, d**3+1])
    ideal(single, d, [a, b+c**2, c**3+1])
    assert sp.discriminant(d**3+1, d) != 0
    print("Dual sections: (2,2,1), (3,1,1), (2,1,1,1).")


def example():
    x, y, z, u, v, w = variables = sp.symbols("x y z u v w")
    M = alternating({12: w**2, 13: x, 14: y, 15: z, 23: u, 24: v,
                     25: -x, 34: -z, 35: w, 45: -u})
    weights = [2, 2, 1, 2, 1]
    D = sp.diag(*weights)
    degrees = [3, 4, 3, 3, 4, 2]
    assert sum(degrees)-2*sum(weights) == 3
    assert sum((j*t*M.diff(t) for j, t in zip(degrees, variables)), sp.zeros(5)) == D*M+M*D
    # Strict transform in the w-chart.
    p = pfaffians(M.subs({s: s*w for s in variables[:-1]}, simultaneous=True)/w)
    # The three Pfaffians involving 35 with its unit coefficient.
    rows = sp.Matrix([p[i] for i in (1, 3, 4)])
    jac = rows.jacobian(variables).subs(dict.fromkeys(variables, 0))
    assert jac.rank() == 3 and jac[:, :-1].rank() == 2

    def project(N):
        return sp.Matrix([N[0, 1]-2*w*N[2, 4], N[2, 3]+N[0, 4],
                          N[3, 4]+N[1, 2], N[0, 2]+N[1, 4]])

    assert all(project(M.diff(t)) == sp.zeros(4, 1) for t in variables)
    changes = []
    for i in range(5):
        for j in range(5):
            T = sp.zeros(5)
            T[i, j] = 1
            changes.append(project(T*M+M*T.T))
    coeff = sp.Matrix.hstack(*(s.jacobian(variables).subs(dict.fromkeys(variables, 0))
                              .reshape(24, 1) for s in changes))
    assert coeff.rank() == 23 and coeff[5, :] == sp.zeros(1, 25)
    assert changes[0]+changes[6]+changes[18] == sp.Matrix([2*w**2, 0, 0, 0])
    print("Rank-two example: Jacobian ranks 3 and 2, orbit rank 23, quadratic relation.")


def residue():
    x, y, h = (sp.Matrix(sp.symbols(s+'1:4')) for s in ('x', 'y', 'h'))
    M = alternating({12: a, 13: x[0], 14: x[1], 15: x[2], 23: y[0], 24: y[1],
                     25: y[2], 34: h[2], 35: -h[1], 45: h[0]})
    order = [2, 3, 0, 1, 4]
    N = M.extract(order, order)
    B = N[:2, 2:]
    schur = N[2:, 2:]+B.T*N[:2, :2].inv()*B
    terms = [sp.cancel(h[2]*schur[i, j]) for i, j in ((0, 1), (0, 2), (1, 2))]
    assert terms == [a*h[2]-x[0]*y[1]+x[1]*y[0], x.dot(h), y.dot(h)]
    assert sp.cancel(h[2]**3/h[2]**2/h[2]**2*h[2]) == 1
    print("Pfaffian chart: Schur complement and cancellation of the pivot.")


def deformation():
    x, y, z, u, v, w = sp.symbols("x y z u v w")
    A, B, C, p, h, t, n = sp.symbols("A B C p h t n")
    M = alternating({12: p, 13: x+C, 14: y, 15: z, 23: u, 24: v,
                     25: -x, 34: A-z, 35: w, 45: B-u})
    q = pfaffians(M)
    # Three equations on w != 0 and the other two Pfaffians.
    Y = (x+C)*(B-u)+z*(A-z)
    V = u*(B-u)-x*(A-z)
    assert sp.expand(q[1]-(x+C/2)**2-z*u-w*p+C**2/4) == 0
    assert sp.expand(q[3]+w*y-Y) == sp.expand(q[4]+w*v-V) == 0
    assert sp.expand(w*q[0]-(A-z)*q[1]-(x+C)*q[4]+u*q[3]) == 0
    assert sp.expand(w*q[2]-(B-u)*q[1]+x*q[3]+z*q[4]) == 0

    # Four coordinates on the derivative annihilator when P'(0)=h.
    L = alternating({12: a, 35: -a*h, 34: b, 15: b, 45: c, 23: c, 13: d, 25: d})
    assert pfaffians(L) == [a*b, b*c-d**2-a**2*h, a*c, b**2+c*d, b*d+c**2]
    eq = M.subs(w, 0)*L
    one = eq.subs({a: 0, b: 1, c: t**2, d: -t})
    simple = {A: t*C-t**2*B, u: (B+t**2*C)/3, y: t**2*p, v: t*p}
    simple[x] = -t*simple[u]
    simple[z] = t*(C+simple[x])
    assert all(sp.rem(f.subs(simple), t**3-1, t) == 0 for f in one)
    # Verify necessity uniformly in the three cube roots.
    cols = (x, y, z, u, v, A)
    coeff = sp.Matrix(list(one)).jacobian(cols)
    minors = coeff.T*coeff.subs(t, t**2)
    assert sp.gcd(sp.rem(minors.det(), t**3-1, t), t**3-1) == 1
    other = eq.subs({a: 1, b: 0, c: 0, h: -d**2})
    assert sp.linsolve(list(other), (C, p, x, u, z, y, v)) == \
        sp.FiniteSet((0, 0, 0, 0, 0, -d*B, -d*A))

    # Pivot A-z and the extra curve over w=0.
    assert sp.expand(((A-z)*q[0]).subs(C, 0) - v*q[4]
                     - ((A-z)**2*p+w*v**2-u*((B-u)*v-(A-z)*y))) == 0
    E = {x: -t*u, z: t*(C-t*u), w: 0}
    f = B+t*A-t**2*C-(1-t**3)*u
    assert sp.expand(q[3].subs(E)-(C-t*u)*f) == sp.expand(q[4].subs(E)-u*f) == 0
    assert sp.rem(f-t*(A+t**2*B-t*C), t**3-1, t) == 0
    moments = [3 if j % 3 == 0 else 0 for j in range(5)]
    assert moments[2]*A + moments[4]*B - moments[3]*C == -3*C
    assert sp.expand(3*(n+1)+4*n+2-2*(3*n+2)) == n+1
    print("Normal form: two pivots, all conormals, three omitted fibres and weights.")


def lattice():
    for n in range(2, 26):
        size = n+3
        form = sp.zeros(size)
        for i in range(n-1):
            form[i, i+1], form[i+1, i] = 1, -1
        basis = sp.eye(size)
        chain = basis[:, :n]
        tube = basis[:, n:]*sp.ones(3, 1)
        assert form.rank() == 2*(n//2) and form*tube == sp.zeros(size, 1)

        def twist(v):
            return basis + v*v.T*form

        first = chain[:, 0]
        extra = twist(first+tube)
        assert extra*(2*basis-twist(first)) == basis+tube*first.T*form
        assert extra.T*form*extra == form
        assert extra*twist(first) == twist(first)*extra
        second = twist(chain[:, 1])
        assert extra*second*extra == second*extra*second
    print("Integral actions: ranks, shear and braid relations for n = 2,...,25.")


if __name__ == "__main__":
    sections()
    example()
    residue()
    deformation()
    lattice()
