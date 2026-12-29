"""Exact checks for nodal-actions.tex. Requires Python 3 and SymPy."""

from itertools import product
from math import gcd
from sympy import Matrix, QQ, simplify, symbols


def field(n):
    k = QQ.cyclotomic_field(n)
    assert k.unit**n == k.one
    return k, k.unit, k.one


def point_average(n, l):
    k, z, one = field(n)
    q = n // l
    lam = z**q
    count = 0
    for r in range(1, l):
        tau = lam**r
        for a in range(1, n):
            if gcd(a, n) != 1:
                continue
            v, w = z**a, lam/(tau*z**a)
            assert v*w == lam/tau and w**(n//(3 if l == 3 else 2)) != one
            a0, a1 = k.zero, k.zero
            for j in range(1, n, l):
                t = one/((one-tau)*(one-v**j)*(one-w**j))
                a0 += t
                a1 += (tau+v**j+w**j)*t
            assert a1 == (lam+2)*a0 - (q*one)/(one-tau)
            if tau != lam:
                assert a0 == k.zero
            count += 1
    return count


def order_three():
    k, z, one = field(3)
    v = z**2
    point = one/((one-z)**2*(one-v))
    rational_curve = (one+2*v/(one-v))/(one-v)**2
    assert 9*point == one-v and 9*rational_curve == v-one


def order_eight():
    surviving = []
    for n in (4, 8, 12, 16, 20, 24, 28, 32):
        k,z,one = field(n)
        for a in range(1, n):
            if gcd(a,n) > 1:
                continue
            w = z**a
            pos = one/(2*(one-w)*(one-one/w))
            neg = one/(2*(one+w)*(one+one/w))
            for r in range(5):
                if r*pos+(4-r)*neg == 2*one:
                    surviving.append((n,a,r))
    assert surviving == [(8,a,2) for a in range(1,8,2)]
    for a in range(1,8,2):
        # Tangent and normal weights on an invariant rational curve,
        # represented by exponents of the same primitive eighth root.
        same_shift = {d for d in range(8)
                         if sorted((r-d*a) % 8 for r in [4,-a]) == sorted([4,a])}
        # Only the subline of highest degree is needed. The complementary
        # quotient line has degree -2-d.
        line = {d for d,x in product(range(8),range(2))
                if sorted([([4,-a][x]-d*a) % 8,
                           ([4,-a][1-x]+(d+2)*a) % 8]) == sorted([4,a])}
        assert line == {0,3,6} and same_shift == {3}
    return surviving


def flop():
    a,b,c,d,u,r = symbols("a b c d u r")
    # On the a-axis the rho eigencoordinate is u on W+ and c on W-.
    plus = Matrix([[a,b],[a*u,b*u]])
    minus = Matrix([[a,a*r],[c,c*r]])
    assert plus.det() == minus.det() == 0
    assert simplify(minus.subs({r:b/a,c:a*u})-plus).is_zero_matrix
    assert plus[1,0].diff(u) == a
    # On the d-axis it is c on W+ and r on W-.
    plus = Matrix([[u*c,u*d],[c,d]])
    minus = Matrix([[b*r,b],[d*r,d]])
    assert plus.det() == minus.det() == 0
    assert simplify(minus.subs({r:c/d,b:d*u})-plus).is_zero_matrix
    assert (c/d).diff(c) == 1/d



def difference():
    x, tau, v, w, d, e = symbols("x tau v w d e")
    b = 1 + (d+e)/2
    den = (1-v)*(1-w)
    def zero(expr):
        assert simplify(expr) == 0
    # Independently extract the degree-two term from the equivariant
    # Chern characters, including the Todd class.
    vdual, wdual = v*(1-d*x), w*(1-e*x)
    cotangent = 1-(2-2*b)*x+vdual+wdual
    todd = 1+(1-b)*x
    delta = (cotangent-2-v*w)*todd/((1-vdual)*(1-wdual))
    zero(delta.diff(x).subs(x,0)-(b-1)*(1+2*(1-v*w)/den))
    A = 1/((1-tau)*den)
    zero((tau+v+w-2-tau*v*w)*A - (tau-1)*(1-v*w)*A + 1/(1-tau))
    # Two fixed points on the exceptional curve with determinant -1.
    p = A.subs(w, -1/(tau*v))
    q = A.subs({tau:1/tau, v:tau*v, w:-1/v}, simultaneous=True)
    zero(q-1/((1-tau)*(1+v)*(1-1/(tau*v))))
    for sigma in (-1,1/v**2):
        zero((p+q).subs(tau,sigma)+2/(v-1/v)**2)
    # Average over the fixed elliptic curve in the separating case.
    curve = d*(w-v)/den**2
    term = curve.subs(w,-1/v)
    zero(term + term.subs(v,-v))


def orders():
    from fractions import Fraction
    from sympy import factorint, totient
    def psi(n):
        val = n
        for p in factorint(n):
            val = val//p*(p+1)
        return val
    def average(n):
        # Sum of csc^2 over exact denominator n by inclusion-exclusion.
        ans = 0
        for j in range(1, n+1):
            if n % j:
                continue
            fac = factorint(n//j)
            if all(r == 1 for r in fac.values()):
                ans += (-1)**len(fac)*(j*j-1)
        assert Fraction(ans, 3*int(totient(n))) == Fraction(psi(n),3)
    for n in range(2,257):
        average(n)
    assert [n for n in range(4,257,4) if psi(n) == 12] == [8]
    # Local weights encoded by residues modulo n.
    count = 0
    for n in range(4,65,4):
        for v,w in product(range(1,n,2), repeat=2):
            if gcd(n,v) != 1 or gcd(n,w) != 1:
                continue
            s = (n//2 - v - w) % n
            if s == 0 or (s != n//2 and (v-w) % n != n//2):
                continue
            assert sorted(n//gcd(r,n) for r in (s,w-v)) == [2,n//2]
            spectrum = sorted([v,w,(s+v)%n,(s+w)%n])
            assert spectrum == sorted(x%n for x in (v,-v,n//2+v,n//2-v))
            count += 1
    return count


def half_turn():
    # Basis delta, l1, l2, f.  Q(delta,f)=Q(l1,l2)=1.
    from sympy import eye
    Q = Matrix([[0,0,0,1],[0,0,1,0],[0,-1,0,0],[-1,0,0,0]])
    m, a, b = symbols("m a b")
    B = Matrix([[1,b,-a,m*m/2],[0,-1,0,a],[0,0,-1,b],[0,0,0,1]])
    assert B.T*Q*B == Q
    assert B**2 == eye(4)+m*m*eye(4).col(0)*Q.row(0)
    for i,j in product(range(4),repeat=2):
        C = B.subs({a:i,b:j,m:4})
        assert ((C-eye(4)) % 2).is_zero_matrix == (i%2 == 0 and j%2 == 0)


def rotation_characters():
    from itertools import permutations
    from collections import Counter
    def order(s):
        y = list(range(len(s)))
        for i in range(1,121):
            y = [s[t] for t in y]
            if y == list(range(len(s))):
                return i
        raise AssertionError(s)
    for n,even,given in [(4,True,{1:1,2:3,3:8}),(4,False,{1:1,2:9,3:8,4:6}),
                         (5,True,{1:1,2:15,3:20,5:24})]:
        group = [s for s in permutations(range(n)) if not even or
                 sum(i>j for k,i in enumerate(s) for j in s[k+1:])%2 == 0]
        assert Counter(map(order,group)) == given
        if n == 5:
            chi = [sum(a==b for a,b in enumerate(s))-1 for s in group]
            assert sum(chi)==0 and sum(k*k for k in chi)==60
            assert all(k=={1:4,2:0,3:1,5:-1}[order(s)] for k,s in zip(chi,group))


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError("Please enable assertions.")
    order_three()
    cases = sum(point_average(n,l) for n,l in [(9,3),(27,3),(16,4)])
    print('exact point averages:', cases)
    print('order, exponent, equal sign count:', order_eight())
    flop()
    print('normal-line maps: zero at P, pole at Q')
    difference()
    print('local exceptional curve weight pairs through order 64:', orders())
    half_turn()
    rotation_characters()
    print('Lefschetz difference, half-turn and rotation characters checked')
