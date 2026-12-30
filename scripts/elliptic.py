"""Integral certificates for the elliptic pencil, rigid spaces and smoothings."""
from itertools import combinations, permutations, product
from sympy import Matrix, factorint, ones, zeros
from schoen import B, P, Q, degree, key, parity


I = [38, 39, 42, 44, 66, 69, 86, 89]
on_quadric = [p for p in range(125) if Q[0, p]]
assert len(on_quadric) == 24 and set(I) <= set(on_quadric)
assert Q[B, on_quadric].det(method='domain-ge') == 125
assert all(any(Q[:, p]) for p in range(125))


def dot_counts(i, j):
    exponents = [(x+y) % 5 for x, y in zip(P[i], P[j])]
    return [exponents.count(x) for x in range(5)]


def coplanar(indices):
    # Sum of the four first coordinates determines the last one.
    terms = [0]*5
    for a in permutations(range(4)):
        terms[sum(P[i][j] for i, j in zip(indices, a)) % 5] += parity((*a, 4))
    return len(set(terms)) == 1


assert all(len(set(dot_counts(i, j))) > 1 for i, j in combinations(I, 2))
planes = [''.join('ABCDEFGH'[i] for i in s) for s in combinations(range(8), 4)
          if coplanar([I[i] for i in s])]
assert planes == ['ABCD', 'ABEF', 'ABGH', 'ACEG', 'BDFH', 'CDEF', 'CDGH', 'EFGH']
assert [i for i in on_quadric if P[i][0] == 1] == I[:4]+[47, 48]
print('Coplanar subsets:', planes)

# A column records intersections with the 125 quadrics, not the degree.
neighbours = []
for i, j in permutations(range(5), 2):
    a = [int(i == k)-int(j == k) for k in range(5)]
    neighbours.append(key([(x-a[-1]) % 5 for x in a]))
assert len(set(neighbours)) == 20
assert ones(1, 20)*Q[neighbours, :] == -5*Q[0, :]
assert all(sum(abs(Q[r, p]) for r in neighbours) == 5 for p in on_quadric)
assert all(Q[r, p] in (0, -Q[0, p]) for r in neighbours for p in on_quadric)
hyperplane = (4*ones(125, 1)-Q*Q[0, :].T)/5
exceptional = Matrix.hstack(*[-Q[0, i]*Q[:, i] for i in I])
fibre = 2*hyperplane-exceptional*ones(8, 1)
L1, L2 = [Matrix([degree(p, j) for p in P]) for j in (1, 2)]
assert L1[0] == L2[0] == 0


def translation(vec, base):
    assert base >= 4 and vec[base] == 0 and sum(vec) == 0
    assert all(sum(vec[i] for i in range(8) if 'ABCDEFGH'[i] in s) == 0
               for s in planes)
    norm = sum(x*x for x in vec)
    assert norm % 2 == 0
    return Matrix.hstack(exceptional[:, base], exceptional*Matrix(vec),
                         (norm//2)*(fibre-4*L1))


def check_contractions(indices, v, n):
    """Use the degree and the 24 quadric intersections as integral coordinates."""
    from sympy import symbols
    fixed = Matrix.vstack(Matrix([[1, 1]+[0]*24]),
                          Matrix.hstack(L1[B, :], L2[B, :], Q[B, indices]))

    def section(w, j=6):
        assert j in (4, 6) and sum(w) == 0
        assert all(sum(w[i] for i in range(8) if 'ABCDEFGH'[i] in plane) == 0
                   for plane in planes)
        t = (w.dot(w)/2+w[j]).expand()
        assert all(c.is_Integer for c in t.as_coefficients_dict().values())
        col = exceptional[:, j]+exceptional*w+t*fibre
        return Matrix.vstack(Matrix([4*t]), col[B, :])

    x, m = symbols('x m')
    v1 = Matrix([1, -1, -1, 1, 0, 0, 0, 0])
    v2 = Matrix([1, -1, 0, 0, -1, 1, 0, 0])
    C = section(x*v1+m*v2)
    q = x**2+x*m+m**2
    keep = [i for i in range(26) if i not in (15, 22)]
    basis = fixed[:, keep+[22]]
    assert basis.det(method='domain-ge') == -1
    inverse = basis.inv()
    coeff = (inverse*C).applyfunc(lambda h: h.expand())
    assert list(coeff[:3]) == [4*q, 4*q, -m-x-1] and coeff[-1] == -m

    # Two disjoint sections with the same projection to the last coordinate.
    # Coefficients are in the fixed 24 classes followed by signed row 22.
    y, z, u = symbols('y z u')
    v3 = Matrix([1, -1, 0, 0, 0, 0, -1, 1])
    w = x*v1+y*v2+z*v3
    pair = [section(w, j) for j in (4, 6)]
    for i, j in product((0, 1), repeat=2):
        intersection = (pair[i][0]+pair[j][0])/4-w.dot(w)-w[4+2*i]-w[4+2*j]-int(i == j)
        assert intersection.expand() == -int(i == j)
    E, G = [(inverse*col).applyfunc(lambda h: h.expand()) for col in pair]
    assert E[-1] == G[-1] == -y-z
    delta = (G-G.subs(x, 0)).applyfunc(lambda h: h.expand())
    assert list(delta[:3]) == [(4*x*(x+y+z)).expand()]*2+[-x]
    p = (G-E)[:-1, :].subs(y, u+z).applyfunc(lambda h: h.expand())
    assert p == Matrix([
        2*u, 2*u, -2, -2, 2*u+2, 2*u+1, 2-2*u, -2*u-3,
        u+1, 3*u+1, u+2, -u-3, -3, u+2, -2*u-3, u-1,
        u-3, 3, -4*u-4, -1, u, u-1, 3*u+3, 1-u])
    assert all(h.subs(u, 4) != 0 and h.subs(u, 4)*h.coeff(u) >= 0 for h in p)
    width = (2+p.dot(p)).expand()
    assert width == 71*u**2+88*u+112
    assert [width.subs(u, i) for i in (4, 5)] == [1600, 2327]
    print('Cyclic H_2 of order y+z; 26-node smoothing width for u=y-z:', width)

    keep = [i for i in range(26) if i not in (16, 23)]
    C = section(n*Matrix(v))
    basis = fixed[:, keep].row_join(C.subs(n, 0))
    assert basis.det(method='domain-ge') == 1
    coeff = (basis.inv()*C).applyfunc(lambda h: h.expand())
    assert list(coeff[:3]) == [19418*n**2-87*n, 58254*n**2+87*n,
                               -38836*n**2-154*n] and coeff[-1] == 1
    print('Rigid 25-node spaces: last coordinates -m and 1, three moving coefficients')


def check_width():
    indices = [47, 0, 1, 5, 11, 14, 20, 22, 24, 27, 29, 36,
               43, 50, 53, 55, 56, 64, 70, 78, 95, 103, 104, 124]
    assert set(indices) & set(on_quadric) == {47}
    M = Q[B, indices]
    assert M.det(method='domain-ge') == 1
    x = translation([1, -1, -1, 1, 0, 0, 0, 0], 4)
    C = M.inv()*x[B, :]
    assert Q[:, indices]*C == x and all(t.is_Integer for t in C)
    assert list(C[0, :]) == [-1, 0, 0]
    assert all(a+b+c != 0 and 4*abs(c) > abs(a)+2*abs(b) for a, b, c in C[1:, :].tolist())
    assert C.T*C == Matrix([[10, 6, 20], [6, 16, 26], [20, 26, 640]])
    G = C.T*C
    width = [1+G[0, 0], 2*G[0, 1], G[1, 1]+2*G[0, 2], 2*G[1, 2], 64+G[2, 2]]
    assert width == [11, 12, 56, 52, 704]
    print('Columns of C:', C.T.tolist())
    print('Width in ascending powers:', width)

    # Interlaced sequence of disjoint neighbouring sections (B,C,F on Q0).
    alt = hyperplane-exceptional[:, [1, 2, 5]]*ones(3, 1)-2*L1
    y = Matrix.hstack(alt, x[:, 1]+x[:, 2], x[:, 2])
    D = M.inv()*y[B, :]
    assert Q[:, indices]*D == y and all(t.is_Integer for t in D)
    assert list(D[0, :]) == [-1, 0, 0]
    assert all(a*c >= 0 and b*c > 0 for a, b, c in D[1:, :].tolist())
    assert D.T*D == Matrix([[70, 207, 186], [207, 708, 666], [186, 666, 640]])
    print('Bridge Gram matrix:', (D.T*D).tolist())


def check_surface(indices, Y, b, v, n):
    """Local intersection pairing for horizontal ruled surfaces (§8.16)."""
    from collections import Counter
    from sympy import Rational, ceiling
    assert Y.rows == b.rows == v.rows == 26 and Y.dot(Y) == 245

    def square(x):
        return (245*x.dot(x)-Y.dot(x)**2).expand()

    h = Matrix([1, 1]+[0]*24)
    assert h.dot(Y) == 0 and h.dot(-v) == 52 and h.dot(b) == -77672*n**2
    # All uncontracted exceptional curves have degree zero.
    others = [j for j in range(125) if j not in indices]
    sols = Q[B, indices].inv()*Q[B, others]
    assert Q[:, indices]*sols == Q[:, others] and len(others) == 101
    assert all(x.is_Integer for x in sols)
    # Project to m^perp.  The 101-column Gram matrix has the nonzero
    # spectrum of this 24 by 24 matrix, since the first two rows vanish.
    from sympy import eye, Poly
    w = Y[2:, :]
    proj = eye(24)-w*w.T/245
    S = sols*sols.T
    assert S.det(method='domain-ge') != 0 and w.dot(w) == 243
    char = (proj*S).charpoly()
    def above(a):
        # All roots are real, so the sign changes in p(x+a) are exact.
        coeff = [v for v in Poly(char.as_expr().subs(
            char.gen, char.gen+a), char.gen).all_coeffs() if v]
        assert char.eval(a) != 0
        count = sum(1 for x, y in zip(coeff, coeff[1:]) if x*y < 0)
        # Independent inertia count, by congruence.  Since
        # proj^{-1}=I+ww^T/2, test 2*S - a*(2*I + ww^T).
        A = 2*S-a*(2*eye(24)+w*w.T)
        assert proj*(2*eye(24)+w*w.T) == 2*eye(24)
        pos = 0
        while A.rows:
            j = next(j for j in range(A.rows) if A[j, j] != 0)
            A.row_swap(j, 0)
            A.col_swap(j, 0)
            pos += int(bool(A[0, 0] > 0))
            A = A[1:, 1:]-A[1:, 0]*A[0, 1:]/A[0, 0]
        assert count == pos
        return count
    ranks = [above(a) for a in range(1, 12)]
    assert ranks == [22, 17, 15, 14, 14, 12, 11, 10, 10, 9, 9]
    assert [above(j) for j in (195, 196)] == [1, 0]
    assert min(2*a+6+2*((r+1)//2) for a, r in enumerate(ranks, 1)) == 28
    print("101 traces: inertia", ranks, "s >= 28, or 398 at zero defect")
    lengths = [(square(zeros(2, 1).col_join(sols[:, j])), p)
               for j, p in enumerate(others)]
    assert min(lengths) == (686, 122)
    assert [p for val, p in lengths if val <= 490] == []
    # Nearest integer in each exceptional coordinate, and closest integers
    # with sum one for the first pair. Also check without using the counts.
    assert Counter(map(abs, Y)) == {1: 8, 2: 7, 3: 2, 4: 5, 5: 3, 6: 1}
    lower = []
    for j in range(123):
        one = min((245*x+j)**2+(245*(1-x)-j)**2 for x in (-1, 0, 1, 2))
        tail = sum(min((245*k-j*int(w))**2 for k in range(-4, 5))
                   for w in Y[2:, :])
        rho = lambda z: abs((z+122) % 245-122)
        assert one+tail == 245*(245-2*j)+sum(rho(int(w)*j)**2 for w in Y)
        lower.append(one+tail)
    assert min(lower[17:]) == 122500 > 2*245**2
    assert lower[16] < 2*245**2
    # The two hyperplanes used to exclude lifts of degree one.
    for L in (L1, L2):
        rows = [i for i in range(125) if L[i] == 2]
        assert len(rows) == 5
        for p in indices:
            assert sum(Q[i, p] == 0 for i in rows) >= 2
    print("Surface test. Least exceptional numerator:", min(lengths),
          "degree-one bound for residues >=17:", min(lower[17:]))
    # Gram formula using the last row removed from the 27-curve relation.
    norm = square(b)
    assert norm == (4866319891944*n**4 + 11037191200*n**3 +
                    3934112*n**2 - 91140*n + 1029)
    neg = square(v-2*b)
    assert neg == (19465279567776*n**4 + 44148764800*n**3 -
                   10150285600*n**2 - 12665520*n + 1565345)
    assert (square(v+2*b)+neg-2*square(v)-8*norm).expand() == 0
    assert norm.subs(n, 60) == 63069889847050775829
    ea = ceiling(norm.subs(n, 60)/245)
    jump = ceiling((Rational(neg.subs(n, 60), 245)-259)/248)
    assert ea == 257428121824697045 and 2*ea+6 == 514856243649394096
    assert jump == 4152065878699592
    print("Transport C_60: ea >=", ea, "smooth trace, nine ends: ell >=", jump)


def check_transport(indices, a, b, n):
    """Wang classes, relative translations and the angular test (Sections 8.28 ff.)."""
    from math import gcd
    from sympy import Rational, Poly
    # Effective exceptional curves E_p=s_p e_p in a specified projective resolution.
    desired = Matrix([-Q[0, j] if j in I else Q[0, j] for j in on_quadric])
    divisor = desired.T * Q[B, on_quadric].inv() * Q[B, :]
    assert divisor[:, on_quadric] == desired.T
    signs = [next(int(Q[r, j]) for r in B if Q[r, j]) if not divisor[j]
             else (1 if divisor[j] > 0 else -1) for j in range(125)]
    assert sum(z == 0 for z in divisor) == 25
    other = [j for j in range(125) if j not in indices]
    m = a[2:26, :]
    # PD c2 + L1 + L2 + contracted exceptional curves, degree 52.
    col = 20*ones(125, 1) + L1 + L2 - Q[:, other]*Matrix([signs[j] for j in other])
    # Use either line as the balancing class, and check all 125 intersections.
    change = [70, 27, 4, 13, 80, 98, 63, 5]
    assert set(change).isdisjoint(indices + on_quadric)
    for line, parity_sign in [(L1, 1), (L2, -1)]:
        full = Matrix.hstack(col-52*line,
                              *[signs[j]*Q[:, j] for j in change])
        coeff = -Q[B, indices].inv()*full[B, :]
        assert Q[:, indices]*coeff == -full and all(z.is_Integer for z in coeff)
        base = int(52*parity_sign + m.dot(coeff[:, 0]))
        if parity_sign == 1:
            assert base == 4952
        assert base % 245 == 52
        # Norm of the c2 projection on the node relations.  The signed
        # basis changes v and the relation by the same diagonal involution.
        Y = a[:26, :]
        v = Matrix([-52, 0] if parity_sign == 1 else [0, -52]).col_join(coeff[:, 0])
        assert v.dot(Y) == base
        if parity_sign == 1:
            assert v.dot(v) == 106405
            check_surface(indices, Y, b[:26, :], v, n)
            assert (v.dot(b[:26, :])).expand() == 176393112*n**2+12552*n-1005

        def scaled_square(col):
            # The Gram determinant also equals the sum of squared 2-minors.
            return (245*col.dot(col)-col.dot(Y)**2).expand()

        assert scaled_square(v) == 1546921
        assert sum((Y[i]*v[j]-Y[j]*v[i])**2 for i, j in combinations(range(26), 2)) == 1546921
        poly = scaled_square(v+2*b[:26, :])
        assert poly == (19465279567776*n**4 + 44148764800*n**3 +
                        10181758496*n**2 + 11936400*n + 1536729)
        # All eight disjoint changes available in Thm. 8.28.
        changes = zeros(2, 8).col_join(2*coeff[:, 1:])
        norms = [scaled_square(v+changes*Matrix(e)) for e in product((0, 1), repeat=8)]
        assert (min(norms), max(norms)) == (1309761, 1666049)
        shifts = [int(2*m.dot(coeff[:, j])) % 245 for j in range(1, 9)]
        assert shifts == [4, 8, 229, 32, 181, 128, 234, 22]
    values = {52}
    for i, shift in enumerate(shifts):
        assert (4*2**i-shift) % 245 == 0 or (4*2**i+shift) % 245 == 0
        values |= {(v+shift) % 245 for v in values}
    assert len(values) == 245
    assert len({min(v, -v % 245) for v in values}) == 123
    print('Wang residues: 52 with shifts', shifts, 'giving all 245, 123 up to sign')
    # On the sphere a>=1, b>=a+2. With no jump, R=17*a+6*b.
    # With nine ends, a=1, b=3 and the only variable is the torsion length.
    q = Rational(1546921, 245)
    assert 251+248*24 < q <= 251+248*25 and 35+24*25 == 635
    assert 247*27-490 < q <= 247*28-490 and 17*26+6*28 == 610
    assert 3*q-718*25 > 610
    assert poly.subs(n, 60) == 252279595986622066329
    q60 = poly.subs(n, 60) / 245
    factor = max(74, Rational(31, 2)*245 - 30)
    s_min, k_min = 273314568461871, 12456201250162351
    assert s_min-1 < 2 + q60/factor <= s_min
    assert k_min-1 < ((3*q60+332)/31 - 245)/8 <= k_min
    length_min, field_min = 4152067083387459, 259504192711717
    assert 251 + 248*(length_min-1) < q60 <= 251 + 248*length_min
    assert 16*(field_min-1) < length_min == 16*field_min-13
    assert 16 < 25 <= 16*2
    # Independent check: list the eight pairs of lengths up to permutation.
    from itertools import combinations_with_replacement
    pairs = [(p, r) for p in range(3) for r in range(p+1)]
    options = [c for c in combinations_with_replacement(pairs, 8)
               if sum(p+r for p, r in c) >= 25]
    assert min(sum(p > 0 for p, r in c) for c in options) == 7
    assert min(sum(r > 0 for p, r in c) for c in options) == 5
    assert min(sum(r == 2 for p, r in c) for c in options) == 1
    print('Nine ends at thickness 2: length profiles up to permutation', len(options))
    print('Nine ends after C_60: length, field thickness >=', length_min, field_min)
    print('C_60: s if widths <=245, max other width if s=9:', s_min, k_min)
    print('Local c2 square:', q, 'range /245:', (min(norms), max(norms)))
    print('After flopping C_n, 245 times the square:', poly)
    print('Nine ends: length >=25, nodes >=635. No jump: b>=28, nodes >=610.')
    # n=60*4^k. Multiplication by 16 on n^2 modulo 245.
    h = a.dot(b).expand()
    assert (h.subs(n, 60), (h.subs(n, 60)+14)//245) == (29569730351, 120692777)
    assert (h.subs(n, 64*n)-h).expand().coeff(n, 2) % 245 == 0
    res = [int(h.subs(n, 60*4**i)) % 245 for i in range(3)]
    assert res == [231, 21, 91] and all(gcd(t, 245) == 7 for t in res)
    assert [(52+2*t) % 245 for t in res] == [24, 94, 234]
    assert all(gcd(52+2*t, 245) == 1 for t in res)
    print('Relative residues:', res, 'order 35; first chain shift >=14')
    slopes = [(b[j]/a[j]).expand() for j in range(26)]
    assert slopes[1] == 0 and slopes[0] == 77672*n**2
    assert slopes[16] == 58254*n**2+87*n

    def positive_on_tail(expr):
        return all(x >= 0 for x in Poly(expr.subs(n, n+60), n).all_coeffs()) and expr.subs(n, 60) > 0

    assert positive_on_tail(slopes[0]-slopes[16])
    assert slopes[9] == 9709*n**2-87*n/2
    assert positive_on_tail(slopes[0]-slopes[9]-slopes[16])
    for j in range(26):
        if j not in (0, 16):
            assert positive_on_tail(slopes[16]-slopes[j])
        if j != 1:
            assert positive_on_tail(slopes[j])
    third = sum(a[j]**2*slopes[j]**3 for j in range(26)).subs(n, 60)
    assert sum(b[j].subs(n, 0)**3/a[j] for j in range(26)) % 1 == Rational(9, 10)
    assert third == Rational(5280071207303223557421045909, 10)
    print('Third moment:', third, 'two largest slopes at 60:', slopes[0].subs(n, 60),
          slopes[16].subs(n, 60))


def check_fixed():
    indices = [47, 48, 3, 74, 28, 46, 55, 60, 105, 49, 75, 29,
               50, 21, 35, 88, 94, 112, 104, 101, 65, 124, 91, 93]
    assert set(indices) & set(on_quadric) == {47, 48}
    M = Q[B, indices]
    assert M.det(method='domain-ge') == -1
    v = [-20, 20, 107, -107, -87, 87, 0, 0]
    x = translation(v, 6)
    assert sum(z*z for z in v) == 38836
    m, q = zeros(125, 1), zeros(125, 1)
    for i, z in zip(indices, M.inv()*(L1-L2)[B, :]):
        m[i] = z
    for i, z in zip(I, v):
        q[i] = -Q[0, i]*z
    assert Q*q == x[:, 1]
    for i, z in zip(indices, -M.inv()*x[B, 1]):
        q[i] = z
    assert Q*m == L1-L2 and m.dot(m)+2 == 245 and all(m[indices, :])
    assert Q*q == zeros(125, 1) and sum(q) == q.dot(m) == 0
    assert Q[0, 47]*m[47] == -Q[0, 48]*m[48] == -2
    primes = sorted({p for i in indices for p in factorint(abs(m[i]))})
    logs = [sum(q[i]*m[i]*factorint(abs(m[i])).get(p, 0) for i in indices)
            for p in primes]
    assert primes == [2, 3, 5] and logs == [662, -303, -470]
    print('Width 245. Exceptional coefficients of m and q on T:')
    print(list(m[indices, :]), list(q[indices, :]))
    # Multiplication by P_i dot P_j on Z[zeta_5], basis 1,zeta,zeta^2,zeta^3.
    for i in I[:4]:
        for j in (47, 48):
            a = dot_counts(i, j)
            assert Matrix(4, 4, lambda r, s: a[(r-s) % 5]-a[(4-s) % 5]).det() == 25
    print('Prime logarithms:', logs, 'All eight cyclotomic norms: 25')
    # Width 245 and the 27 possible node deletions. Rows are indexed from 0.
    from math import gcd
    from sympy import Poly, symbols
    n = symbols("n")
    c = M.inv()*x[B, :]
    assert Q[:, indices]*c == x and all(v.is_Integer for v in c)
    a = Matrix.vstack(Matrix([-1, 1]), m[indices, :], Matrix([0]))
    b = Matrix.vstack(Matrix([-77672*n**2, 0]), -c*Matrix([1, n, n**2]), Matrix([1]))
    assert len(a) == len(b) == 27
    assert set(abs(z) for z in a) == set(range(7))
    assert all(u == 0 or 60 % abs(u) == 0 for u in a)
    assert list(a)[-1] == 0 and b[-1] == 1
    G = Matrix.hstack(a, b)
    gram = (G.T*G).applyfunc(lambda h: h.expand())
    assert gram[0, 0] == 245 and gram[0, 1] == -49+8213814*n**2
    assert gram[1, 1] == (295236980892*n**4+45049760*n**3
                           -3269468*n**2-372*n+15)
    det = gram.det().expand()
    assert det == (4866319891944*n**4 + 11037191200*n**3
                   +3934112*n**2 - 91140*n + 1274)
    g = [gcd(u, v.subs(n, 0)) for u, v in zip(a, b)]
    assert [(i, d) for i, d in enumerate(g) if d > 1] == [
        (3, 2), (5, 2), (8, 3), (9, 2), (13, 4)]
    primitive = [i for i in range(27) if g[i] == 1]
    W = [(gram[0, 0]*v**2-2*gram[0, 1]*u*v+gram[1, 1]*u**2).expand()
         for u, v in zip(a, b)]
    assert W[-1] == 245
    assert [i for i in primitive if W[i].subs(n, 0) % 2 == 0] == [7, 11, 18, 23, 24]
    assert all(Poly(h, n).degree() == 4 for h in W[:-1])

    def separated(h):
        # h cannot vanish on n >= 60 if its leading term dominates there.
        p = Poly(h, n)
        if p.is_zero:
            return False
        return abs(p.LC()) * 60**p.degree() > sum(
            abs(p.nth(i)) * 60**i for i in range(p.degree()))

    # Index of the rank-two Picard-Lefschetz image (all orders one).
    minors, unit_pairs = [], []
    for i, j in combinations(range(27), 2):
        h = (a[i]*b[j]-a[j]*b[i]).expand()
        assert separated(h), (i, j, 'minor')
        minors.append(h)
        if h in (-1, 1):
            unit_pairs.append((i, j))
        else:
            assert separated(h-1) and separated(h+1), (i, j, 'unit test')
        assert separated(W[i]-W[j]), (i, j, 'width')
    assert set(unit_pairs) == {(16, 23)} | {
        (i, 26) for i in (0, 1, 15, 16, 21, 22, 23, 25)}
    assert all(i in primitive and j in primitive for i, j in unit_pairs)
    # The nine double covers of Corollary 8.26. Over (s,t)=(0,0),
    # h_j=-2 times the number of flipped pairs not containing j.
    # Branch sets on the j-th line are disjoint for c_l=1+l*i:
    # the other 25 factors have nonzero integral product there at
    # (s,t)=(b_j,-a_j), and the c_l have pairwise nonreal ratios.
    from collections import Counter
    from math import prod
    rows = [(int(a[i]), int(b[i].subs(n, 60))) for i in range(27)]
    for j, (aj, bj) in enumerate(rows):
        phase = []
        for ell, pair in enumerate(unit_pairs, start=1):
            if j in pair:
                value = prod(ak*bj-bk*aj for k, (ak, bk) in enumerate(rows)
                             if k not in pair)
                assert value
                assert all(value*im-ell*value*re for re, im in phase)
                phase.append((value, ell*value))
        if j == 26:
            assert len(phase) == 8
    strata = Counter()
    for signs in product([0, 1], repeat=len(unit_pairs)):
        active = [j for j in range(27)
                  if all(not flip or j in pair for flip, pair in zip(signs, unit_pairs))]
        strata[len(active)] += 1
        if sum(signs) == 1:
            assert tuple(active) == unit_pairs[signs.index(1)]
        if sum(signs) >= 2:
            assert len(active) <= 1
    assert strata[27] == 1 and strata[2] == 9 and sum(strata.values()) == 512
    print('Number of sheets by count of vanishing h_j:', sorted(strata.items()))
    print('External Hessian 2*pi*i times (xx,xy,yy) at n=60:',
          tuple(gram[i, j].subs(n, 60) for i, j in [(0, 0), (0, 1), (1, 1)]))
    # Contraction of the other 25 curves. The last changing basis
    # element has quintic hyperplane degree 77672*n**2.
    assert G[[16, 23], :].det().expand() == -1
    assert a[26] == 0 and b[26] == 1 and b[0]+b[1] == -77672*n**2
    check_contractions(indices, v, n)
    check_transport(indices, a, b, n)
    print('Pairs generating the saturated plane:', unit_pairs)
    assert len(minors) == 351 and sum(h*h for h in minors).expand() == det
    assert min(W[i].subs(n, 60) for i in primitive) == 245
    print('Rank-two index at n=60:', det.subs(n, 60), '(351 nonzero minors)')
    for h in W[:-1]:
        p = Poly(h, n)
        error = sum(abs(p.nth(i))*60**i for i in range(4))
        assert 2*10**10 * 60**4 < p.LC()*60**4-error
        assert p.LC()*60**4+error < 2*10**12 * 60**4
    print("Width 245:", len(primitive), "primitive axes, 17 odd widths")


def check_nodal_field():
    """First jet and quadratic trace of dq wedge A wedge dA, with w(0)=1."""
    from sympy import symbols
    a = symbols('a:4')
    linear = Matrix(4, 4, symbols('l:16'))
    def second(i, j, k):
        return symbols('s%d%d%d' % (i, min(j, k), max(j, k)))
    form = linear.T-linear
    pf = form[0, 1]*form[2, 3] - form[0, 2]*form[1, 3] + form[0, 3]*form[1, 2]
    K = zeros(4)
    trace = 0
    for i, j, k, l in permutations(range(4)):
        if k < l:
            sign = parity((i, j, k, l, 4))
            K[i, j] -= 2*sign*form[k, l]
            trace += 2*sign*(linear[j, i]*form[k, l]
                             + a[j]*(second(l, k, i)-second(k, l, i)))
    assert K + K.T == zeros(4)
    assert (K.det(method='berkowitz')-16*pf**2).expand() == 0
    assert (trace - 4*pf).expand() == 0
    print('Nodal field: det K = 16 Pf^2, quadratic trace = 4 Pf.')


if __name__ == '__main__':
    check_nodal_field()
    check_width()
    check_fixed()
