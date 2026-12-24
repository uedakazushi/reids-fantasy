"""Exact endpoint and numerical checks for Theorem thm:five. Run with Python 3."""
from fractions import Fraction

def q(x):
    return Fraction(str(x))

def below_length(y, n):
    """y < n^(1/3) - n^(-1/3), by a strictly increasing cubic."""
    return y**3 + 3*y < n - Fraction(1, n)

def f(a, b, d):
    return 2/a + 2/b + (a*a+b*b+d*d)/(a*b*d)

def g(a, b, d):
    assert a >= b > 0
    if d < a-b:
        return 4/(a-d)+2/d
    if d > a+b:
        return 4/b + 4/(d-b) - 2/d
    return f(a,b,d)

m = 1099
# Refine the upper bound on L only for the four lower bounds on side lengths.
low, high = q(10.22276), q(10.22277)
assert below_length(low,m) and not below_length(high,m)
for n, a in [(13,2.369),(16,2.539),(3,1.44),(52,3.75)]:
    assert below_length(high*q(a),m*n)
assert q(2.98)**2 <= q(2.369)*q(3.75)

rows = [
    (2.369,1.44,2.539,1,9.45),
    (2.369,1,2.539,1.44,9.72),
    (3.75,1,2.539,1,9.67),
    (2.369,1,2.539,1,10.14),
    (2.539,2.369,1,1,10.21),
]
for i,row in enumerate(rows):
    a,b,c,e,limit = map(q,row)
    start = q(1.32 if i==4 else 1)
    ends = {start,a-b,a+b,c-e,c+e}
    if i==3:
        ends.remove(a-b)
        ends.add(q(1.98))
    values = []
    for d in sorted(x for x in ends if x>=start):
        beta = max(b,q(2.98)-d) if i==3 else b
        values.append(g(a,beta,d)+g(c,e,d))
    assert max(values) < limit
    print(f'row {i+1}: max < {limit}')

D,A,B = map(q,[1.32,2.369,2.539])
assert (A+B+D)**2/(A*B)<q(6.45)
assert below_length(q(6.45),13*16*4)
assert below_length(high*D,m*3)
assert below_length(high*q(4.28),m*13*9)
for d in [q(1),D]:
    w = 4/(q(3.22)-2/d)
    assert w+d/4 < q(3.54) and w+d < q(4.28)
    assert w+q(2.25)*d<q(5.53) and w+3*d<q(6.31)

upper=q(10.23)
u=q(3.54)
individual=upper*(u+2*D)**2/u
assert (A+2*D)**2/A <= (u+2*D)**2/u
assert (individual+q(0.05))**3 < m*13*100
assert q(5.53)+D**2/A < q(6.27)
assert q(6.31)+D**2/B < q(7.02)
pair=upper**2*q(6.28)*q(7.03)
assert upper**2*q(6.27)*q(7.02)+q(0.1)*individual+q(0.05)**2 < pair
assert pair**3 < m*m*13*16*400

T=q(4.45)
assert T**3 - 2*T < 80
for k in (1,2):
    for l in (1,2):
        for s in range(1,10):
            for t in range(1,10):
                if s*t>19:
                    continue
                loss = Fraction(2*(13*k*k+16*l*l)+4+2*s*t+2*s*l+2*t*k,k*l)+2
                assert 208-loss >= 81
print('Remaining estimates and trace bounds OK')
