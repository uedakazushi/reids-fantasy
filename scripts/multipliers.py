"""Real logarithms of translations at the four reducible fibres."""
from itertools import permutations
from math import factorial
from specialization import Complex as Z, F, add, neg, prod, sqrt, point


def trim(z):
    k=10**32
    def f(t):
        a,b=t
        return F(a*k//1,k), F(b*k//1+1,k)
    return Z(f(z.x),f(z.y))


def csqrt(x):
    d = Z(sqrt(x.norm()))
    a, b = sqrt(((d+x)/Z(2)).x), sqrt(((d-x)/Z(2)).x)
    assert x.y[0]*x.y[1] > 0
    return Z(a, b if x.y[0] > 0 else neg(b))


def coords(i):
    w = point(i)
    x, y, z, h = [sum((powers[(e+k*j) % 5] for j, e in enumerate(w)), Z(0))
                  for k in range(1, 5)]
    s = x + Z(3)*y + Z(2)*(Z(3)*h-z)
    return trim((Z(3)*h-z)/s), trim((y+Z(2)*h)/s)


def plane(S):
    i,j,k = S[:3]
    u,v = pt[i]
    t,w = pt[j]
    q,r = pt[k]
    d = (u-t)*(v-r)-(u-q)*(v-w)
    b = (u*v-t*w)*(v-r)-(u*v-q*r)*(v-w)
    c = (u-t)*(u*v-q*r)-(u-q)*(u*v-t*w)
    return b*u+c*v-d*u*v, Z(0)-b, Z(0)-c, d


def multipliers(S):
    a,b,c,d = plane(S)
    A,B,C,D = plane(''.join(i for i in pt if i not in S))
    p = (A*d+B*c-C*b-D*a)/(B*d-D*b)
    q = (A*c-C*a)/(B*d-D*b)
    p,q=trim(p),trim(q)
    h = csqrt(Z(0,2)*(p*p-Z(4)*q))/Z(1,1)
    s,t = (h-p)/Z(2), (Z(0)-h-p)/Z(2)
    def phi(u):
        return trim((u-s)/(u-t))
    m = phi((Z(0)-c)/d)/phi((Z(0)-C)/D)
    P = [phi(u) if i in S else Z(1)/phi(u) for i,(u,v) in pt.items()]
    return [m]+[P[0]*P[i+1]/(P[1]*P[i]) for i in [2,4,6]]


def expbound(k):
    # After degree 40, the ratio of consecutive terms is below 1/2.
    x = F(abs(k),50)
    assert x < 6
    s = sum(x**t/factorial(t) for t in range(41))
    u = s+2*x**41/factorial(41)
    return (s,u) if k>=0 else (1/u,1/s)


def det(rows):
    z=(0,0)
    for p in permutations(range(4)):
        v=(-1)**sum(x>y for j,x in enumerate(p) for y in p[j+1:])
        for j,k in enumerate(p):
            v=prod(v,rows[j][k])
        z=add(z,v)
    return z


if __name__ == '__main__':
    a = (Z(sqrt(5))-Z(1))/Z(4)
    zeta = a+Z(0,sqrt((Z(1)-a*a).x))
    powers = [Z(1)]
    for _ in range(4):
        powers.append(powers[-1]*zeta)
    pt = dict(zip('ABCDEFGH', map(coords, (38,39,42,44,66,69,86,89))))
    M = [[-104,-262,100,55],[-138,-138,277,-138],
         [-179,255,0,255],[-200,-142,-58,-284]]
    for S,row in zip(('ABCD','ABEF','ABGH','ACEG'), M):
        m = multipliers(S)
        if m[0].norm()[0] > 1:
            m = [Z(1)/v for v in m]
        for v,k in zip(m,row):
            l,r=v.norm()
            assert expbound(k-1)[1]<l<=r<expbound(k+1)[0]
    low, high = det([[(x-1,x+1) for x in row] for row in M])
    print("Interval for 10^8 times determinant of the log matrix:",low,high)
    assert low*high>0
