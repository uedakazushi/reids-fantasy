"""Rigorous finite order test for the Schoen relation period.

Uses the series and the notation of scripts/periods.py. Only rational
arithmetic is used, including the interval endpoints for square roots.
"""
from fractions import Fraction as F
from math import comb, factorial, isqrt
from periods import dot, ratio


def mul(a,b):
    z = [F(0)]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b):
            z[i+j] += x*y
    return z


def tail_polynomial(n):
    # t=1/m, F(m)=m f(t), f of degree n.
    # Multiply F(m)-R(m)F(m+5)-1 by t A(t)(1+5t)^(n-1).
    A = [1,10,35,50,24] # product (1+i*t), 1<=i<=4
    def power(k):
        return [comb(k,i)*5**i for i in range(k+1)]
    den = mul(A,power(n-1))
    res = [F(0)] + [-v for v in den] + [F(0)]*(n-1)
    f = []
    for j in range(n+1):
        # The coefficient of t^(j+1) in t^j(den-(1+5t)^(n-j)) is 5(j+1).
        c = -res[j+1]/(5*(j+1))
        f.append(c)
        for i,v in enumerate(den):
            res[i+j] += c*v
        for i,v in enumerate(power(n-j)):
            res[i+j] -= c*v
    assert not any(res[:n+2])
    return f,res


def sum_bounds(j,N=100):
    # v_(r+1)=R(m)v_r, R(m)=1/A(1/m), m=j+5r.
    s = F(0)
    v = F(1)
    for m in range(j,j+5*N,5):
        s += v
        v *= F(m**4,(m+1)*(m+2)*(m+3)*(m+4))
    M = j+5*N
    f,res = tail_polynomial(12)
    # For m>=M, |F(m)-R(m)F(m+5)-1|<=eps since den>=1.
    eps = sum(abs(x)/M**(i-1) for i,x in enumerate(res) if x)
    assert eps < F(1,10**18)
    # v_r F(j+5r)->0 because v_r=O(r^-2); telescope.
    main = v*M*sum(x/M**i for i,x in enumerate(f))
    return s + main/(1+eps), s + main/(1-eps)


def gamma_bounds(j):
    # Integrate Taylor bounds of orders 399 and 400 to x=(5/2)^5. exp(-x)<2^-97.
    def term(n):
        return F(-3125,32)**n * F(5,2)**j * 5 / ((5*n+j)*factorial(n))
    lower = sum(term(n) for n in range(400))
    return lower,lower+term(400)+F(1,2**97)


def sqrt_bound(x,scale=10**29):
    a = isqrt(x.numerator*scale**2//x.denominator)
    return F(a,scale),F(a+1,scale)


def order_bounds():
    small,big = sqrt_bound(F(5))
    def trig(sign):
        u,v=(small+sign)/4,(big+sign)/4
        return sqrt_bound(1-v*v)[0],sqrt_bound(1-u*u)[1]
    s,t = trig(1),trig(-1)
    weights = []
    for j,sn in enumerate([s,t,t,s],start=1):
        coeff = F(5**(j-1),factorial(j-1))
        weights.append([coeff*(g*h)**5*v for g,h,v in zip(gamma_bounds(j),sn,sum_bounds(j))])
    a = dot([(1,t),(-1,s),(-1,s),(1,t)],weights)
    b = dot([(-1,s),(-1,t),(-1,t),(-1,s)],weights)
    lo,hi = ratio(a,[v-2*u for u,v in zip(reversed(a),b)])
    return lo,hi


if __name__ == '__main__':
    lo,hi = order_bounds()
    den = 10**18
    num = 135816743226691139
    assert F(num,den) < lo < hi < F(num+1,den)
    assert all(j*num//den==j*(num+1)//den and j*num%den for j in range(1,1000001))
    print('Projection of 5ω on τ = a/(b−2a) lies in',num,'to',num+1,'times 10^-18, order > 1000000')
