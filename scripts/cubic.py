"""Certificate for the degree-eleven section and the order of its Douady map.

Input arrays are indexed by coordinate, degree in t, then degree in zeta_5.
The first array gives the parametrization, the second its first jet.
"""
from ast import literal_eval
from pathlib import Path
from functools import reduce
from math import prod

import numpy as np
from sympy import QQ, GF
from sympy.polys.rings import ring


def dot(x, y):
    return sum(i*j for i, j in zip(x, y))


def data(R, t, z):
    raw = literal_eval(Path(__file__).with_name("cubic.txt").read_text())
    return [[sum(t**j*sum((z**k*q for k,q in enumerate(row)), R.domain.zero)
                 for j,row in enumerate(c)) for c in v] for v in raw]


def jet(x, y, half):
    ell = sum(y)
    q = -dot(x,y)
    A = 5*sum(u**3*v for u,v in zip(x,y))
    B = -5*sum(u**2*v for u,v in zip(x,y))
    qq = (ell**2 - dot(y,y))*half
    AA = 5*(q**2 + 3*sum(u**2*v**2 for u,v in zip(x,y)))*half
    BB = -5*(ell*q + sum(u*v**2 for u,v in zip(x,y)))
    return ell, q, A, B, qq, AA, BB


def check(R, t, z):
    x, y = data(R,t,z)
    K = R.domain
    half = K.one / K(2)
    assert len(x)==len(y)==5
    assert all(u.degree()<=11 for u in x+y)
    assert x[4].degree()==11 and x[4][(0,)]!=K.zero
    assert reduce(lambda h,k:h.gcd(k),x)==R.one
    assert sum(x)==sum(u**2 for u in x)==R.zero
    def at(i):
        a,b,c = i//25, i//5%5, i%5
        w = (a,b,c,(-a-b-c)%5)
        g = [x[j]-x[4]*z**m for j,m in enumerate(w)]
        assert max(u.degree() for u in g)==11
        return reduce(lambda h,k:h.gcd(k),g)
    h = [at(i) for i in (38,39,42,44,66,69,86,89)]
    assert [v.degree() for v in h]==[2,3,2,3,3,3,3,2]
    assert at(47)==t
    # The ruling through P_47 and P_69 cuts the curve in degree seven.
    def polar(k):
        return dot(x,[z**(k*j) for j in (1,4,2,3,0)])
    assert polar(1).degree()==11 and polar(1).gcd(polar(2)).degree()==7
    H = prod(h)
    assert H.degree()==21 and H.gcd(H.diff(t))==R.one and H.gcd(t)==R.one
    A0 = sum(u**4 for u in x)*(K(5)/K(4))
    B0 = sum(u**3 for u in x)*(-K(5)/K(3))
    assert A0.gcd(B0)==t*H and A0.degree()==44
    a,b = A0.exquo(H),B0.exquo(H)
    assert b.gcd(H)==R.one
    l,q,A,B,qq,AA,BB = jet(x,y,half)
    assert a*l+b*q==R.zero
    assert (b*A-a*B)%H==R.zero
    assert l.evaluate(t,0)!=K.zero
    assert (l*A+q*B).evaluate(t,0)==K.zero
    print("Section and first jet OK over", K)
    return x,y,H,a,b


def third(H0):
    p = 991
    K = GF(p)
    R,t = ring("t",K)
    assert pow(160,5,p)==1 and 160!=1
    x,y,H,a,b = check(R,t,K(160))
    def reduce_element(x):
        a = 0
        for v in x.to_list():
            a = a*160+K(int(v.numerator))/K(int(v.denominator))
        return a
    assert sum(t**j*reduce_element(v) for (j,),v in H0.items()) == H
    half = K.one/K(2)
    l,q,A,B,qq,AA,BB = jet(x,y,half)
    alpha = (b*A-a*B).exquo(H)
    assert (l*A+q*B)%(H*t)==R.zero
    def column(i,j):
        u = t**j
        return encode(((a-b*x[i])*u).exquo(t),
                      (5*b*(b*x[i]**3+a*x[i]**2)*u)%H)
    def encode(f,g):
        assert f.degree()<34 and g.degree()<21
        return [int(c.get((j,),0)) for c,d in ((f,34),(g,21)) for j in range(d)]
    rhs = encode(-(b*qq+(l*A+q*B).exquo(H)).exquo(t),
                 (alpha*B-b*(b*AA-a*BB))%H)
    M = np.array([column(i,j) for i in range(5) for j in range(12)]+[rhs],dtype=np.int64).T
    pivots=[]
    for j in range(60):
        k = len(pivots)
        rows = np.nonzero(M[k:,j])[0]
        if not len(rows):
            continue
        M[[k,k+rows[0]]] = M[[k+rows[0],k]]
        M[k] = M[k]*pow(int(M[k,j]),-1,p)%p
        col = M[:,j].copy()
        col[k] = 0
        M = (M-np.outer(col,M[k]))%p
        pivots.append(j)
    assert len(pivots)==55
    v = [0]*60
    for i,j in enumerate(pivots):
        v[j] = int(M[i,-1])
    w = [sum(t**j*v[12*i+j] for j in range(12)) for i in range(5)]
    m,r,C,D,*_ = jet(x,w,half)
    assert a*m+b*(r+qq)+(l*A+q*B).exquo(H)==R.zero
    assert (b*(b*(C+AA)-a*(D+BB))-alpha*B)%H==R.zero
    obstruction = (l*(C+AA)+m*A+q*(D+BB)+(r+qq)*B).evaluate(t,0)
    print("Rank",len(pivots),"cubic coefficient",int(obstruction))
    assert int(obstruction)==691
    # Check directly against the quintic without the factorization.
    S,e = ring("e",R)
    lift = [S({(0,):u,(1,):v,(2,):r}) for u,v,r in zip(x,y,w)]
    f = sum(c**5 for c in lift)-5*prod(lift)
    assert all(f.get((j,),R.zero)==R.zero for j in range(3))
    assert f[(3,)].evaluate(t,0)==obstruction
    print("Direct quintic substitution OK")


if __name__ == "__main__":
    K=QQ.cyclotomic_field(5)
    R,t = ring("t",K)
    _,_,H,_,_ = check(R,t,K.unit)
    third(H)
