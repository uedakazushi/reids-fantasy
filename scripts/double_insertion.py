"""Conditional double-insertion calculation in Q(zeta_5).

See research/DOUBLE-INSERTION.md. Tests finite identities only, not the
geometric comparison or the normalization of the residue.
"""
from collections import defaultdict
from itertools import product
import numpy as np
from sympy import Matrix
from mixed import N, d, P, char, red, mul, norm, invariant, plus, regular
tables,U=regular()
zero=np.zeros(5,dtype=object)
one=np.array([1,0,0,0,0],dtype=object)
z=one.copy();z[1]=1;z[0]=0
def mult(a,b):
    return red(mul(a,b))
def get(g):
    return (U[char(g)],tables[g]) if invariant(g) else (zero,zero)

u25 = -25*N.T*(N*N.T).inv()*d
def u2(g):
    # 125²<u²x^g>
    v=[0]*5
    for x,p in zip(u25,P):
        v[sum(i*j for i,j in zip(g,p))%5]+=int(x)**2
    assert (red(v)%5==0).all()
    return red(v)//5

def powers(n):
    return [a for a in product(range(4),repeat=5) if sum(a)==n]

def blocks(d,H):
    blocks=defaultdict(list)
    for e in powers(5+d):blocks[char(e)].append(e)
    assert len(blocks)==125
    assert sum(len(ns)==2 for ns in blocks.values())=={1:10,2:30}[d]
    data=[]
    for ns in blocks.values():
        M=[tuple(3-x for x in n) for n in ns]
        F=[tuple(sum(mult(c,get(plus(m,h))[j]) for h,c in H) for j in (0,1)) for m in M]
        B,C=F[0]
        if len(ns)==1:q=[B]; qp=2*B-C
        else:
            assert len(ns)==2 and (B==F[1][0]).all()
            def exp(i,j):
                return 3-(M[i][4]+ns[j][4])%5
            r,s=exp(0,1),exp(1,0)
            assert sorted([r,s])==[2,3]
            num=C-F[1][1]+r*B
            assert (num%5==0).all()
            q=[num//5,B-num//5]; qp=2*B-r*q[1]-C
        data.append((ns,q,qp))
    return data

def dual(H,data,b):
    # result 10 * 125² T
    pole=zero.copy(); const=zero.copy()
    for ns,qs,qp in data:
        for n,q in zip(ns,qs):
            val,reg = get(plus(n,b))
            pole+=mult(q,val)
            const+=mult(q,reg)
        const-=mult(qp,val)
    rhs=sum(mult(c,u2(plus(b,h))) for h,c in H)
    assert (rhs==pole).all(),(rhs,pole,b)
    return 10*const-3500*sum((c for h,c in H if max(plus(h,b))==5),zero)+sum((norm(plus(b,h))-5)*mult(c,u2(plus(b,h))) for h,c in H)

H1=[((0,0,0,0,1),one)]
H2=[((0,2,0,0,0),one),((1,1,0,0,0),one+z),((2,0,0,0,0),z)]
B1=blocks(1,H1)
B2=blocks(2,H2)
print("blocks ok")
def test(H,B,terms):
    v=zero.copy()
    for b,c in terms:v+=mult(c,dual(H,B,b))
    return v
def monomial(digits):
    return tuple(map(int,digits))
print('11111 via x4^5',dual(H1,B1,monomial('00004')))
for a in ['01012','01102','10012','10102']:
    print(a,dual(H1,B1,monomial(a)))
for a in ['10000','01000']:
    print('h² times',a,test(H2,B2,[(plus(monomial(a),h),c) for h,c in H2]))
def Z(j): return red(np.roll(one,j))
def v(i,j): return (2-i,i,2-j,j,0)
def b(i,j): return (-1)**(i+j)*dual(H1,B1,v(i,j))
T={(1,1):dual(H1,B1,monomial('00004'))}
for i in range(3):
 for j in range(3):
    e=Z(i+j-2)
    w=b(i,j)+mult(e,b(2-i,2-j))+mult(one+e,T[1,1]-b(1,1))
    assert (w%2==0).all()
    T[i,j]=w//2
for i in range(3):
 for j in range(3):
    assert (T[i,j]==T[j,i]).all()
    dif=T[i,j]-b(i,j)
    df0=T[0,0]-b(0,0)
    df1=T[0,1]-b(0,1)
    assert (dif==df0+mult(sum((Z(s) for s in range(i+j)),zero),df1-df0)).all()
    print(''.join(map(str,v(i,j)[:4]))+'1',(-1)**(i+j)*T[i,j])
c=[Z(2),2*(z+Z(2)),one+4*z+Z(2),2*(one+z),one]
w=[test(H2,B2,[(plus(monomial(a),h),s) for h,s in H2]) for a in ['10000','01000']]
w[0]-=mult(c[0],T[1,1])-mult(c[1],T[2,1])-mult(c[4],T[0,1])
w[1]-=-mult(c[0],T[2,1])-mult(c[3],T[0,1])+mult(c[4],T[1,1])
# c2 A+c3 B=w0; c1 A+c2 B=w1 ; A=ζ² B
D=mult(c[2],Z(2))+c[3]
M=Matrix([list(mult(D,Z(i))[:4]) for i in range(4)]).T
B=M.inv()*Matrix(list(w[0][:4]))
print(M.det(),B)
assert all(x.is_Integer for x in B)
B=np.array(list(map(int,B))+[0])
A=mult(B,Z(2))
print('00230',B,'00320',A)
assert (mult(c[1],A)+mult(c[2],B)==w[1]).all(),w[1]

# Verify all monomial representatives and the whole product I_2 * I_3.
table = {plus(v(i,j),monomial("00001")): (-1)**(i+j)*T[i,j]
         for i in range(3) for j in range(3)}
for e in ["01013","01103","10013","10103"]:
    table[monomial(e)]=dual(H1,B1,monomial(e[:-1]+"2"))
for i in range(2):
    table[monomial(["00230","23000"][i])]=B
    table[monomial(["00320","32000"][i])]=A
expected={
    "00230": [-530,-1470,-1470,-530],
    "01013": [-240,-240,0,480],
    "01103": [430,0,-190,-190],
    "02021": [1040,420,1040,0],
    "02111": [-1140,-1140,0,430],
    "02201": [2180,0,-590,-590],
    "11111": [1000,0,-500,-500],
}
for a,want in expected.items():
    assert list(table[monomial(a)][:4])==want
assert len(table)==17
for a,val in table.items():
    i,j,k,l,m=a
    assert (table[k,l,i,j,m]==val).all()
    assert (mult(Z(2*(i+k)+3*(j+l)),table[j,i,l,k,m])==val).all()

def lookup(e):
    if not invariant(e):return zero
    if max(e)>=4:
        j=e.index(max(e))
        e=tuple(1+x-5*(i==j) for i,x in enumerate(e))
    return table[e]
def gens(n):
    X=powers(1)
    for m in powers(n-1):yield [(plus(m,X[0]),one)]
    for i,j in product([1,3],repeat=2):
        for m in powers(n-2):
            yield [(plus(m,plus(X[i+a],X[j+b])),Z(b)) for a,b in product(range(2),repeat=2)]
checks=0
for H in gens(2):
    data=blocks(2,H)
    values={b:dual(H,data,b) for b in powers(3)}
    for terms in gens(3):
        lhs=sum(mult(c,values[b]) for b,c in terms)
        rhs=sum(mult(mult(c,r),lookup(plus(b,h))) for b,c in terms for h,r in H)
        assert (lhs==rhs).all(),(H,terms,lhs,rhs)
        checks+=1
assert checks == 315
print("Checked candidate entries on products I_2 I_3:", checks)
