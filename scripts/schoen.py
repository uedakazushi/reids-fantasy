"""Verify the three equivariant 26-curve configurations on Schoen's resolution."""
from itertools import product
from sympy import Matrix, zeros

def parity(v):
    if len(set(v)) < 5:
        return 0
    return (-1)**sum(x > y for i,x in enumerate(v) for y in v[i+1:])

def node(i):
    x=i//25,i//5%5,i%5
    return (*x, -sum(x)%5, 0)

def key(x):
    return 25*x[0]+5*x[1]+x[2]

def invol(i):
    a,b,c,d,_=node(i)
    return key(((b+2)%5,(a+3)%5,(d+2)%5))

def degree(q,k):
    r,s=(q[0]-q[1]-k)%5,(q[2]-q[3]-k)%5
    if r*s==0:
        return 2 if r==s else 0
    return int((r*r+s*s)%5==0)

P=[node(i) for i in range(125)]
Q=Matrix([[parity([(x+y)%5 for x,y in zip(p,q)]) for p in P] for q in P])
assert all(Q[:,i]+Q[:,invol(i)]!=zeros(125,1) for i in range(125))
D=Matrix([degree(q,0)-degree(q,1) for q in P])
U=zeros(625,125)
for j,a in enumerate(product(range(5),repeat=4)):
    for mask in product(range(2),repeat=4):
        b=[x+y for x,y in zip(a,mask)]
        l=sum(b)%5
        if l in (0,1):
            U[j,key([(z+l)%5 for z in b])]+=(-1)**(sum(mask)+l)
assert Q*U.T==zeros(125,625)
B=[25*i+5*j+k for i,j,k in product(range(2),range(3),range(4))]
rows=U.T.rref()[1]   # lexicographically first independent rows
assert len(rows)==101
cases=[
   (26,[2,5,23,32,33,36,38,56,60,80,85,110], [1,-1,-1,1,1,1,1,1,1,1,-1,-1]),
   (32,[2,10,14,15,23,24,26,32,45,52,55,85], [-1,1,1,1,1,1,2,-1,-1,-1,1,1]),
   (2198,[1,3,14,15,22,24,27,35,37,52,61,81], [7,-8,3,-5,23,-2,-5,6,-8,-7,-10,-12])]
for w,I,c in cases:
    J=I+list(map(invol,I))
    assert len(set(J))==24 and all(c)
    A=sorted(J)
    L=[v for v in range(125) if v not in A]
    detU=U.extract(rows,L).det(method='domain-ge')
    detQ=Q.extract(B,A).det(method='domain-ge')
    assert abs(detU)==abs(detQ)==1
    assert Q.extract(range(125),J)*Matrix(c+[-x for x in c])==D
    assert 2+2*sum(x*x for x in c)==w
    print('Schoen width, det U, det Q:',w,detU,detQ)
