"""Verify the three 26-curve configurations and the 27-curve test on Schoen's resolution."""
from itertools import combinations, product
from math import gcd
from sympy import Matrix, eye, zeros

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

# Nested configurations and the 27-curve calculation in papers/sections/nested.tex.
# Work in the integral basis (L1, E_i for i in A), with signed E_i as above.
sets = [set(I + list(map(invol, I))) for _, I, _ in cases]
assert [len(a | b) for a,b in combinations(sets, 2)] == [40,48,40]
assert len(set.union(*sets)) == 56
width, I, c = cases[2]
A = I + list(map(invol, I))
extra = 118
assert extra not in set.union(*sets)
coeff = Matrix(c + [-x for x in c])
u = Q.extract(B,A).inv() * Q.extract(B,[extra])
assert all(x.is_Integer for x in u)
assert Q.extract(range(125),A)*u == Q[:,extra]
# The first and last relation rows fix the two independent integer parameters.
classes = Matrix.hstack(Matrix([1,*coeff]), Matrix([1,*([0]*24)]),
                        Matrix.vstack(zeros(1,24),eye(24)), Matrix([0,*u]))
relations = Matrix.vstack(Matrix([[1,0],[-1,0]]),
                         -Matrix.hstack(coeff,u),Matrix([[0,1]]))
assert classes*relations == zeros(25,2)
labels = ["L0","L1",*A,extra]
groups = {}
for j,(x,y) in enumerate(relations.tolist()):
    d = gcd(x,y) * (1 if x>0 or (x==0 and y>0) else -1)
    assert d
    groups.setdefault((x//d,y//d),[]).append(j)
assert sorted(map(len,groups.values())) == [1]*11+[2,2,12]
widths = {}
for (x,y), omit in groups.items():
    r = relations * Matrix([y,-x])
    assert [i for i,v in enumerate(r) if not v] == omit
    assert gcd(*r) == 1
    if len(omit) == 1:
        j = omit[0]
        keep = [i for i in range(27) if i!=j]
        # Independent check by all maximal minors of the remaining classes.
        sub = classes[:, keep]
        determinants = [sub[:, [k for k in range(26) if k!=i]].det(method='domain-ge')
                        for i in range(26)]
        assert gcd(*determinants) == 1
        assert [abs(x) for x in determinants] == [abs(r[k]) for k in keep]
        widths[labels[j]] = int(r.dot(r))
assert widths == {15:4063,19:6637,22:7143,24:2818,41:7573,44:1746,74:1383,
                  81:2006,102:1618,116:1583,118:2198}
print("27 curves, 14 distinct kernels, 11 primitive deletions:", sorted(widths.items()))

# A lift of E_118 - sum u_i E_i to a cycle on the Dwork smoothing.
d = zeros(1, 125)
d[0, extra] = 1
for i, value in zip(A, u):
    d[0, i] = -value
complement = [i for i in range(125) if i not in A]
h = d[:, complement] * U.extract(rows, complement).inv()
assert h * U.extract(rows, range(125)) == d
sums = [0] * 5
for j, value in zip(rows, h):
    sums[sum(j//(5**i)%5 for i in range(4)) % 5] += value
assert sums == [2, 0, -3, -5, -2]
print("Dwork cycle coefficients by residue class:", sums)

# Quadratic interpolation of the invariant I in research/NOTES.md, section 4.
# The columns with prime valuations record the logarithmic correction.
directions = [(1,0),(1,2),(1,-2),(1,-3),(1,5),(1,-5),(2,-5),
              (1,-12),(1,-23),(1,-10),(2,-23)]
primes = (2,3,5,7,11,13,17,19)


def log_column(m,p):
    total = 0
    for value in m:
        n = abs(int(value))
        while n and n%p == 0:
            total += int(value)**2
            n //= p
    return total


block = []
for a,b in directions:
    m = relations*Matrix([a,b])
    assert list(m).count(0)==1 and m.dot(m)==widths[labels[list(m).index(0)]]
    block.append([a*a,a*b,b*b]+[log_column(m,p) for p in primes])
assert Matrix(block).det(method='domain-ge') == -467190581051632711402829700
print("Quadratic and logarithmic interpolation determinant mod 43:", Matrix(block).det()%43)
