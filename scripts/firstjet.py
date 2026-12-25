"""Rational rank certificate for the logarithmic first jet at width 155825."""
from sympy import Matrix, zeros, eye, factorint
from schoen import B, P, Q, D

A = [1,5,63,16,27,34,43,44,103,51,60,64,71,74,77,80,87,97,98,109,110,112,117,118]
J = sorted(set(range(125))-set(A))
N = Q.extract(B,range(125))
d = D.extract(B,[0])
M = N[:,A]
h = -int(M.det(method="domain-ge"))
c = h*M.inv()*d
m = zeros(127,1)
for a,v in zip(A,c):
    m[a] = -v
m[125],m[126] = h,-h
k = m.dot(m)
assert k==155825 and h==-135

# A rational lift with line coefficients zero. Projecting off m removes
# any dependence on the lift. Columns of R are k times the projected lifts.
V = zeros(127,101)
for i,j in enumerate(J):
    V[j,i] = 1
    for a,x in zip(A,M.inv()*N[:,j]):
        V[a,i] = -x
R = k*V-m*(m.T*V)
assert m.T*R==zeros(1,101)
assert N*R[:125,:]+d*R[125,:]==zeros(24,101)
proj = eye(125)-N.T*(N*N.T).inv()*N
mr = proj*m[:125,:]
rr = proj*R[:125,:]


def tag(v):
    # Minimize among translates containing 0, after sorting all five entries.
    return min(tuple(sorted((x-y)%5 for x in v)) for y in v)


def line(p,k,pair):
    x,y = (p[1]-p[0]-k+2)%5-2,(p[3]-p[2]-k+2)%5-2
    if sorted((abs(x),abs(y)))!=pair:
        return 0
    return 1 if x*y>0 else -1

tags = sorted(set(tag(v) for v in P))
assert len(tags)==6
distances = [[tag([(x-y)%5 for x,y in zip(p,q)]) for q in P] for p in P]
geom = [Matrix([[1]*125])*R[:125,:], R[125,:]]
for a in tags:
    orbit = Matrix([[int(t==a) for t in row] for row in distances])
    geom.append(mr.T*orbit*rr)
for pair in ([1,1],[1,2],[2,2]):
    geom.append(Matrix([line(p,0,pair)-line(p,1,pair) for p in P]).T*rr)
primes = sorted({p for n in list(c)+[h] for p in factorint(abs(n))})
assert primes==[2,3,5,7,13,19,37,43,47,53,67,79,101,151]
logs = [Matrix([n*factorint(abs(n)).get(p,0) if n else 0 for n in m]).T*R
        for p in primes]
F = Matrix.vstack(*geom)
S = Matrix.vstack(F,*logs)
assert len(F.T.rref()[1])==7 and len(S.T.rref()[1])==21
cols = list(range(101))
sizes = []
while cols:
    pivots = S[:,cols].rref()[1]
    assert pivots
    sizes.append(len(pivots))
    cols = [j for i,j in enumerate(cols) if i not in pivots]
assert sizes==[21,21,21,21,17]
count = 5**4*6**11//2
assert count==113374080000
assert count+5783540632-596691==119157023941
print("Geometric and full ranks: 7, 21. Disjoint blocks:",sizes)
print("First-jet bound up to sign:",count)


def four_terms():
    # Enumerate all signed relations on four distinct indices, modulo overall sign.
    from itertools import combinations
    from ajflops import relation_data, keys
    indices,data = relation_data()
    assert indices==J
    K = keys(data)[:-1]
    buckets = {}
    relations = set()
    for i,j in combinations(range(101),2):
        for a,b in ((1,1),(1,-1),(-1,1),(-1,-1)):
            v = [a*x+b*y for x,y in zip(K[i],K[j])]
            key = (v[0], *(x%5 for x in v[1:]))
            prev = buckets.setdefault(key,[])
            for r,s,c0,d0 in prev:
                if len({i,j,r,s})<4:
                    continue
                terms = sorted([(i,a),(j,b),(r,-c0),(s,-d0)])
                relations.add(tuple((p,u*terms[0][1]) for p,u in terms))
            prev.append((i,j,a,b))
    assert len(relations)==25
    C = zeros(101,25)
    for j,terms in enumerate(sorted(relations)):
        for i,v in terms:
            C[i,j] = v
    assert all(x.is_Integer for x in R*C/k)
    assert (F*C)[:2,:]==zeros(2,25)
    assert len((F*C).rref()[1])==5
    N = Matrix.hstack(*(S*C).nullspace())
    assert N.shape==(25,6)
    # A rank <= 2 subset of rows lies in a plane spanned by two rows.
    largest = 0
    for i,j in combinations(range(25),2):
        plane = N[[i,j],:].nullspace()
        if len(plane)!=4:
            continue
        test = N*Matrix.hstack(*plane)
        largest = max(largest,sum(all(t==0 for t in row) for row in test.tolist()))
    assert largest==15
    print("Four-term relations, maximum rows in a plane:",len(relations),largest)


if __name__ == "__main__":
    four_terms()
