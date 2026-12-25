"""Exact relative period labels for the 101 residual curves of width 155825.

The underlying integral lattice and relation checks are in schoen.py.
The order bound for the nontorsion candidate is verified by order.py.
"""
from itertools import product
from sympy import Matrix, zeros
from schoen import B,D,Q,U,rows,cases,invol,P,degree


def disjoint(line, k):
    # The two lines impose ratios in mu_10 on the edges of a graph.
    # A component supports a nonzero solution iff it contains neither
    # vanishing coordinate and every ratio is consistent.
    graph = [(0,1,k),(2,3,k)]+line
    omitted = next(i for i in range(5) if all(i not in (a,b) for a,b,r in line))
    for start in range(5):
        x = {start:0}
        for _ in range(5):
            for i,j,r in graph:
                if i in x:
                    x.setdefault(j,(x[i]+5+2*r)%10)
                if j in x:
                    x.setdefault(i,(x[j]-5-2*r)%10)
        if 4 in x or omitted in x:
            continue
        if all((x[i]+5+2*r-x[j])%10==0 for i,j,r in graph if i in x):
            return False
    return True


def check_lines(R,c,h,weights):
    # All lines of the Schoen quintic contained in a coordinate hyperplane.
    forbidden = {s*w%155825 for w in weights for s in (1,-1)}
    n = 0
    for v in range(5):
        rest = [i for i in range(5) if i!=v]
        for z in rest[1:]:
            i = rest[0]
            p,r = [j for j in rest if j not in (i,z)]
            for k,l in product(range(5),repeat=2):
                line = [(i,z,k),(p,r,l)]
                if not (disjoint(line,0) and disjoint(line,1)):
                    continue
                def diff(q):
                    q1 = (q[i],q[z]+k,q[p],q[r]+l)
                    return degree(q1,0)-degree(q,1)
                V = R*Matrix([diff(P[b]) for b in B])
                t = next(t for t in range(abs(h)) if all(x%h==0 for x in V+t*c))
                w = int((2*t+1)*h+c.dot((V+t*c)/h))
                assert w%155825 not in forbidden
                n += 1
    assert n==304
    print("Coordinate lines disjoint from both contracted lines:",n,"no signed weight match")


def relation_data():
    # Eliminate the two lines via the width 26 relation (Abel-Jacobi zero).
    _,base,coeff = cases[0]
    I = base + list(map(invol,base))
    line = zeros(125,1)
    for i,x in zip(I,coeff+[-x for x in coeff]):
        line[i] = x
    assert Q*line == D and sum(line) == 0
    # A diagonal sign preserving ker Q is constant on each circuit below.
    basis = Q.extract(B,I)
    assert abs(basis.det(method='domain-ge')) == 1
    change = basis.inv()*Q.extract(B,range(125))
    reached = {I[0]}
    while True:
        old = len(reached)
        for j in range(125):
            support = {j} | {p for p,x in zip(I,change[:,j]) if x}
            if reached & support:
                reached |= support
        if len(reached) == old:
            break
    assert len(reached)==125
    # Columns are the 101 relative relations followed by m.
    A = [1,5,63,16,27,34,43,44,103,51,60,64,71,74,77,80,87,97,98,109,110,112,117,118]
    J = sorted(set(range(125))-set(A))
    M = Q.extract(B,A)
    h = -int(M.det(method='domain-ge'))
    R = h*M.inv()
    c = R*D.extract(B,[0])
    V = R*Q.extract(B,J)
    assert h == -135 and 2*h*h+c.dot(c) == 155825
    # Wang class for the pair.
    x = Matrix([20+degree(P[b],0)-51*degree(P[b],1) for b in B])
    a_star = Matrix([-35,-80,-25,-52,37,-114,101,69,65,-74,-13,-2,
                     -105,-23,0,28,-81,11,-75,-66,-141,-60,67,43])
    assert M*a_star == 104*D.extract(B,[0]) + x
    assert (2*104+52)*h + c.dot(a_star) == -146875
    assert (-146875)%155825 == 8950
    W = zeros(125,102)
    weights = []
    for i,j in enumerate(J):
        t = next(t for t in range(abs(h)) if all(x%h == 0 for x in t*c+V[:,i]))
        a = (t*c+V[:,i])/h
        W[j,i] = 1
        for k,x in zip(A,a):
            W[k,i] = -x
        W[:,i] += t*line
        weights.append(int(2*h*t+c.dot(a)))
    for k,x in zip(A,c):
        W[k,101] = -x
    W[:,101] += h*line
    assert Q*W == zeros(125,102)
    # Lift via the 101 independent Pham rows, then group rows by sum modulo 5.
    L = sorted(set(range(125))-set(I))
    T = U.extract(rows,L).T.inv()*W.extract(L,range(102))
    assert all(x.is_Integer for x in T)
    assert U.extract(rows,range(125)).T*T == W
    H = zeros(5,102)
    for i,r in enumerate(rows):
        k = sum(r//(5**j)%5 for j in range(4))%5
        H[k,:] += T[i,:]
    labels = []
    for i in range(102):
        x,_,y,z,t = map(int,H[:,i])
        s = x-y+2*z-2*t
        assert 5*s == sum(W[:,i])
        labels.append((s,(y-2*z+t)%5,(z-t)%5))
    assert labels.pop() == (-105,0,0)
    data = list(zip(weights,labels))
    assert all(w%155825 for w in weights)
    pairs = [(i,j) for i,x in zip(J,weights) for j,y in zip(J,weights)
             if i<j and ((x-y)%155825==0 or (x+y)%155825==0)]
    assert pairs == [(47,91),(89,121)]
    assert [data[J.index(i)] for i in (47,91,89,121)] == [
        (-120095,(81,2,4)), (-120095,(81,4,4)),
        (-119960,(81,2,0)), (-119960,(81,3,0))]
    print("Signed single-curve ties:",pairs,"distinguished by AJ. Wang residue: 8950")
    check_lines(R,c,h,weights)
    # The correction 10(H^2-5L_1)+105(L_0-L_1) has a lift with
    # coefficient sum zero, vanishing AJ and all coefficients divisible by 5.
    # Only -a_star is needed modulo 5; s_star uses the exact sum.
    b = zeros(125,1)
    for j,x in zip(A,a_star):
        b[j] = -x
    assert sum(b)==525
    lam = U.extract(rows,L).T.inv()*b.extract(L,[0])
    assert all(x%5==0 for x in U.extract(rows,range(125)).T*lam-b)
    hs = [0]*5
    for r,coeff in zip(rows,lam):
        hs[sum(r//(5**j)%5 for j in range(4))%5] += int(coeff)
    assert hs==[-473,0,292,-443,-858]
    assert (hs[2]-2*hs[3]+hs[4])%5==(hs[3]-hs[4])%5==0
    return J,data+[(-146875,(105,0,0))]


def keys(data):
    e = pow(21,-1,31165)
    result = []
    for w,(s,u,v) in data:
        g = 31165*s+21*w
        d,rem = divmod(w-e*g,31165)
        assert not rem
        result.append((g,d%5,u,v))
    assert result[-1] == (187950,0,0,0)
    return result

def counts(labels,star):
    # T: reachable sums; R: sums attained by at least two different subsets.
    # Slot d+5*u+25*v, bit g.  Replace each key by the one with positive g.
    T = [1]+[0]*124
    R = [0]*125
    A = [0]*4
    for g,d,u,v in labels:
        assert g
        if g<0:
            g,d,u,v = -g,-d,-u,-v
        A[0] += g
        for k,b in enumerate((d,u,v),1):
            A[k] = (A[k]+b)%5
        sources = [(i-d)%5 + 5*((i//5-u)%5) + 25*((i//25-v)%5) for i in range(125)]
        R = [R[i] | (R[j]<<g) | (T[i] & (T[j]<<g)) for i,j in enumerate(sources)]
        T = [T[i] | (T[j]<<g) for i,j in enumerate(sources)]
    assert A==[1012026,3,3,1]
    # Reflection y -> A+star-y. Its image of T is star+T.
    assert star==(187950,0,0,0)
    fixed = [(A[0]+star[0])//2]+[(3*x)%5 for x in A[1:]]
    assert fixed==[599988,4,4,3] and (T[4+5*4+25*3]>>fixed[0])&1
    n = sum(t.bit_count() for t in T)
    overlap = sum((t & (t<<star[0])).bit_count() for t in T)
    orbits = n-(overlap-1)//2
    singles = sum((t & ~(r | (t<<star[0]))).bit_count() for t,r in zip(T,R))
    assert (n,overlap,orbits,singles)==(124360647,100866897,73927199,162191)
    assert 5783540632-596691+orbits==5856871140
    assert 8534247-838+singles==8695600
    print("Labels, reflected overlap, orbits, unique orientations:",n,overlap,orbits,singles)

def minimum_support(J,labels,star):
    zero = (0,0,0,0)

    def plus(a,b,sign=1):
        return (a[0]+sign*b[0], *((a[i]+sign*b[i])%5 for i in range(1,4)))

    signed = {plus(zero,b,s) for b in labels for s in (-1,1)}
    assert len(signed)==202 and zero not in signed
    assert all(plus(x,y) not in signed for x in signed for y in signed)
    K = dict(zip(J,labels))
    assert plus(K[3],K[41])==plus(K[9],K[84])

    # Negative action: bound the first coordinate of the unchosen terms.
    order = sorted(labels,key=lambda x:-abs(x[0]))
    sums = [0]
    for a in order:
        sums.append(sums[-1]+abs(a[0]))

    def possible(start,k,target):
        if k==0:
            return target==zero
        for i in range(start,len(order)-k+1):
            if sums[i+k]-sums[i]<abs(target[0]):
                break
            for sign in (1,-1):
                if possible(i+1,k-1,plus(target,order[i],sign)):
                    return True
        return False
    assert not any(possible(0,k,star) for k in range(9))
    value = zero
    for j in (18,122,113,39,83,20,9,14,-47):
        value = plus(value,K[abs(j)],1 if j>0 else -1)
    assert value==star
    print("Minimum supports in the two necessary tests: 4 and 9")


if __name__ == "__main__":
    J,data = relation_data()
    labels = keys(data)
    star = labels.pop()
    minimum_support(J,labels,star)
    counts(labels,star)
