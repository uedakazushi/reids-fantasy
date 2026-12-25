"""Widths and refined periods for M_2. Run from the repository root.

schoen.py checks the integral basis, the lines and the node/quadric degrees.
All matrix identities are tested over the integers. NumPy only proposes an
inverse numerator, which is checked before use. No output files required.
"""
from itertools import combinations
from math import gcd
import numpy as np
from sympy import Matrix
from schoen import B, D, Q, degree, P as node_table

seed = [1,5,10,16,27,34,43,44,49,51,60,64,71,74,77,80,87,97,98,109,110,112,117,118]
nodes = sorted(set(range(125)) - set(seed))
P = Q.extract(B, range(125))
d = D.extract(B, [0])
H = P[:, seed]
assert H.det(method="domain-ge") == -140
delta = 140
num = (delta*H.inv()) * Matrix.hstack(P[:,nodes], d)
assert all(t.is_Integer and abs(t) <= 140 for t in num)
C = np.array(num.tolist(), dtype=np.int64)
P = np.array(P.tolist(), dtype=np.int64)
d = np.array(list(d), dtype=np.int64)
assert abs(P).max() == 1 and abs(d).max() <= 2


def representatives():
    # Cramer's rule after replacing two columns, clearing denominators.
    # Each raw triple product is at most 140**3 in absolute value.
    x,y=np.array(list(combinations(range(101),2))).T
    a,b=C[:,x],C[:,y]
    c=C[:,-1]
    W={}
    count=0
    for i,j in combinations(range(24),2):
        h=a[i]*b[j]-a[j]*b[i]
        m=c[i]*b[j]-c[j]*b[i]
        l=a[i]*c[j]-a[j]*c[i]
        w=c[:,None]*h-a*m-b*l
        assert not np.any(w%delta)
        w//=delta
        w[i]=m; w[j]=l
        assert not np.any(w%delta)
        w//=delta
        assert not np.any(h%delta)
        h//=delta
        assert abs(w).max() <= 840 and abs(h).max() <= 280
        ok=(h!=0)&np.all(w!=0,axis=0)&(np.gcd(np.gcd.reduce(w,axis=0),h)==1)
        widths=(w*w).sum(axis=0)+2*h*h
        count+=int(ok.sum())
        for k in np.flatnonzero(ok):
            if int(widths[k]) not in W:
                best = seed.copy()
                best[i],best[j] = nodes[x[k]],nodes[y[k]]
                W[int(widths[k])]=(best,h[k],w[:,k].copy())
    assert count == 383192 and len(W) == 38390
    assert min(W) == 68 and max(W) == 157576
    print("Full primitive choices / different widths:", count, len(W))
    return W


def eg(a,b):
    if b==0: return (a,1,0)
    g,y,x=eg(b,a%b)
    return g,x,y-(a//b)*x


def bezout(q,c):
    coeff=[0]*len(c)
    g=abs(q)
    for j,t in enumerate(c):
        if g==1: break
        g,h,k=eg(int(t),g)
        coeff=[(k*b)%abs(q) for b in coeff]
        coeff[j]=h%abs(q)
    assert g==1 and (coeff@c-1)%abs(q)==0
    return np.array(coeff, dtype=np.int64)


def subsets(width,weights):
    # Cyclic shift by s adds the element s in Z/width.
    mask = (1<<width)-1
    bits = 1
    for s in weights:
        s = int(s)%width
        bits |= ((bits<<s)&mask) | (bits>>(width-s))
        if bits == mask:
            return width
    return bits.bit_count()


def horizontal_basis():
    # Three disjoint unimodular bases survive any two deletions in aggregate.
    remaining = nodes.copy()
    for sign in (-1,1,-1):
        N = Matrix(P[:,remaining])
        pivots = N.rref()[1]
        assert len(pivots)==24 and N[:,pivots].det(method="domain-ge")==sign
        remaining = [j for i,j in enumerate(remaining) if i not in pivots]


def check_refinements(reps):
    widths = sorted(w for w in reps if w%2)
    assert len(widths) == 17221 and widths[-1] == 155825
    horizontal_basis()
    total = signed = max_order = 0
    orbits = singles = widths_with_single = max_signed = 0
    x = np.array([20+degree(node_table[b],0)-51*degree(node_table[b],1)
                  for b in B],dtype=np.int64)
    for start in range(0,len(widths),128):
        part = widths[start:start+128]
        A,q,c = map(np.array,zip(*(reps[w] for w in part)))
        H = P[:,A].transpose(1,0,2)
        approx = np.linalg.inv(H)*q[:,None,None]
        assert np.isfinite(approx).all() and abs(approx).max() < 10000
        R = np.rint(approx).astype(np.int64)
        assert np.all(H@R == np.eye(24,dtype=np.int64)*q[:,None,None])
        assert np.all(R@d == c)
        for width,I,h,v,U,V in zip(part,A,q,c,R@P,R@x):
            # Relations have coefficients (t,-t,-a,1) on the two lines,
            # the 24 selected nodes and one unselected node.
            h = int(h)
            J = np.ones(125,dtype=bool)
            J[I] = False
            U = U[:,J]
            dual = bezout(h,v)
            t = (-dual@U)%abs(h)
            tstar = (-dual@V)%abs(h)
            astar = (V+tstar*v)//h
            assert np.all(P[:,I]@astar == x+tstar*d) and sum(astar)%5==0
            wstar = (2*int(tstar)+52)*h+int(v@astar)
            sstar = -int(astar.sum())//5
            E = v[:,None]*t+U
            assert not (E%h).any()
            a = E//h
            assert np.all(P[:,I]@a == d[:,None]*t+P[:,J])
            weights = 2*h*t+v@a
            assert subsets(width,2*weights) == width
            sm = -int(v.sum())//5
            s = (1-a.sum(axis=0))//5
            assert 5*sm == -v.sum() and np.all(5*s == 1-a.sum(axis=0))
            # Free part of the constant coefficient, before reduction modulo signs.
            g = width*s-sm*weights
            order = 2*int(abs(g).sum())//width
            max_order = max(max_order,order)
            divisor = gcd(width,sm)
            assert not (g%divisor).any()
            gstar = width*sstar-sm*wstar
            max_signed = max(max_signed,2*(int(abs(g).sum())+abs(gstar))//width)
            assert gstar%divisor==0
            # Reverse all signs together to make the offset nonnegative.
            offset = abs(gstar)//divisor
            bits, repeated, length = 1, 0, 0
            for shift in sorted(map(int,abs(g)//divisor)):
                add = bits << shift
                repeated |= (repeated << shift) | (bits & add)
                bits |= add
                length += shift
            count = bits.bit_count()
            inside = bits << offset
            fixed = int((offset+length)%2==0 and ((bits>>((offset+length)//2))&1))
            pairs = (inside & bits).bit_count()-fixed
            assert pairs%2==0
            distinct = count-pairs//2
            single = (bits & ~(inside | repeated)).bit_count()
            orbits += distinct
            singles += single
            widths_with_single += int(single>0)
            if width == 155825:
                assert (count,offset,distinct,single)==(1005431,187950,596691,838)
            total += count
            signed += (count+1)//2
    assert (max_signed,orbits,singles,widths_with_single)==(1718,5783540632,8534247,16889)
    print("Signed bound, free orbits, singles, widths:",max_signed,orbits,singles,widths_with_single)
    assert max_order == 994
    assert total == 8958804477 and signed == 4479410849
    print("Free coefficient labels / lower bound:",total,signed)
    bound = sum((w+1)//2 for w in widths)
    assert bound == 167289855
    print("Odd widths / largest / lower bound:", len(widths), widths[-1], bound)


def single_example():
    # Independent of the double exchange search and floating-point arithmetic.
    A = [1,5,63,16,27,34,43,44,103,51,60,64,71,74,77,80,87,97,98,109,110,112,117,118]
    J = sorted(set(range(125))-set(A))
    M = Q.extract(B,A)
    q = -int(M.det(method='domain-ge'))
    c = q*M.inv()*D.extract(B,[0])
    assert q == -135 and gcd(q,*c) == 1 and all(c)
    width = int(2*q*q+c.dot(c))
    assert width == 155825
    V = q*M.inv()*Q.extract(B,J)
    sums = {0}
    for j in range(len(J)):
        t = next(t for t in range(abs(q)) if all(x%q == 0 for x in t*c+V[:,j]))
        a = (t*c+V[:,j])/q
        weight = int(2*(2*t*q+c.dot(a)))
        sums |= {(u+weight)%width for u in sums}
        if len(sums) == width:
            print("Direct check: first",j+1,"curves suffice for",width,"residues")
            return
    raise AssertionError("incomplete residue set")


if __name__ == "__main__":
    single_example()
    check_refinements(representatives())
