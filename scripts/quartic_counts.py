"""Genus-zero degree-four localization for the five CICYs. Python 3.8+."""
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations, combinations_with_replacement, permutations
from math import comb, factorial, prod


# Equations, numbers of lines and conics. Order as in rational-quartics.tex.
INPUTS = [((5,),2875,609250), ((2,4),1280,92288), ((3,3),1053,52812),
          ((2,2,3),720,22428), ((2,2,2,2),512,9728)]
# Add vertex j+1 with the indicated parent, weight d. Divide by the
# automorphisms of the underlying edge-weighted, uncolored tree.
TREES = {
    1: [([(0,1)],2)],
    2: [([(0,2)],2), ([(0,1),(0,1)],2)],
    3: [([(0,3)],2), ([(0,2),(0,1)],1),
        ([(0,1),(1,1),(2,1)],2), ([(0,1),(0,1),(0,1)],6)],
    4: [([(0,4)],2), ([(0,3),(0,1)],1), ([(0,2),(0,2)],2),
        ([(0,2),(1,1),(2,1)],1), ([(0,1),(1,2),(2,1)],2),
        ([(0,2),(0,1),(0,1)],2), ([(0,1),(1,1),(2,1),(3,1)],2),
        ([(0,1),(0,1),(0,1),(3,1)],2), ([(0,1),(0,1),(0,1),(0,1)],24)]
}


def check_trees():
    """Verify the finite list up to n=5 by orders of automorphisms and Cayley."""
    for degree, shapes in TREES.items():
        labelled = [0]*(degree+1)
        seen = set()
        for edges, order in shapes:
            n = len(edges)+1

            def renumber(p):
                return tuple(sorted((min(p[i],p[j]),max(p[i],p[j]),d)
                                    for j,(i,d) in enumerate(edges,1)))

            orbit = {renumber(p) for p in permutations(range(n))}
            assert len(orbit)*order == factorial(n)
            assert min(orbit) not in seen
            seen.add(min(orbit))
            labelled[n-1] += len(orbit)
        for k in range(1,degree+1):
            assert labelled[k] == (k+1)**(k-1)*comb(degree-1,k-1)


def treesum(weights, degrees, total):
    """Set degrees=() for the Chow form calculation on a plane."""
    plane = not degrees
    if plane:
        assert len(weights) == 3 and total == 4
        monomial_product = prod(sum(idx) for idx in combinations_with_replacement(weights,4))

    @lru_cache(None)
    def edge(i, j, d):
        num = (-1)**d * d**(2*d)
        den = d*factorial(d)**2 * (i-j)**(2*d)
        for k in weights:
            if k not in (i,j):
                num *= d**(d+1)
                den *= prod(p*i+(d-p)*j-d*k for p in range(d+1))
        for a in degrees:
            num *= prod(p*i+(a*d-p)*j for p in range(a*d+1))
            den *= d**(a*d+1)
        return Q(num,den)

    @lru_cache(None)
    def vertex(i, flags):
        ell = len(flags)
        invw = [Q(d,i-j) for j,d in flags]
        ratio = Q(prod(i-k for k in weights if i!=k),prod(a*i for a in degrees))
        return ratio**(ell-1) * sum(invw)**(ell-3) * prod(invw)

    def shape(edges):
        assert sum(d for _,d in edges) == total
        adj = [[] for _ in range(len(edges)+1)]
        for k,(j,d) in enumerate(edges,1):
            assert 0 <= j < k
            adj[j].append((k,d))
            adj[k].append((j,d))

        def label(labels, value):
            if len(labels) == len(adj):
                for i, incident in enumerate(adj):
                    value *= vertex(labels[i],tuple((labels[j],d) for j,d in incident))
                if plane:
                    w = sum(d*(sum(weights)-labels[j]-labels[k])
                            for k,(j,d) in enumerate(edges,1))
                    assert monomial_product % w == 0
                    value *= monomial_product//w
                return value
            parent,d = edges[len(labels)-1]
            i = labels[parent]
            return sum(label(labels+(j,),value*edge(i,j,d)) for j in weights if j!=i)
        return sum(label((i,),Q(1)) for i in weights)

    result = sum(shape(edges)/aut for edges,aut in TREES[total])
    edge.cache_clear()
    vertex.cache_clear()
    return result


def plane_count(weights):
    def factor(plane):
        ordinary = prod(sum(p) for p in combinations_with_replacement(plane,2))
        tangent = prod(i-j for i in plane for j in weights if j not in plane)
        return Q(ordinary,tangent)
    return sum(factor(p)*treesum(p,(),4) for p in combinations(weights,3))


def plane_class():
    def determinant(columns):
        (a,b,c),(d,e,f),(g,h,i) = zip(*columns)
        return a*(e*i-f*h)-b*(d*i-f*g)+c*(d*h-e*g)
    rows = []
    for w in [(1,5,25),(1,7,49),(1,5,31)]:
        c1 = sum(w)
        c2 = sum(i*j for i,j in combinations(w,2))
        val = treesum(w,(),4)
        rows.append((c1**3, c1*c2, prod(w), val))
        print("plane weights",w,"top Chern number",val)
    columns = list(zip(*rows))
    det = determinant(columns[:3])
    assert det == -2045055936
    constants = []
    for i in range(3):
        numerator = columns[:i]+[columns[3]]+columns[i+1:3]
        constants.append(Q(determinant(numerator),det))
    assert constants == [1152,816,1232]
    a,b,c = constants
    assert (27*a+9*b+c)/64 == 620
    assert (27*a + 9*b + c)/16 == 2480
    assert (9*a + 2*b)/4 == 3000 and (3*b+c)/4 == 920
    return 2*(8*a+4*b)


def count(base):
    weights = tuple(base**j for j in range(8))
    planar = plane_count(weights[:6])
    print('base',base,'plane rational quartics (2,4)',planar,flush=True)
    result = [planar]
    for case,(D,L,B) in enumerate(INPUTS):
        wt = weights[:4+len(D)]
        assert treesum(wt,D,1)==L
        assert treesum(wt,D,2)==B+Q(L,8)
        T = treesum(wt,D,3)-Q(L,27)
        assert T == [317206375,15655168,6424326,1611504,416256][case]
        degree4 = treesum(wt,D,4)
        all_simple = degree4-Q(B,8)-Q(L,64)
        embedded = all_simple-(planar if D==(2,4) else 0)
        print(D, T, degree4, all_simple, embedded, flush=True)
        assert embedded.denominator==1
        result.append(embedded)
    return result


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError("Please enable assertions.")
    check_trees()
    expected = [24960,242467530000,3883877568,1139448384,168199200,25703936]
    assert plane_class()==expected[0]
    assert count(7)==expected and count(11)==expected
