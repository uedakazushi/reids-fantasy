"""Exact open-condition and codimension tests for pairs of rational curves."""
from itertools import combinations_with_replacement
import sympy as sp
from chains import P, kernel, np, reduce_left, require, sequence


def monomials(k):
    return list(combinations_with_replacement(range(5), k))


def curve(d, seq):
    return np.array([[next(seq) for j in range(d+1)] for i in range(5)], dtype=np.int64)


def restriction(c, k):
    def col(m):
        v = [1]
        for i in m:
            v = np.convolve(v, c[i]) % P
        return v
    return np.stack([col(m) for m in monomials(k)], axis=1)


def pencil(d):
    ker = kernel(restriction(curve(d, sequence(643*d)), 2))
    def matrix(v):
        mat = sp.zeros(5)
        for x,(i,j) in zip(v,monomials(2)):
            mat[i,j] += int(x)
            mat[j,i] += int(x)
        return mat
    t = sp.Symbol('t')
    f = sp.Poly((matrix(ker[:,0])+t*matrix(ker[:,1])).det(), t, modulus=P)
    require(f.degree() == 5 and f.gcd(f.diff()).degree() == 0)
    print(d, "square-free pencil")


def cubic_basis(d):
    ker = kernel(restriction(curve(d, sequence(643*d)), 3))
    four = monomials(4)
    mat = np.zeros((70,ker.shape[1]*5), dtype=np.int64)
    for i in range(5):
        for j,m in enumerate(monomials(3)):
            mat[four.index(tuple(sorted((i,)+m))), i::5] = ker[j]
    rank = len(reduce_left(mat,mat.shape[1])[1])
    require(rank == 69-4*d)
    print(d, "quartic rank", rank)
    return ker


def line_test(basis):
    # On a line of degree-seven maps, multiply each restricted cubic by s,t.
    seq = sequence(709)
    a, b = curve(7,seq), curve(7,seq)
    def products(u):
        vals = restriction((a+u*b) % P,3) @ basis % P
        mat = np.zeros((23,14),dtype=np.int64)
        mat[:-1,::2] = vals
        mat[1:,1::2] = vals
        return sp.Matrix(mat.tolist())
    values = [products(i) for i in range(4)]
    t = sp.Symbol('t')
    V = sp.Matrix([[i**j for j in range(4)] for i in range(4)]).inv_mod(P)
    coeff = V * sp.Matrix([list(x) for x in values]) % P
    polynomial = sum((sp.Matrix(23,14,list(coeff[j,:]))*t**j for j in range(4)),sp.zeros(23,14))
    minors = [sp.Poly(polynomial[i:i+10,i:i+10].det(method='domain-ge'), t, modulus=P) for i in (0,1)]
    require(minors[0].degree()==30 and minors[0].gcd(minors[1]).degree()==0)
    print("degree (7,9): rank at least 10 everywhere on the line")


if __name__ == '__main__':
    for d in (5,6):
        pencil(d)
    cubic_basis(8)
    line_test(cubic_basis(9))
