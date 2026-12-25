"""Regular Yukawa tensor for the twelve-term quadrangle, in the polynomial directions."""
from fractions import Fraction
from itertools import product
from sympy import zeros
from firstjet import N, P, h, d, m

b = zeros(125, 1)
for j in [12, -23, 25, 26, -31, -47, -56, 68, 91, -95, -106, 111]:
    b[abs(j)] = 1 if j > 0 else -1
assert N*b == zeros(24, 1) and sum(b) == 0
indices = [i for i in range(125) if b[i] == 0]
I = [indices[j] for j in N[:, indices].rref()[1]]
assert N[:, I].det(method="domain-ge") == -1
v = m[:125, :]
for i, t in zip(I, N[:, I].inv()*d):
    v[i] += h*t
assert N*v == zeros(24, 1) and all(x*y == 0 for x, y in zip(b, v))
assert all((x-y) % 27 == 0 for x, y in zip(m, [*v, 0, 0]))
print("Unimodular complement:", I)


def char(a):
    return tuple((x-a[4]) % 5 for x in a)


mon = {char(a): a for a in product(range(4), repeat=5) if sum(a) == 5}
assert len(mon) == 101


# Coefficients in Z[z]/(z^5-1), without the denominator 125.
def fourier(w):
    out = {}
    for a in mon.values():
        f = [0]*5
        for x, p in zip(w, P):
            f[-sum(i*j for i, j in zip(a, p)) % 5] += int(x)
        out[a] = f
    return out


def mul(x, y):
    return [sum(x[i]*y[(j-i) % 5] for i in range(5)) for j in range(5)]


def reduce(f, den):
    # Descend to Q[z]/(1+z+z^2+z^3+z^4).
    return [Fraction(x-f[4], den*125**3) for x in f[:4]]


fb, fv = fourier(b), fourier(v)
jac, correction = [0]*5, [0]*5
for a in mon.values():
    for c in mon.values():
        g = mon.get(char(tuple(-i-j for i, j in zip(a, c))))
        if g is None:
            continue
        r = (a[4]+c[4]+g[4]) % 5
        assert all((i+j+k) % 5 == r for i, j, k in zip(a, c, g))
        for i, t in enumerate(mul(mul(fb[a], fv[c]), fv[g])):
            jac[i] += (3-r)*t
            correction[i] += sum((x-1)**2 for x in a)*t

jac, correction = reduce(jac, 1), reduce(correction, 10)
assert [x*3125 for x in jac] == [-229234, 851932, 141588, -468206]
assert [x*625 for x in correction] == [11349, 0, 22698, 22698]
res = [x-y for x, y in zip(jac, correction)]
assert [x*3125 for x in res] == [-285979, 851932, 28098, -581696]
red = [x.numerator*pow(x.denominator, -1, 27) % 27 for x in res]
assert red == [7, 23, 9, 5]
print("Jacobian term, pole correction:", jac, correction)
print("Difference and reduction mod 27:", res, red)
