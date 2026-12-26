"""可約ファイバーがあり H^4(X,ℤ)=0 の場合の楕円曲線商の候補。

Python 3.8 以上。外部データと追加パッケージは不要。
超越格子 L とその双対の間の中間格子を列挙し、H²(X,ℤ)=0 のときは
局所余不変群を使って候補を絞る。三次元での実現は判定しない。
入力は Shimada–Zhang, https://arxiv.org/pdf/math/0007171, Table 2 の
番号順に 根格子の型:MWの位数:超越格子のGram行列の成分A,B,C。
"""

from fractions import Fraction
from functools import lru_cache
from itertools import product
from math import gcd, prod
import re


TABLE = """
A3A3A3A3A3A3:16:4,0,4 A1A1A4A4A4A4:5:10,0,10 A2A2A3A3A4A4:1:60,0,60 A1A1A1A5A5A5:12:2,0,6 A2A2A2A2A5A5:9:6,0,6
A3A5A5A5:6:4,0,6 A1A1A3A3A5A5:4:12,0,12 A1A2A2A3A5A5:6:6,0,12 A4A4A5A5:1:30,0,30 A2A2A4A5A5:3:6,0,30
A1A3A4A5A5:2:12,0,30 A1A2A3A3A4A5:2:24,12,36 A6A6A6:7:2,1,4 A1A1A2A2A6A6:1:42,0,42 A3A3A6A6:1:28,0,28
A2A4A6A6:1:28,7,28 A1A1A2A4A4A6:1:50,20,50 A1A3A4A4A6:1:10,0,140 A1A3A4A4A6:1:20,0,70 A2A3A3A4A6:1:24,12,76
A1A2A2A3A4A6:1:30,0,84 A1A1A5A5A6:2:12,6,24 A1A3A3A5A6:2:4,0,84 A1A2A4A5A6:1:30,0,42 A1A2A4A5A6:1:18,6,72
A3A4A5A6:1:12,0,70 A1A1A1A1A7A7:8:4,0,4 A2A2A7A7:1:24,0,24 A2A2A7A7:2:12,0,12 A1A3A7A7:8:2,0,4
A1A1A3A3A3A7:8:4,0,8 A2A3A3A3A7:4:4,0,24 A2A2A3A4A7:1:12,0,120 A1A1A2A3A4A7:2:20,0,24 A1A5A5A7:2:6,0,24
A1A1A1A3A5A7:4:8,0,12 A1A2A3A5A7:2:12,0,24 A1A1A4A5A7:2:2,0,120 A2A4A5A7:1:6,0,120 A2A4A5A7:1:24,0,30
A1A2A2A6A7:1:24,0,42 A1A1A3A6A7:2:12,4,20 A2A3A6A7:1:4,0,168 A1A4A6A7:1:2,0,280 A1A4A6A7:1:18,4,32
A5A6A7:1:16,4,22 A1A1A8A8:1:18,0,18 A1A1A8A8:3:4,2,10 A1A2A2A2A3A8:3:12,0,18 A1A1A4A4A8:1:20,10,50
A2A2A2A4A8:3:12,3,12 A1A2A3A4A8:1:6,0,180 A1A2A2A5A8:3:6,0,18 A2A3A5A8:3:4,0,18 A1A4A5A8:1:18,0,30
A1A1A2A6A8:1:18,0,42 A1A3A6A8:1:10,4,52 A4A6A8:1:18,9,22 A1A2A7A8:1:18,0,24 A9A9:1:10,0,10
A9A9:5:2,0,2 A1A2A3A3A9:2:4,0,60 A1A1A2A2A3A9:2:6,0,60 A1A4A4A9:5:2,0,10 A1A1A1A2A4A9:2:20,10,20
A1A1A3A4A9:2:10,0,20 A1A1A2A5A9:2:12,6,18 A1A3A5A9:2:10,0,12 A4A5A9:1:10,0,30 A4A5A9:2:10,5,10
A1A1A1A6A9:2:4,2,36 A1A2A6A9:1:10,0,42 A3A6A9:1:2,0,140 A2A7A9:1:10,0,24 A1A8A9:1:10,0,18
A2A3A3A10:1:24,12,28 A1A2A2A3A10:1:12,0,66 A4A4A10:1:10,5,30 A2A2A4A10:1:6,3,84 A2A2A4A10:1:24,9,24
A1A1A2A4A10:1:2,0,330 A1A3A4A10:1:20,0,22 A1A3A4A10:1:12,4,38 A1A2A5A10:1:6,0,66 A1A2A5A10:1:18,6,24
A3A5A10:1:4,0,66 A3A5A10:1:12,0,22 A1A1A6A10:1:12,2,26 A2A6A10:1:4,1,58 A2A6A10:1:16,5,16
A1A7A10:1:2,0,88 A1A7A10:1:10,2,18 A8A10:1:10,1,10 A1A2A2A2A11:3:6,0,12 A1A1A1A2A2A11:6:2,0,12
A1A3A3A11:4:4,0,6 A2A2A3A11:3:4,0,12 A2A2A3A11:6:4,2,4 A1A1A2A3A11:4:6,0,6 A1A1A2A3A11:2:12,0,12
A1A1A1A4A11:2:6,0,20 A1A2A4A11:1:12,0,30 A1A1A5A11:2:6,0,12 A1A1A5A11:6:2,0,4 A2A5A11:3:4,0,6
A1A6A11:1:4,0,42 A1A1A2A2A12:1:12,6,42 A1A2A3A12:1:6,0,52 A1A1A4A12:1:2,0,130 A1A1A4A12:1:18,8,18
A2A4A12:1:6,3,34 A1A5A12:1:10,2,16 A6A12:1:2,1,46 A1A2A2A13:1:6,0,42 A1A2A2A13:2:6,3,12
A1A1A1A2A13:2:2,0,42 A1A1A3A13:2:6,2,10 A2A3A13:1:4,0,42 A1A4A13:1:2,0,70 A1A4A13:1:8,2,18
A1A4A13:2:2,1,18 A5A13:1:4,2,22 A2A2A14:3:4,1,4 A1A1A2A14:1:12,6,18 A1A1A2A14:3:2,0,10
A1A3A14:1:10,0,12 A4A14:1:10,5,10 A1A1A1A15:4:2,0,4 A1A2A15:1:10,2,10 A1A2A15:2:4,0,6
A3A15:4:2,0,2 A1A1A16:1:2,0,34 A1A1A16:1:4,2,18 A2A16:1:6,3,10 A1A17:1:4,2,10
A1A17:3:2,0,2 A18:1:2,1,10 A4A4D5D5:1:20,0,20 A3A5A5D5:2:12,0,12 A4A4A5D5:1:20,0,30
A1A3A4A5D5:2:12,0,20 A1A6A6D5:1:14,0,28 A2A2A3A6D5:1:12,0,84 A1A2A4A6D5:1:20,0,42 A2A5A6D5:1:6,0,84
A2A5A6D5:1:12,0,42 A1A7D5D5:4:2,0,8 A1A2A3A7D5:4:6,0,8 A1A1A4A7D5:2:8,0,20 A8D5D5:1:8,4,20
A1A4A8D5:1:2,0,180 A1A4A8D5:1:18,0,20 A5A8D5:1:12,0,18 A2A2A9D5:1:6,0,60 A1A1A2A9D5:2:2,0,60
A1A3A9D5:2:8,4,12 A4A9D5:1:10,0,20 A1A2A10D5:1:14,4,20 A1A1A11D5:4:2,0,6 A2A11D5:2:6,0,6
A1A12D5:1:2,0,52 A1A12D5:1:6,2,18 A13D5:1:6,2,10 D6D6D6:4:2,0,2 A3A3D6D6:4:4,0,4
A2A2A4A4D6:1:30,0,30 A1A1A5A5D6:4:6,0,6 A1A3A3A5D6:4:4,0,12 A3A4A5D6:2:4,0,30 A6A6D6:1:14,0,14
A2A4A6D6:1:6,0,70 A1A2A2A7D6:2:6,0,24 A2A3A7D6:2:4,0,24 A1A4A7D6:2:6,2,14 A4A8D6:1:4,2,46
A1A2A9D6:2:6,0,10 A1A2A9D6:2:4,2,16 A3A9D6:2:4,0,10 A2A10D6:1:6,0,22 A1A11D6:2:4,0,6
A12D6:1:4,2,14 A2A5D5D6:2:6,0,12 A7D5D6:2:4,0,8 A2A2D7D7:1:12,0,12 A2A3A3A3D7:4:8,4,8
A1A2A4A4D7:1:10,0,60 A2A3A6D7:1:8,4,44 A1A4A6D7:1:4,0,70 A5A6D7:1:2,0,84 A1A1A2A7D7:2:4,0,24
A1A3A7D7:4:2,0,8 A1A1A9D7:2:4,0,10 A2A9D7:1:2,0,60 A1A10D7:1:4,0,22 A11D7:4:2,1,2
A1A5D5D7:2:4,0,12 A5D6D7:2:2,0,12 A1A1D8D8:4:2,0,2 A2A2A3A3D8:2:12,0,12 A5A5D8:2:6,0,6
A1A1A3A5D8:4:2,0,12 A1A4A5D8:2:2,0,30 A2A2A6D8:1:12,6,24 A1A2A7D8:2:2,0,24 A1A9D8:2:2,0,10
D5D5D8:2:4,0,4 A1A3D6D8:4:2,0,4 D9D9:1:4,0,4 A1A2A2A4D9:1:12,0,30 A1A3A5D9:2:4,0,12
A4A5D9:1:4,0,30 A1A2A6D9:1:4,0,42 A1A1A7D9:2:4,0,8 A1A8D9:1:4,0,18 A9D9:1:4,0,10
A4D5D9:1:4,0,20 A1A1A3A3D10:4:4,0,4 A4A4D10:1:10,0,10 A1A3A4D10:2:2,0,20 A1A1A1A5D10:4:4,2,4
A3A5D10:2:2,0,12 A2A6D10:1:2,0,42 A8D10:1:2,0,18 A1A2D5D10:2:4,0,6 A2D6D10:2:2,0,6
A1D7D10:2:2,0,4 A2A2A3D11:1:12,0,12 A1A2A4D11:1:6,0,20 A2A5D11:1:6,0,12 A1A6D11:1:6,2,10
A1A1A2A2D12:2:6,0,6 A1A2A3D12:2:4,0,6 A1A1A4D12:2:4,2,6 A1D5D12:2:2,0,4 D6D12:2:2,0,2
A1A4D13:1:2,0,20 A5D13:1:2,0,12 D5D13:1:4,0,4 A2A2D14:1:6,0,6 A1A1A2D14:2:2,0,6
A1A3D14:2:2,0,4 A4D14:1:4,2,6 A1A2D15:1:4,0,6 A1A1D16:2:2,0,2 A2D16:2:2,1,2
A1D17:1:2,0,4 D18:1:2,0,2 E6E6E6:3:2,1,2 A3A3E6E6:1:12,0,12 A1A3A4A4E6:1:20,0,30
A1A5E6E6:3:2,0,6 A2A5A5E6:3:6,0,6 A2A2A3A5E6:3:6,0,12 A3A4A5E6:1:12,0,30 A6E6E6:1:6,3,12
A1A2A3A6E6:1:6,0,84 A1A2A3A6E6:1:12,0,42 A1A1A4A6E6:1:20,10,26 A2A4A6E6:1:18,3,18 A1A5A6E6:1:6,0,42
A1A4A7E6:1:2,0,120 A5A7E6:1:6,0,24 A2A2A8E6:3:6,3,6 A1A1A2A8E6:3:2,0,18 A1A3A8E6:1:12,0,18
A4A8E6:1:12,3,12 A1A2A9E6:1:12,6,18 A3A9E6:1:10,0,12 A1A1A10E6:1:2,0,66 A2A10E6:1:6,3,18
A1A11E6:1:6,0,12 A1A11E6:3:2,0,4 A12E6:1:4,1,10 A3A4D5E6:1:12,0,20 A1A6D5E6:1:2,0,84
A7D5E6:1:8,0,12 D6E6E6:1:6,0,6 A2A4D6E6:1:6,0,30 A6D6E6:1:4,2,22 A1A4D7E6:1:4,0,30
D5D7E6:1:4,0,12 A4D8E6:1:8,2,8 A1A2D9E6:1:6,0,12 A3D9E6:1:4,0,12 A1D11E6:1:2,0,12
D12E6:1:4,2,4 A2A2E7E7:1:6,0,6 A1A3E7E7:2:2,0,4 A4E7E7:1:4,2,6 A1A3A3A4E7:2:4,0,20
A2A2A3A4E7:1:12,0,30 A3A3A5E7:2:4,0,12 A1A2A3A5E7:2:6,0,12 A1A1A4A5E7:2:8,2,8 A2A4A5E7:1:6,0,30
A1A2A2A6E7:1:6,0,42 A2A3A6E7:1:4,0,42 A1A4A6E7:1:2,0,70 A1A4A6E7:1:8,2,18 A5A6E7:1:4,2,22
A2A2A7E7:1:6,0,24 A1A1A2A7E7:2:2,0,24 A1A3A7E7:2:4,0,8 A4A7E7:1:6,2,14 A1A2A8E7:1:6,0,18
A3A8E7:1:4,0,18 A1A1A9E7:2:2,0,10 A2A9E7:1:6,0,10 A2A9E7:2:4,1,4 A1A10E7:1:2,0,22
A1A10E7:1:6,2,8 A11E7:1:4,0,6 D4E7E7:2:2,0,2 A2A4D5E7:1:6,0,20 A1A5D5E7:2:2,0,12
A6D5E7:1:6,2,10 A2A3D6E7:2:4,0,6 A5D6E7:2:4,2,4 D5D6E7:2:2,0,4 A1A3D7E7:2:4,0,4
A4D7E7:1:2,0,20 A1A2D8E7:2:2,0,6 A2D9E7:1:4,0,6 A1D10E7:2:2,0,2 D11E7:1:2,0,4
A2A3E6E7:1:6,0,12 A1A4E6E7:1:2,0,30 A5E6E7:1:6,0,6 D5E6E7:1:2,0,12 A1A1E8E8:1:2,0,2
A2E8E8:1:2,1,2 A2A2A3A3E8:1:12,0,12 A1A1A4A4E8:1:10,0,10 A1A2A3A4E8:1:6,0,20 A5A5E8:1:6,0,6
A2A3A5E8:1:6,0,12 A1A4A5E8:1:2,0,30 A2A2A6E8:1:6,3,12 A1A1A2A6E8:1:2,0,42 A1A3A6E8:1:6,2,10
A4A6E8:1:2,1,18 A1A2A7E8:1:2,0,24 A1A1A8E8:1:2,0,18 A2A8E8:1:6,3,6 A1A9E8:1:2,0,10
A10E8:1:2,1,6 D5D5E8:1:4,0,4 A1A4D5E8:1:2,0,20 A5D5E8:1:2,0,12 A2A2D6E8:1:6,0,6
A4D6E8:1:4,2,6 A1A2D7E8:1:4,0,6 A1D9E8:1:2,0,4 D10E8:1:2,0,2 A1A3E6E8:1:2,0,12
A4E6E8:1:2,1,8 D4E6E8:1:4,2,4 A1A2E7E8:1:2,0,6 A3E7E8:1:2,0,4
""".split()


def component(root):
    family, rank = root[0], int(root[1:])
    if family == 'A':
        return rank + 1
    if family == 'D':
        return 4
    return 9 - rank


def lcm_of(numbers):
    result = 1
    for v in numbers:
        result *= v // gcd(result, v)
    return result


def exponent(root, order):
    # D_{2r} の判別群は (ℤ/2)^2。他の根格子では巡回群。
    if root.startswith("D") and int(root[1:]) % 2 == 0:
        return min(order, 2)
    return order


def allowed(roots, h, kappa_zero):
    """M/L の位数、冪指数の倍数、L#/M の冪指数、局所部分群の型。"""
    factors = [component(root) for root in roots]
    # 唯一の可約値の根格子が空でもよい。
    for exceptional in range(-1, len(roots)):
        options = []
        for i, root in enumerate(roots):
            choices = divisors(factors[i])
            if i != exceptional:
                if root.startswith("A") and (kappa_zero or int(root[1:]) >= 3):
                    choices = [1]
                if root.startswith("D") and root != "D4":
                    choices = [1, 2]
            options.append(choices)
        for sizes in product(*options):
            other = [v for i, v in enumerate(sizes) if i != exceptional]
            if prod(other) != lcm_of(other) or prod(sizes) % h:
                continue
            e = lcm_of(exponent(r, k) for r, k in zip(roots, sizes))
            f = lcm_of(exponent(r, d // k) for r, d, k in zip(roots, factors, sizes))
            group = tuple(sorted((r, k) for r, k in zip(roots, sizes) if k > 1))
            yield prod(sizes) // h, e, f, group


def strata():
    for row in TABLE:
        ade, h, entries = row.split(":")
        roots = re.findall(r"[ADE]\d+", ade)
        assert "".join(roots) == ade and sum(int(r[1:]) for r in roots) == 18
        A, B, C = map(int, entries.split(","))
        assert prod(map(component, roots)) == int(h)**2 * (A*C - B*B)
        yield roots, int(h), (A, B, C)


GRAM = sorted({g for _, _, g in strata()})


def divisors(n):
    return [k for k in range(1, n + 1) if n % k == 0]


def intermediate_forms(A, B, C):
    """N=GM の基底で det(G) 倍した M の二次式を返す。"""
    det = A * C - B * B
    # Gℤ² ⊂ N ⊂ ℤ²。列の Hermite 標準形の基底 (x,0),(z,y) を列挙。
    # 第2座標では y が B,C を割り、指数 xy は det を割る。
    count = 0
    for y in divisors(gcd(B, C)):
        for x in divisors(det // y):
            for z in range(x):
                if (A - z * (B // y)) % x or (B - z * (C // y)) % x:
                    continue
                count += 1
                # adj(G) を N に制限した二次式 a X² + b XY + c Y²。
                a = C * x * x
                b = 2 * x * (C * z - B * y)
                c = C * z * z - 2 * B * y * z + A * y * y
                assert 4 * a * c - b * b == 4 * det * (x * y) ** 2
                # M/L と L#/M の群の冪指数を Smith 不変因子から求める。
                index = det // (x * y)
                u, v = B // y, C // y
                s = gcd(gcd((A - z*u) // x, (B - z*v) // x), gcd(u, v))
                yield a, b, c, index, index // s, x * y // gcd(gcd(x, z), y), (x, y, z)

    # 独立な個数検査。判別群の Smith 不変因子は m, det/m。
    # 第1因子との交わりの指数 i と第2因子への射影の位数 j を
    # 固定した部分群は ℤ/j → ℤ/i の準同型と一対一に対応する。
    m = gcd(gcd(A, B), C)
    assert count == sum(gcd(i, j) for i in divisors(m) for j in divisors(det // m))


def reduced(a, b, c):
    """原始化し、SL₂(ℤ) に関する正定値二元形式の被約代表をとる。"""
    g = gcd(gcd(a, b), c)
    a, b, c = a // g, b // g, c // g
    while True:
        # X を X+qY に替えて −a < b ≤ a にする。
        q = (a - b) // (2 * a)
        c += q * (b + a * q)
        b += 2 * a * q
        if c >= a:
            return a, abs(b) if c == a else b, c
        a, b, c = c, -b, a


def local_tests(kappa_zero):
    tests = {}
    for roots, h, gram in strata():
        tests.setdefault(gram, set()).update(allowed(roots, h, kappa_zero))
    return tests


def multiplicative_tests():
    """K_X 自明で K3 の特異値が全て乗法型。可約な値では整数分裂。"""
    tests = {g: set() for g in GRAM}
    for roots, h, gram in strata():
        if len(roots) > 6 or any(not r.startswith("A") for r in roots):
            continue
        widths = [component(r) for r in roots] + [1] * (6 - len(roots))
        assert sum(widths) == 24
        for n in set(widths):
            if n % h:
                continue
            other = widths.copy()
            other.remove(n)
            group = (("A" + str(n-1), n),) if n > 1 else ()
            tests[gram].add((n // h, n, lcm_of(other), group))
    return tests


def blocks(root, k):
    """正定値 ADE 判別形式の位数 k の部分群。巡回直和の位数と分数値二次式。"""
    family, rank = root[0], int(root[1:])
    d = component(root)
    if family == 'D' and rank % 2 == 0:
        if k == 4:
            # ベクトルとスピノル。和のノルムも rank/4（法 2）。
            yield (2, 2), (Fraction(1), Fraction(-1), Fraction(rank, 4))
        else:
            assert k == 2
            for length in {Fraction(1), Fraction(rank, 4)}:
                yield (2,), (length,)
        return
    generator = {'A': rank, 'D': rank, 'E': 4 if rank == 6 else 3}[family]
    yield (k,), (Fraction(generator, d)*(d//k)**2,)


@lru_cache(None)
def elements(group):
    """各元を位数と自己対で索引。零群も含める。"""
    answers = []
    for parts in product(*(blocks(r, k) for r, k in group)):
        moduli = tuple(m for dim, _ in parts for m in dim)
        values = {}
        by_type = {}
        for u in product(*(range(d) for d in moduli)):
            length = Fraction(0)
            j = 0
            for dim, q in parts:
                length += q[0]*u[j]**2
                if len(dim) == 2:
                    length += q[1]*u[j]*u[j+1]+q[2]*u[j+1]**2
                j += len(dim)
            order = lcm_of(m // gcd(a, m) for m, a in zip(moduli, u))
            values[u] = length % 2
            by_type.setdefault((order, values[u]), []).append(u)
        answers.append((moduli, values, by_type))
    return answers


def embedding(gram, quadratic, basis, index, group):
    """M の二つの基底像の行先を列挙し、関係、生成位数、二次形式を調べる。"""
    A, B, C = gram
    det = A*C-B*B
    x, y, z = basis
    a, b, c = quadratic
    # G^{-1}H の列の位数と H^{-1}G の列の関係。
    left = (det // gcd(det, gcd(C*x, B*x)), Fraction(a, det) % 2)
    right = (det // gcd(det, gcd(C*z-B*y, A*y-B*z)), Fraction(c, det) % 2)
    both = Fraction(a+b+c, det) % 2
    relations = (((A-z*(B//y))//x, B//y), ((B-z*(C//y))//x, C//y))
    for moduli, values, by_type in elements(group):
        for u, v in product(by_type.get(left, ()), by_type.get(right, ())):
            def combine(i, j):
                return tuple((i*s+j*t) % m for s, t, m in zip(u, v, moduli))
            if values[combine(1, 1)] != both or any(any(combine(*r)) for r in relations):
                continue
            if len({combine(i, j) for i in range(left[0]) for j in range(right[0])}) == index:
                return True
    return False


def candidates(grams, tests=None, refined=False):
    forms = set()
    for A, B, C in grams:
        det = A * C - B * B
        for u, v, w, index, e, f, basis in intermediate_forms(A, B, C):
            if tests is not None and not any(
                    index == i and m % e == 0 and f == n and
                    (not refined or embedding((A, B, C), (u, v, w), basis, index, group))
                    for i, m, n, group in tests[A, B, C]):
                continue
            # 等方直線の二つの選択を許す。複素共役を同一視しない。
            for sign in (1, -1):
                a, b, c = reduced(u, sign * v, w)
                d = 4 * a * c - b * b
                assert 0 < a <= c and -a < b <= a and (a < c or b >= 0)
                assert gcd(gcd(a, b), c) == 1 and d > 0
                assert (det if det % 2 else 4 * det) % d == 0
                forms.add((a, b, c))
    return forms, {b * b - 4 * a * c for a, b, c in forms}


if __name__ == "__main__":
    assert len(TABLE) == 359 and len({row.split(":")[0] for row in TABLE}) == 325
    count = sum(1 for g in GRAM for _ in intermediate_forms(*g))
    assert count == 9511
    assert all(0 <= 2 * B <= A <= C and A > 0 and A % 2 == C % 2 == 0
               for A, B, C in GRAM)
    determinants = {A * C - B * B for A, B, C in GRAM}
    assert (len(GRAM), len(determinants), max(determinants)) == (169, 100, 3600)
    forms, discs = candidates(GRAM)
    assert (len(forms), len(discs), -min(discs)) == (1322, 160, 14400)
    print(f"Gram 行列 {len(GRAM)} 種、行列式 {len(determinants)} 種、最大 {max(determinants)}")
    print(f"楕円曲線 {len(forms)} 類、整環判別式 {len(discs)} 種、絶対値最大 {-min(discs)}")

    for kappa_zero in (False, True):
        local, local_discs = candidates(GRAM, local_tests(kappa_zero))
        expected = (751, 137, -6720) if kappa_zero else (1254, 157, -10080)
        assert (len(local), len(local_discs), min(local_discs)) == expected
        assert local <= forms
        case = "H²=0、κ=0" if kappa_zero else "H²=0"
        print(f"{case} で {len(local)} 類、整環判別式 {len(local_discs)} 種")

    for name, tests, expected in (
            ("H²=0", local_tests(False), (909, 157, -10080)),
            ("H²=0、κ=0", local_tests(True), (608, 137, -6720)),
            ("H²=0、K自明、K3乗法型", multiplicative_tests(), (403, 122, -6720))):
        allowed_forms, discs = candidates(GRAM, tests, refined=True)
        assert (len(allowed_forms), len(discs), min(discs)) == expected
        assert (1, 1, 5) in allowed_forms
        assert allowed_forms <= candidates(GRAM, tests)[0]
        print(f"判別形式込み {name} で {len(allowed_forms)} 類、整環判別式 {len(discs)} 種")

    # 局所条件から d=3,4,11,19 の場合、d=h² det(G), det(G)≥3 より h=1。
    small, small_discs = candidates((A, B, C) for A, B, C in GRAM
                                    if A * C - B * B in (3, 4, 11, 19))
    assert len(small) == 5 and small_discs == {-3, -4, -11, -16, -19}
    print(f"追加条件下で {len(small)} 類、整環判別式 {sorted(small_discs, reverse=True)}")
    print("被約代表", sorted(small))
