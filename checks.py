# -*- coding: utf-8 -*-
"""高阶 abc 稿件复核。Python 3.10+，仅标准库，无网络请求，无文件写入。

    python checks.py             # 所有检查，含三点边界的有限穷举
    python checks.py --quick     # 跳过有限穷举

这里的计算只检查明确列出的有限情形。一般结论的证明和限制见审查报告。
"""
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations
from math import comb, gcd, isqrt
import sys


def primitive(v):
    d = gcd(*v)
    return tuple(x // d for x in v) if d else tuple(v)


def nondegenerate(v):
    # 非空真子集与其补集等价，只需搜索不含最后一项的非空子集。
    return sum(v) == 0 and all(sum(z) for r in range(1, len(v))
                               for z in combinations(v[:-1], r))


def ord_p(a, p):
    assert a
    v = 0
    while a % p == 0:
        v += 1
        a //= p
    return v


def lower_bounds():
    # 由 1 + t^d 的二阶递推得到的系数，逐一做整数恒等式与真子和测试。
    cases = 0
    for n in range(3, 11):
        d = 2*n - 5
        coeff = [(-1)**(j+1) * (d * comb(d-j, j) // (d-j))
                 for j in range(1, n-2)]
        for k in range(5, 46):
            t = 2**k
            c = t+1
            z = [1, t**d, -c**d] + [a*t**j*c**(d-2*j)
                                      for j, a in enumerate(coeff, 1)]
            assert len(z) == n and gcd(*z) == 1 and nondegenerate(z)
            cases += 1
    for k in range(10):
        c = 2**(3**k) + 1
        assert ord_p(c, 3) == k+1 and c*c > 3*(c-1)
    print("Power identities / nondegenerate tuples:", cases)
    print("Endpoint test: v_3(2^(3^k)+1) = k+1, 0 <= k <= 9")


def hypothesis():
    # P_T 首一、常数 1，无有理根等价于在 1 和 -1 处均非零。
    for T in range(4, 1004):
        def f(x):
            return x**3 - T*x*x + (T-1)*x + 1
        assert f(0) == f(1) == 1 and f(-1) == 1-2*T != 0
    print("Cubic unit checks: 4 <= T <= 1003")


def determinant(A):
    if len(A) == 1:
        return A[0][0]
    return sum((-1)**i * x * determinant([r[:i]+r[i+1:] for r in A[1:]])
               for i, x in enumerate(A[0]) if x)


def cofactors(A):
    return tuple((-1)**i * determinant([r[:i]+r[i+1:] for r in A])
                 for i in range(len(A)+1))


def scale(v, a):
    return tuple(x*a for x in v)


def frames():
    # P^1 x P^1，f=(x,y,xy,-(1+x)(1+y),1)。
    # X=x*d/dx, Y=y*d/dy, u=1+x. X'Y' = u^(-2)XY - x*u^(-3)Y.
    count = 0
    for x in map(Q, (-5, -2, 1, 2, 3, 5, 7, 11)):
        for y in map(Q, (-4, -2, 1, 3, 4, 8)):
            u, w = 1+x, 1+y
            f = (x, y, x*y, -u*w, 1)
            one = (1,)*5
            X = (1, 0, 1, x/u, 0)
            Y = (0, 1, 1, y/w, 0)
            XY = (0, 0, 1, x*y/(u*w), 0)
            p = cofactors([one, X, Y, XY])
            assert p == scale(f, -1/(u*w))
            newXY = tuple(a/u**2 - x*b/u**3 for a,b in zip(XY,Y))
            assert cofactors([one, scale(X,1/u), scale(Y,1/u), newXY]) == scale(p,1/u**4)
            assert cofactors([one, scale(X,1/u), Y, newXY]) == scale(p,1/u**3)
            count += 1
    print("Frame checks over Q (orders 4 and 3):", count)


def padic():
    # P^1 上 G=XY((X-Y)^2+Y^2)。取 i^2=-1, i=2 mod 5，alpha=1+i。
    # (2+i)^m=a+bi 给出 x=a+b,y=b 且 x-alpha*y=(2-i)^m。
    a,b = 1,0
    for m in range(1, 101):
        a,b = 2*a-b, a+2*b
        x,y = a+b,b
        B = max(abs(x),abs(y))
        g = (x-y)**2+y*y
        z = (x*x, -2*x*y, 2*y*y, -g)
        assert g == 5**m and B*B <= 2*g and gcd(x,y) == gcd(*z) == 1
        assert nondegenerate(z) and x*y != 0
    print("Gaussian integer checks: m = 1,...,100")
    # 另做原稿的格点论证。逐层提升 i，扫描可由网格相减得到的向量。
    # 模数 M=5^m，令 y>0 即可（可改符号），|x|,|y|<=ceil(sqrt(M))。
    root, M = 2, 5
    positive_t = 0
    for m in range(1, 17):
        if m > 1:
            root = next(root+k*M for k in range(5)
                        if ((root+k*M)**2+1) % (5*M) == 0)
            M *= 5
        lim = isqrt(M-1)+1
        found = False
        for yy in range(1, lim+1):
            z = (1+root)*yy % M
            for xx in (z,z-M):
                if abs(xx) > lim:
                    continue
                found = True
                b = gcd(xx,yy)
                t = ord_p(b,5)
                x,y = xx//b, yy//b
                B = max(abs(x),abs(y))
                assert B*B*5**(2*t) <= 4*M
                assert (x-(1+root)*y) % (M//5**t) == 0
                assert ((x-y)**2+y*y) % (M//5**t) == 0
                positive_t += int(t>0)
        assert found
    print("Pigeonhole grid: 1 <= m <= 16, t>0 hits:", positive_t)
    # 在另一个多项式上构造 t>0 的检验，避免只测试原始向量。
    # X^2-626Y^2 在 5 进有根 alpha=1 (mod 625)，取 m=5，(5,5)。
    alpha = next(i for i in range(1,5**6,5) if (i**2-626) % 5**6 == 0)
    assert ord_p(5-5*alpha, 5) == 5 and 5**2 <= 5**5
    assert ord_p(1-alpha,5) == ord_p(1-626,5) == 4
    print("Explicit non-primitive grid difference: m=5, t=1, (5,5) -> (1,1)")


def circuit(columns):
    """整数消元。返回唯一关系的互素系数。秩不足或有零系数则返回 None。"""
    n = len(columns)
    basis = {}
    for j, poly in enumerate(columns):
        a = poly + tuple(int(i == j) for i in range(n))
        for k in range(len(poly)):
            value = a[k]
            if not value:
                continue
            if k not in basis:
                basis[k] = a
                break
            row = basis[k]
            common = gcd(row[k],value)
            v,w = row[k]//common, value//common
            a = tuple(v*b-w*c for b,c in zip(a,row))
        else:
            if j < n-1 or not all(a[-n:]):
                return None
            rel = primitive(a[-n:])
            assert all(sum(v*t for v,t in zip(rel,r)) == 0 for r in zip(*columns))
            return rel
    return None


def search(n,d):
    # 三个标记点对应 X=0, Y=0, X+Y=0，齐次单项式用 (a,b,c) 表示。
    # 必要条件：每个点至少有两项非零。若恰有两项非零，
    # 两项之比在该点的一阶导非零，故至少有一项为一阶零。
    groups = [[],[],[]]
    vec = {}
    for a in range(d+1):
        for b in range(d-a+1):
            c = d-a-b
            e = (a,b,c)
            groups[e.count(0)].append(e)
            vec[e] = (0,)*a + tuple(comb(c,k) for k in range(c+1)) + (0,)*b
    inside,edge,corner = groups
    count = Counter()
    for j in range(4):
        for co in combinations(corner,j):
            for k in range(max(0,6-2*j), n-j+1):
                for ed in combinations(edge,k):
                    bd = co+ed
                    parts = tuple(zip(*bd))
                    if any(v.count(0)<2 for v in parts):
                        continue
                    count['boundary'] += comb(len(inside), n-j-k)
                    need = tuple(i for i,v in enumerate(parts) if v.count(0)==2 and 1 not in v)
                    if need and j+k==n:
                        continue
                    for inner in combinations(inside,n-j-k):
                        if any(all(z[i]!=1 for z in inner) for i in need):
                            continue
                        count['rank_tests'] += 1
                        if circuit([vec[z] for z in bd+inner]) is not None:
                            count['circuits'] += 1
    return tuple(count[k] for k in ('boundary','rank_tests','circuits'))


def main():
    if not __debug__:
        raise SystemExit("Run without the -O flag so assertions are enabled.")
    hypothesis()
    lower_bounds()
    frames()
    padic()
    if '--quick' not in sys.argv:
        print("n d  after_boundary  rank_tests  full_support_circuits")
        for n in range(3,7):
            for d in range(2*n-5,comb(n-1,2)+2):
                counts = search(n,d)
                print(n,d,*counts,flush=True)
                if d == 2*n-5:
                    assert counts[-1] > 0
                if d > comb(n-1,2):
                    assert counts[-1] == 0
    print("All selected checks passed.")


if __name__ == "__main__":
    main()
