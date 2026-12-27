"""Exact finite-board test of the tree + one-cycle reduction, independent of the argument for it.

If the reduction is right, D_k(n) = C_k(n) - T_k(n) - R_k(n) is a sum over flats of dimension <= k-1, so it has degree
<= k-1 in n and D_k(n)/n^(k-1) levels off; a wrong R_k would make it grow linearly. C_k(n) is exact: a_q(n) for q <= 8
comes from the generating functions, a_9(n) from count9.c. T_k and R_k are as in cycle_check.py, in integer arithmetic.
Second table: the same with the two-piece cycles not halved, as a check that the test can detect that error.
"""
import os
from fractions import Fraction as F
from math import factorial
from multiprocessing import Pool
from cycle_check import tree_and_cycle

DATA = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'data', 'queens', 'gf_q{}.txt')
A9 = {9: 352, 10: 56832, 11: 3634976, 12: 107305664, 13: 1845677332, 14: 21676979904, 15: 190053914328}
NM = 15


def counts():
    a = {0: [1] * (NM + 1), 1: [n * n for n in range(NM + 1)]}
    for q in range(2, 9):
        with open(DATA.format(q)) as f:
            P, D = (list(map(int, line.split())) for line in f.read().strip().split('\n')[:2])
        s = []
        for n in range(NM + 1):
            s.append((P[n] if n < len(P) else 0) - sum(D[i] * s[n - i] for i in range(1, min(n, len(D) - 1) + 1)))
        a[q] = s
    a[9] = [A9.get(n, 0) for n in range(NM + 1)]
    return a


def pair_term(n, k):
    """(-1)^k k! [z^k] tr(B^2)/8 = (-1)^k k! (12/8) sum_v [z^(k-2)] H_v^2."""
    W = {}
    cells = [((0, x), (1, y), (2, x + y), (3, x - y)) for x in range(n) for y in range(n)]
    for c in cells:
        for i in c:
            W[i] = [1]
    H = [[] for _ in cells]
    for d in range(k - 1):
        for c, h in zip(cells, H):
            p = [1] + [0] * d
            for i in c:
                p = [sum(p[u] * W[i][e - u] for u in range(e + 1)) for e in range(d + 1)]
            h.append(p[d])
        for w in W.values():
            w.append(0)
        for c, h in zip(cells, H):
            for i in c:
                W[i][-1] += h[d]
    return F((-1) ** k * factorial(k) * 12, 8) * sum(sum(h[u] * h[k - 2 - u] for u in range(k - 1)) for h in H)


def row(n):
    a, C = counts(), {}
    for k in range(1, 10):
        C[k] = factorial(k - 1) * (k * a[k][n] - sum(F(C[j], factorial(j - 1)) * a[k - j][n] for j in range(1, k)))
    tc = tree_and_cycle(n, 9, object)
    D = {k: C[k] - tc[k][0] - tc[k][1] for k in range(2, 10)}
    return n, D, {k: D[k] - pair_term(n, k) for k in D}


if __name__ == '__main__':
    with Pool(6) as p:
        rows = p.map(row, range(1, NM + 1), chunksize=1)
    for title, j in (('D_k(n)/n^(k-1), k = 2..9', 1), ('same, two-piece cycles not halved', 2)):
        print(title)
        for r in rows:
            print(f'{r[0]:3}', *(f'{float(r[j][k] / F(r[0]) ** (k - 1)):13.6g}' for k in range(2, 10)))
