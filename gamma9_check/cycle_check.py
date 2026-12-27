"""Test of c_{k,1} = [n^k] C_k(n) for queens, written from the formulas, using none of Arellano's code.

On a finite n x n board, let W_l = 1 + z sum_{v in l} H_v, H_v = prod of W over the four lines through v, and
B_{lr} = z H_v if the lines l != r (different directions) meet at the cell v. Then
    T_k(n) = (-1)^(k-1) (k-1)! [z^(k-1)] sum_v H_v                       (trees: flats of dimension k+1)
    R_k(n) = (-1)^k k! [z^k] ( tr B^2 / 8 + sum_{m>=3} tr B^m / (2m) )   (one cycle: dimension k)
and c_{k,1} = lim R_k(n)/n^k. In each residue class R_k is a polynomial of degree k with no n^(k-1) term (each flat's
count has none), so R_k/n^k is fitted in floating point by 1, n^-2, ..., n^-k over n in one class.
"""
import sys
import numpy as np
from fractions import Fraction as F
from math import factorial


def tree_and_cycle(n, K, dtype=float):
    """{k: (T_k, R_k)} for k <= K; exact with dtype=object."""
    L = 6 * n - 2
    x, y = np.divmod(np.arange(n * n), n)
    ids = [x, n + y, 2 * n + x + y, 5 * n - 2 + x - y]
    one = 1 if dtype is object else 1.0
    W = [np.full(L, one, dtype=dtype)]
    H = []

    def conv(a, b, d):
        return sum(a[i] * b[d - i] for i in range(d + 1))
    for d in range(K):
        w = [[W[e][i] for e in range(d + 1)] for i in ids]
        ab = [conv(w[0], w[1], e) for e in range(d + 1)]
        cd = [conv(w[2], w[3], e) for e in range(d + 1)]
        h = conv(ab, cd, d)
        H.append(h)
        new = np.zeros(L, dtype=dtype) if dtype is not object else np.array([0] * L, dtype=object)
        for i in ids:
            np.add.at(new, i, h)
        W.append(new)
    B = {}
    for d in range(1, K):       # coefficient of z^d in B
        M = np.zeros((L, L)) if dtype is not object else np.array([[0] * L for _ in range(L)], dtype=object)
        for a in range(4):
            for b in range(4):
                if a != b:
                    M[ids[a], ids[b]] = H[d - 1]
        B[d] = M
    P = {1: B}
    for l in range(2, (K + 1) // 2 + 1):
        P[l] = {d: sum(P[l - 1][d - e] @ B[e] for e in range(1, d - l + 2)) for d in range(l, K - l // 2 + 1)}
        P[l] = {d: v for d, v in P[l].items()}
    out = {}
    for k in range(2, K + 1):
        s = 0
        for m in range(2, k + 1):
            a, b = m // 2, m - m // 2
            tr = sum((P[a][u] * P[b][k - u]).sum() for u in range(a, k - b + 1))
            s = s + (F(int(tr), 8 if m == 2 else 2 * m) if dtype is object else tr / (8 if m == 2 else 2 * m))
        out[k] = ((-1) ** (k - 1) * factorial(k - 1) * H[k - 1].sum(), (-1) ** k * factorial(k) * s)
    return out


# k <= 8: from the eight-queens generating functions (GF log, see assemble_check.py); k = 9: Arellano's value
C1 = {2: F(3), 3: F(-73), 4: F(6440, 3), 5: F(-699793, 9), 6: F(152223586, 45), 7: F(-155253879829, 900),
      8: F(307044584411492, 30375), 9: F(-5697543507717955661, 8505000)}

if __name__ == '__main__':
    step = int(sys.argv[1]) if len(sys.argv) > 1 else 24
    cnt = int(sys.argv[2]) if len(sys.argv) > 2 else 12
    ns = [step * j for j in range(2, cnt + 2)]
    data = {n: tree_and_cycle(n, 9) for n in ns}
    for k in range(2, 10):
        rows = np.array([[1.0] + [(step / n) ** e for e in range(2, k + 1)] for n in ns])
        rhs = np.array([data[n][k][1] / float(n) ** k for n in ns])
        c = np.linalg.lstsq(rows, rhs, rcond=None)[0][0]
        print(f'k={k}  fitted {c:.8f}  exact claim {float(C1[k]):.8f}  relative diff {c / float(C1[k]) - 1:.1e}', flush=True)
