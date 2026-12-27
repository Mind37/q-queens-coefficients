"""c_{k,1} = [n^k] C_k(n) as an exact fraction, from finite boards only (no integrals, no floating-point results).

R_k(n), the one-cycle part of C_k(n) (see cycle_check.py), is a finite integer matrix trace. It is a quasipolynomial in n
of degree k with constant leading coefficient c_{k,1}, and R_k(-n) = (-1)^k R_k(n) (Ehrhart reciprocity: {1..n} is both
the closed dilate n-1 and the open dilate n+1), so boards n = 1..N give 2N+1 consecutive terms. Modulo each prime we
find the least linear recurrence (Berlekamp-Massey) and require many spare terms, check that its characteristic
polynomial is a product of cyclotomic polynomials with (x-1)^(k+1), read c_{k,1} off the pole at 1, and combine primes.

Matrix products are done in double precision on residues below 2^20, so every sum is an exact integer below 2^53.

Usage: python3 c91_exact.py N nprimes [K]
"""
import sys
import time
import numpy as np
from fractions import Fraction as F
from math import factorial, isqrt

np.seterr(all='ignore')     # Accelerate raises spurious flags in matmul; results are range-checked below


def primes_below(m):
    while True:
        m -= 1
        if all(m % d for d in range(2, isqrt(m) + 1)):
            yield m


def cycle_terms(n, K, p):
    """[R_2(n), ..., R_K(n)] mod p."""
    L = 6 * n - 2
    assert L * (p - 1) ** 2 < 2 ** 53
    x, y = np.divmod(np.arange(n * n), n)
    ids = [x, n + y, 2 * n + x + y, 5 * n - 2 + x - y]
    W, H = [np.ones(L, dtype=np.int64)], []

    def conv(a, b, d):
        return sum(a[i] * b[d - i] % p for i in range(d + 1)) % p
    w = [[] for _ in ids]
    ab, cd = [], []
    for d in range(K - 1):
        for s, i in zip(w, ids):
            s.append(W[d][i])
        ab.append(conv(w[0], w[1], d))
        cd.append(conv(w[2], w[3], d))
        h = conv(ab, cd, d)
        H.append(h)
        new = np.zeros(L, dtype=np.int64)
        for i in ids:
            new += np.bincount(i, weights=h, minlength=L).astype(np.int64)   # sums < n p, exact
        W.append(new % p)
    B = {}
    for d in range(1, K):
        M = np.zeros((L, L))
        for a in range(4):
            for b in range(4):
                if a != b:
                    M[ids[a], ids[b]] = H[d - 1]
        B[d] = M

    def mm(a, b):
        c = a @ b
        assert 0 <= c.min() and c.max() < 2 ** 53
        return np.fmod(c, p)
    P = {1: B}
    for l in range(2, (K + 1) // 2 + 1):
        P[l] = {}
        for d in range(l, K - l + 2):      # a path of l steps closes with one of at least l-1 steps
            P[l][d] = np.fmod(sum(mm(P[l - 1][d - e], B[e]) for e in range(1, d - l + 2)), p)
    out = []
    for k in range(2, K + 1):
        s = 0
        for m in range(2, k + 1):
            a, b = m // 2, m - m // 2
            t = 0
            for u in range(a, k - b + 1):
                X, Y = (P[a][u], P[b][k - u])
                t += int(np.fmod((X * Y), p).sum())
            s += t * pow(8 if m == 2 else 2 * m, -1, p)
        out.append((-1) ** k * factorial(k) * s % p)
    return out


def bm(s, p):
    """Least linear recurrence C (C[0] = 1) mod p."""
    C, B, L, m, b = [1], [1], 0, 1, 1
    for i in range(len(s)):
        d = sum(C[j] * s[i - j] for j in range(min(len(C) - 1, i) + 1)) % p
        if not d:
            m += 1
            continue
        T, q = C[:], d * pow(b, -1, p) % p
        C += [0] * (len(B) + m - len(C))
        for j, v in enumerate(B):
            C[j + m] = (C[j + m] - q * v) % p
        if 2 * L <= i:
            L, B, b, m = i + 1 - L, T, d, 1
        else:
            m += 1
    return C[:L + 1] + [0] * (L + 1 - len(C)), L


def divide(a, b, p):
    """Quotient of a by b (ascending, b[0] = 1) mod p, or None if not exact."""
    r, q = a[:], []
    for i in range(len(a) - len(b) + 1):
        q.append(r[i])
        for j, v in enumerate(b):
            r[i + j] = (r[i + j] - q[-1] * v) % p
    return None if any(r) or not q else q


def cyclotomic(m, memo={}):
    if m not in memo:
        a = [1] + [0] * (m - 1) + [-1]
        for d in range(1, m):
            if m % d == 0:
                b, q, r = cyclotomic(d), [], a[:]
                for i in range(len(a) - len(b) + 1):
                    q.append(r[i])
                    for j, v in enumerate(b):
                        r[i + j] -= q[-1] * v
                assert not any(r)
                a = q
        memo[m] = a
    return memo[m]


def leading(s, k, p):
    """(order of the recurrence, cyclotomic exponents, c_{k,1} mod p)."""
    C, L = bm(s, p)
    num = [sum(C[j] * s[i - j] for j in range(i + 1)) % p for i in range(L)]
    ex, E = {}, C
    for m in range(1, 80):
        while (q := divide(E, [v % p for v in cyclotomic(m)], p)) is not None:
            E = q
            ex[m] = ex.get(m, 0) + 1
    if E != [1] or ex.get(1) != k + 1:
        return L, None, None
    E = C
    for _ in range(k + 1):
        E = divide(E, [1, p - 1], p)
    return L, ex, sum(num) * pow(sum(E) * factorial(k), -1, p) % p


def reconstruct(res):
    m, x = 1, 0
    for p, r in res:
        x += m * ((r - x) * pow(m, -1, p) % p)
        m *= p
    a, b, u, v = m, x % m, 0, 1
    while 2 * b * b > m:
        q = a // b
        a, b, u, v = b, a - q * b, v, u - q * v
    return F(b, v), m


def one_prime(job):
    p, N, K = job
    T = [cycle_terms(n, K, p) for n in range(1, N + 1)]
    out = {}
    for k in range(2, K + 1):
        pos = [t[k - 2] for t in T]
        s = [(-1) ** k * v % p for v in reversed(pos)] + [0] + pos
        out[k] = leading(s, k, p) + (len(s),)
    return p, out


if __name__ == '__main__':
    from multiprocessing import Pool
    N, npr = int(sys.argv[1]), int(sys.argv[2])
    K = int(sys.argv[3]) if len(sys.argv) > 3 else 9
    gen, t0 = primes_below(min(2 ** 20, int((2 ** 53 / (6 * N)) ** 0.5))), time.time()
    with Pool(4) as pool:
        res = pool.map(one_prime, [(next(gen), N, K) for _ in range(npr)], chunksize=1)
    ok = True
    for k in range(2, K + 1):
        shapes = {str(r[k][:2]) for _, r in res}
        L, ex, _, terms = res[0][1][k]
        same = len(shapes) == 1 and ex is not None and terms > 2 * L + 10
        ok &= same
        print(f'k={k}: order {L}, {terms} terms, {terms - 2 * L} spare, cyclotomic exponents {ex}, '
              + ('same for all primes' if same else f'PROBLEM {shapes}'))
        if same:
            v, _ = reconstruct([(p, r[k][2]) for p, r in res])
            w, _ = reconstruct([(p, r[k][2]) for p, r in res[:-1]])
            ok &= v == w
            print(f'   c_{{{k},1}} = {v}   (unchanged without the last prime: {v == w})')
    print(f'{npr} primes, {time.time() - t0:.0f} s,', 'ALL CONSISTENT' if ok else 'PROBLEMS')
    sys.exit(0 if ok else 1)
