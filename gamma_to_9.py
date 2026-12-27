"""gamma_0, ..., gamma_9 of the q-queens counting quasipolynomial, for every q, exactly.

Inputs: C_1..C_8 from the eight-queens engine (read only), and three numbers it does not contain:
    c_{9,0}, c_{10,0}   leading coefficients (tree formula;       gamma9_check/cycle_exact.cpp and .log)
    c_{9,1}             second coefficient   (one-cycle formula;  gamma9_check/cycle_exact.cpp and .log)
C_2..C_5 are interpolated exactly (gamma_from_connected.quasi). For C_6, C_7, C_8 only the coefficients of n^d with
d >= 2k - 9 enter; they come from poles of order >= 2k - 8, whose principal parts are computed key by key modulo three
80-bit primes p = 1 mod 60 (so the roots of unity needed are in F_p) and combined by rational reconstruction.
exact_check.py then proves the result for k <= 8 in exact integer arithmetic.

Checks (exit status 1 on any mismatch):
  1. theta_{i,m} for i <= 7 equal those of gamma_from_connected.py;
  2. gamma_0..gamma_9 equal the coefficients in the exact generating functions for q = 2..8, on all residues mod 60,
     modulo the three primes. These do not involve the three extra numbers, which first matter at q = 9.
Writes gamma_to_9.json (used by paper/make_tables.py). About 40 s.
"""
import json
import os
import re
import sys
from fractions import Fraction as Fr
from math import comb, factorial, gcd, lcm
from multiprocessing import Pool

HERE = os.path.dirname(os.path.abspath(__file__))
os.chdir(HERE)
sys.path.insert(0, HERE)
import gamma_from_connected as G  # noqa: E402
import check_against_gf as chk  # noqa: E402

IMAX, PER = 9, 60
BIG = lcm(*range(1, 23))


def isprime(n):
    d, s = n - 1, 0
    while d % 2 == 0:
        d, s = d // 2, s + 1
    for a in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41):
        x = pow(a, d, n)
        if x in (1, n - 1):
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


def primes(count):
    k, out = 2 ** 80 // BIG, []
    while len(out) < count:
        if isprime(k * BIG + 1):
            out.append(k * BIG + 1)
        k += 1
    return out


def root(p):
    """A primitive BIG-th root of unity mod p."""
    for a in range(2, 1000):
        w = pow(a, (p - 1) // BIG, p)
        if all(pow(w, BIG // f, p) != 1 for f in (2, 3, 5, 7, 11, 13, 17, 19)):
            return w


def reconstruct(res, ps):
    m, x = 1, 0
    for p, r in zip(ps, res):
        x += m * ((r - x) * pow(m, -1, p) % p)
        m *= p
    a, b, u, v = m, x % m, 0, 1
    while 2 * b * b > m:
        q = a // b
        a, b, u, v = b, a - q * b, v, u - q * v
    assert v and 2 * v * v < m
    return Fr(b, v)


def add_part(out, cs, s_top, zi, p):
    """Add the coefficients in n of sum_i cs[i] C(n+s-1, s-1) z^(-n), s = s_top - i, on each residue mod 60."""
    zr = [pow(zi, r, p) for r in range(PER)]
    for i, c in enumerate(cs):
        s, poly = s_top - i, [1]
        for h in range(1, s):
            poly = [((poly[t - 1] if t else 0) + h * (poly[t] if t < len(poly) else 0)) % p for t in range(len(poly) + 1)]
        f = c * pow(factorial(s - 1), -1, p) % p
        for d, v in enumerate(poly):
            for r in range(PER):
                out[r][d] = (out[r][d] + f * v * zr[r]) % p


def connected_top(k):
    """[c_{k,t}(r)] for r mod 60 and 0 <= t <= 10 - k, from the keys of C_k; and the pole-order bounds E_k(o)."""
    need, ps = 2 * k - IMAX + 1, primes(3)
    keys = G.load(k)
    E, amp = {}, {}
    for ms, _ in keys:
        for o in range(1, max(ms) + 1):
            c = sum(m % o == 0 for m in ms)
            if c:
                E[o] = max(E.get(o, 0), c)
    orders = [o for o in E if E[o] >= need]
    M = lcm(*orders)
    assert BIG % M == 0
    W = {p: root(p) for p in ps}
    zs = [(p, o, pow(W[p], BIG // o * a, p)) for p in ps for o in orders for a in range(o) if gcd(a, o) == 1]
    part = {(p, o, z): [0] * (E[o] - need + 1) for p, o, z in zs}       # index: E[o] - pole order
    for ms, num in keys:
        cnt = {o: sum(m % o == 0 for m in ms) for o in orders}
        J = max(cnt.values()) - need + 1
        if J <= 0:
            continue
        S = [[0] * M for _ in range(J)]             # sum of c C(e, j) over exponents e in each class mod M
        for d, c in num.items():
            e = d + 1                               # the extra factor z
            for j in range(J):
                S[j][e % M] += c * comb(e, j)
        for p, o, z in zs:
            J = cnt[o] - need + 1
            if J <= 0:
                continue
            zp = [1]
            for _ in range(o - 1):
                zp.append(zp[-1] * z % p)
            N = [(-1) ** j * sum(v * zp[i % o] for i, v in enumerate(S[j]) if v) % p for j in range(J)]
            for m in ms:                            # divide by 1 - z^m (1-u)^m, or by that over u when o | m
                zm = zp[m % o]
                if m % o == 0:
                    D = [(-1) ** j * comb(m, j + 1) for j in range(J)]
                else:
                    D = [1 - zm] + [-zm * (-1) ** j * comb(m, j) for j in range(1, J)]
                iv = pow(D[0], -1, p)
                for i in range(J):
                    N[i] = (N[i] - sum(D[j] * N[i - j] for j in range(1, i + 1))) * iv % p
            q = part[p, o, z]
            for i, v in enumerate(N):
                q[E[o] - cnt[o] + i] = (q[E[o] - cnt[o] + i] + v) % p
    out = {p: [[0] * (k + 2) for _ in range(PER)] for p in ps}
    for (p, o, z), cs in part.items():
        assert PER % o == 0 or not any(cs), f'C_{k}: a pole at order {o} does not cancel'
        if any(cs):
            add_part(out[p], cs, E[o], pow(z, -1, p), p)
        nz = next((E[o] - i for i, v in enumerate(cs) if v), None)
        amp.setdefault(o, set()).add(nz)
    rows = [[reconstruct([out[p][r][k + 1 - t] for p in ps], ps) for t in range(IMAX + 2 - k)] for r in range(PER)]
    return k, rows, E, {o: v for o, v in amp.items()}


def gf_gammas(q):
    """gamma_0..gamma_9 mod each prime from P/D, and the exponents of the cyclotomic factors of D."""
    P, D = chk.load_gf(q)
    res = {}
    for p in primes(3):
        W, out, total, mult = root(p), [[0] * (2 * q + 1) for _ in range(PER)], 0, {}

        def taylor(c, z, t):
            c, pw = list(c), 1
            for i in range(len(c)):
                c[i], pw = c[i] * pw % p, pw * z % p
            o = []
            for j in range(t):
                r = 0
                for i in range(len(c) - 1, -1, -1):
                    r = (r + c[i]) % p
                    c[i] = r
                o.append((-1) ** j * c[0] % p if c else 0)
                c = c[1:]
            return o
        for o in range(1, 23):
            for a in range(o):
                if gcd(a, o) != 1:
                    continue
                z = pow(W, BIG // o * a, p)
                Dt = taylor(D, z, 4 * q + 4)
                e = next(i for i, v in enumerate(Dt) if v)
                total, mult[o] = total + e, e
                if e and e - 1 >= 2 * q - IMAX:
                    assert PER % o == 0
                    Pt, Dt, b = taylor(P, z, e), Dt[e:], []
                    iv = pow(Dt[0], -1, p)
                    for i in range(e):
                        b.append((Pt[i] - sum(Dt[j] * b[i - j] for j in range(1, i + 1))) * iv % p)
                    assert b[0]
                    add_part(out, b, e, pow(z, -1, p), p)
        assert total == len(D) - 1, 'a pole is missing'
        res[p] = [[row[2 * q - i] if i <= 2 * q else 0 for i in range(IMAX + 1)] for row in out]
    return q, res, mult


def extra(path, k, t):
    return Fr(re.search(r'c_\{%d,%d\} = (\S+)' % (k, t), open(path).read()).group(1))


def main():
    c = {}                                          # c[k][r][t]
    for k in range(2, 6):
        L, Ck = G.quasi(k)
        c[k] = [[Ck[r % L][k + 1 - t] for t in range(min(k + 1, IMAX + 1 - k) + 1)] for r in range(PER)]
    with Pool(4) as pool:
        A = pool.map_async(connected_top, (8, 7, 6), chunksize=1)
        B = pool.map_async(gf_gammas, range(8, 1, -1), chunksize=1)
        poles, actual = {}, {}
        for k, rows, E, amp in A.get():
            c[k] = rows
            poles[k], actual[k] = E, {o: max(x or 0 for x in v) for o, v in amp.items()}
            print(f'C_{k}: poles of order >= {2 * k - 8} possible at orders {sorted(amp)}; actual pole orders there: '
                  + ', '.join(f'{o}: {sorted(v, key=str)}' for o, v in sorted(amp.items())))
        gf = {q: (res, mult) for q, res, mult in B.get()}
    assert all(row[:1] == c[k][0][:1] for k in c for row in c[k]), 'leading coefficients are constant'
    assert all(row[1] == c[k][0][1] for k in c for row in c[k]), 'second coefficients are constant'
    for k in range(2, 9):
        assert c[k][0][0] == G.top_coeff(k) and c[k][0][1] == extra('gamma9_check/cycle_exact.log', k, 1)
    print('c_{k,0} and c_{k,1}, k <= 8: engine = tree formula and one-cycle formula')
    c90, c100 = (extra('gamma9_check/cycle_exact.log', k, 0) for k in (9, 10))
    c91 = extra('gamma9_check/cycle_exact.log', 9, 1)
    c[9], c[10] = [[c90, c91]] * PER, [[c100]] * PER

    def mul(a, b):
        return [sum((a[i] * b[j - i] for i in range(j + 1) if a[i] and b[j - i]), Fr(0)) for j in range(IMAX + 1)]
    one = [Fr(1)] + [Fr(0)] * IMAX
    theta = []                                      # theta[r][i][m]: exp of sum c_{k,t}/k! x^(k-1+t) y^k
    for r in range(PER):
        Lg = {k: ([Fr(0)] * (k - 1) + [v / factorial(k) for v in c[k][r]] + [Fr(0)] * IMAX)[:IMAX + 1] for k in c}
        U = [one]
        for m in range(1, 2 * IMAX + 1):
            v = [Fr(0)] * (IMAX + 1)
            for k in range(2, min(m, 10) + 1):
                v = [x + k * y for x, y in zip(v, mul(Lg[k], U[m - k]))]
            U.append([x / m for x in v])
        theta.append([[U[m][i] for m in range(2 * IMAX + 1)] for i in range(IMAX + 1)])
    ok = True
    L7, old = G.main(7, quiet=True)
    for i in range(1, 8):
        ms, R, _ = old[i]
        ok &= all(theta[r][i][m] == v for r in range(PER) for m, v in zip(ms, R[r % L7]))
    print('theta_{i,m}, i <= 7, equal gamma_from_connected.py:', ok)
    for q in range(2, 9):
        good = True
        for p, G9 in gf[q][0].items():
            for r in range(PER):
                for i in range(IMAX + 1):
                    v = sum((theta[r][i][m] / factorial(q - m) for m in range(min(q, 2 * i) + 1)), Fr(0))
                    good &= v.numerator * pow(v.denominator, -1, p) % p == G9[r][i]
        ok &= good
        mu = gf[q][1]
        print(f'q = {q}: gamma_0..gamma_9 equal the generating function on all residues: {good};  exponents of Phi_1..Phi_8 '
              f'in D_q: {[mu[o] for o in range(1, 9)]}')
    json.dump({'c': {k: [[str(x) for x in row] for row in c[k]] for k in sorted(c)}, 'E': poles, 'actual': actual,
               'theta': [[[str(x) for x in t] for t in th] for th in theta]}, open('gamma_to_9.json', 'w'))
    print('ALL MATCH' if ok else 'MISMATCHES FOUND')
    return ok


if __name__ == '__main__':
    sys.exit(0 if main() else 1)
