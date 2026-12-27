"""Rebuild theta_{8,m} and theta_{9,m} for all 60 residues from the exact generating functions for q = 2..8, modulo two
large primes, and compare with the tables of Arellano (read as data only) and
with ../gamma_to_9.json. Method: principal parts at every pole in F_p, where p = 1 mod lcm(1..22) so that all roots of
unity involved are in F_p; no code shared with either.
Usage: python3 assemble_check.py [clone of https://github.com/gabrielareto/q-queens-c9 at commit 2b21652]
"""
import csv, json, os, sys
from fractions import Fraction as F
from math import gcd, lcm, factorial
HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'data', 'queens', 'gf_q{}.txt')
HIS = sys.argv[1] if len(sys.argv) > 1 else os.path.join(HERE, '..', '..', 'q-queens-c9')
OURS = json.load(open(os.path.join(HERE, '..', 'gamma_to_9.json')))['theta']
C90, C91, C100 = F(315730076277, 10), F(-5697543507717955661, 8505000), F(-21218347318726, 11)
N = lcm(*range(1, 23))
I = 9


def isprime(n):
    d, s = n - 1, 0
    while d % 2 == 0: d //= 2; s += 1
    for a in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        x = pow(a, d, n)
        if x in (1, n - 1): continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1: break
        else: return False
    return True


def primes():
    k = 2 ** 80 // N
    while True:
        if isprime(k * N + 1): yield k * N + 1
        k += 1


def shift(c, z, t, p):          # Taylor coefficients in u of c(z(1-u)), first t
    c = [v * pow(z, i, p) % p for i, v in enumerate(c)]
    out = []
    for j in range(t):          # repeated synthetic division by (x-1)
        r = 0
        for i in range(len(c) - 1, -1, -1):
            r = (r + c[i]) % p; c[i] = r
        out.append(c[0] * (-1) ** j % p); c = c[1:]
        if not c: c = [0]
    return out


def gammas(q, p, mult):
    P, D = (list(map(int, l.split())) for l in open(DATA.format(q)).read().strip().split('\n')[:2])
    g = next(a for a in range(2, 200) if all(pow(a, N // f, p) != 0 and pow(pow(a, (p - 1) // N, p), N // f, p) != 1
                                             for f in (2, 3, 5, 7, 11, 13, 17, 19)))
    w = pow(g, (p - 1) // N, p)
    res = [[0] * (I + 1) for _ in range(60)]
    total = 0
    for o in range(1, 23):
        for a in range(o):
            if o > 1 and gcd(a, o) != 1: continue
            if o == 1 and a: continue
            z = pow(w, N // o * a, p)
            Dt = shift(D, z, 2 * q + 3, p)
            e = next(i for i, v in enumerate(Dt) if v)
            total += e; mult[q, o] = e
            if e - 1 < 2 * q - I or not e: continue
            assert 60 % o == 0, (q, o, e)
            Dt = shift(D, z, 2 * e, p)[e:]; Pt = shift(P, z, e, p)
            assert Pt[0]
            inv = pow(Dt[0], -1, p); b = []
            for i in range(e): b.append((Pt[i] - sum(Dt[j] * b[i - j] for j in range(1, i + 1))) * inv % p)
            zi = pow(z, -1, p)
            for i in range(e):          # b_i / (1 - x/z)^s, s = e - i
                s = e - i; poly = [1]
                for h in range(1, s):
                    poly = [((poly[t - 1] if t else 0) + h * (poly[t] if t < len(poly) else 0)) % p for t in range(len(poly) + 1)]
                f = b[i] * pow(factorial(s - 1), -1, p) % p
                for d, v in enumerate(poly):
                    if 0 <= 2 * q - d <= I:
                        for r in range(60): res[r][2 * q - d] = (res[r][2 * q - d] + f * v * pow(zi, r, p)) % p
    assert total == len(D) - 1, 'all poles found'
    return res


def main():
    gen = primes(); mult = {}
    for p in (next(gen), next(gen)):
        fm = lambda x: F(x).numerator * pow(F(x).denominator, -1, p) % p
        G = {q: gammas(q, p, mult) for q in range(2, 9)}
        one = [1] + [0] * I
        def mul(a, b): return [sum(a[i] * b[j - i] for i in range(j + 1)) % p for j in range(I + 1)]
        Th = []
        for r in range(60):
            A = [one, one] + [G[q][r] for q in range(2, 9)]
            Lg = {}                     # log coefficients C_k/k! by loss
            for k in range(1, 9):
                v = [k * x for x in A[k]]
                for j in range(1, k): v = [x - j * y for x, y in zip(v, mul(Lg[j], A[k - j]))]
                Lg[k] = [x * pow(k, -1, p) % p for x in v]
                assert not any(Lg[k][:k - 1])
            Lg[9] = [0] * 8 + [fm(C90 / factorial(9)), fm(C91 / factorial(9))]
            Lg[10] = [0] * 9 + [fm(C100 / factorial(10))]
            from cycle_check import C1
            assert all(Lg[k][k] * factorial(k) % p == fm(C1[k]) for k in range(2, 9)), 'c_{k,1}'
            U = [one]
            for m in range(1, 19):
                v = [0] * (I + 1)
                for k in range(2, min(m, 10) + 1): v = [x + k * y for x, y in zip(v, mul(Lg[k], U[m - k]))]
                U.append([x * pow(m, -1, p) % p for x in v])
            Th.append(U)
        for i, path in ((8, 'theta8.tsv'), (9, 'gamma9/assembly/theta9_compact.tsv')):
            rows = {int(x['m']): x for x in csv.DictReader(open(os.path.join(HIS, path)), delimiter='\t')}
            bad = 0
            for r in range(60):
                for m in range(19):
                    x = rows.get(m); v = F(0)
                    if x:
                        a, b, c, d, e, f, g = (F(x.get(t) or 0) for t in 'ABCDEFG')
                        v = a + b * (-1) ** r + c * (r % 3 == 0) + d * (0, 1, -1)[r % 3] + (e, f, -e, -f)[r % 4] + g * (2, 0, -1, -1, 0)[r % 5]
                    bad += Th[r][m][i] != fm(v)
            print(f'p={p}: theta_{i}, 60 residues x m = 0..18, mismatches: {bad}')
        for i in (8, 9):                # the tables of the paper
            bad = sum(Th[r][m][i] != fm(F(OURS[r][i][m])) for r in range(60) for m in range(19))
            print(f'p={p}: theta_{i} of ../gamma_to_9.json, mismatches: {bad}')
    print('\nmultiplicity of Phi_o in D_q (2q-8 in the last column)')
    for q in range(4, 9): print(q, {o: mult[q, o] for o in range(1, 10)}, 2 * q - 8)


if __name__ == '__main__':
    main()
