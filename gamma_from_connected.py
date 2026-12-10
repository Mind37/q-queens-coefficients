"""Top coefficients gamma_i(q) of the q-queens counting quasipolynomial, for EVERY q, from the connected contributions
C_1, ..., C_{i+1} (exponential formula), using the eight-queens engine output (data/queens/, from the Mind37/eight-queens archive).

a_q(n) = sum_i gamma_i(q; n) n^(2q-i). With N_q = q! a_q and EGF  sum N_q t^q/q! = exp(sum_k C_k t^k/k!),  C_1 = n^2:

    q! a_q(n) = sum over multisets lam of block sizes >= 2 (total m = |lam|)
                (q)_m / (prod k_j! * prod mult!) * n^(2q-2m) * prod_j C_{k_j}(n).

deg C_k <= k + 1 (a connected flat on k queens has dimension <= k + 1), so the product has degree <= 2q - sum(k_j - 1)
and gamma_i only sees lam with sum(k_j - 1) <= i:

    q! gamma_i(q; n) = sum_m theta_{i,m}(n) (q)_m,   theta_{i,m} = sum_{|lam| = m} [n^(2m-i)] prod C_{k_j} / (...).

C_k(n) is read off its generating function z * sum_key num(z) / prod(1 - z^m) and fitted exactly (rational Lagrange
interpolation) on each residue class mod L_k = lcm of the m's, with two extra points per class as a check.

Usage: python3 gamma_from_connected.py <imax>   (needs C_1..C_{imax+1}; C_2..C_5 are fitted, C_6..C_8 enter only
through their top coefficients, which poles.py computes exactly from the poles of high order; imax <= 7).
"""
import gzip
import os
import sys
from fractions import Fraction as Fr
from math import factorial, lcm
from itertools import combinations_with_replacement
from collections import Counter

ROOT = os.path.dirname(os.path.abspath(__file__))
SRC = os.path.join(ROOT, 'data', 'queens', 'engine_k{}.txt')  # from Mind37/eight-queens, results/engine_numerators


def load(k):
    keys = []
    fn = SRC.format(k)
    fh = gzip.open(fn + '.gz', 'rt') if not os.path.exists(fn) and os.path.exists(fn + '.gz') else open(fn)
    for line in fh:
        if line.startswith('#') or not line.strip():
            continue
        key, *rest = line.split('\t')
        ms = [int(x) for x in key.split(',')]
        num = {}
        for tok in ' '.join(rest).split():
            d, c = tok.split(':')
            num[int(d)] = int(c)
        keys.append((ms, num))
    return keys


def series(keys, T):
    """[z^n] z * sum num/prod(1 - z^m), n = 0..T-1."""
    tot = [0] * T
    for ms, num in keys:
        s = [0] * T
        for d, c in num.items():
            if d + 1 < T:
                s[d + 1] += c
        for m in ms:
            for n in range(m, T):
                s[n] += s[n - m]
        for n in range(T):
            tot[n] += s[n]
    return tot


def lagrange(xs, ys):
    """Coefficients (low to high) of the polynomial through (xs, ys), exact."""
    deg = len(xs) - 1
    coef = [Fr(0)] * (deg + 1)
    for i, (xi, yi) in enumerate(zip(xs, ys)):
        basis = [Fr(1)]
        den = Fr(1)
        for j, xj in enumerate(xs):
            if j == i:
                continue
            basis = [Fr(0)] + basis
            for t in range(len(basis) - 1):
                basis[t] -= xj * basis[t + 1]
            den *= xi - xj
        for t in range(deg + 1):
            coef[t] += yi * basis[t] / den
    return coef


def evalp(c, x):
    return sum(ci * x ** t for t, ci in enumerate(c))


def quasi(k):
    """C_k as {r: coefficients low..high} on residue classes n = r mod L, L = lcm of key m's."""
    keys = load(k)
    L = lcm(*{m for ms, _ in keys for m in ms})
    D = k + 1
    npts = D + 1 + 2
    T = L * (npts + 1) + 1
    s = series(keys, T)
    out = {}
    for r in range(L):
        xs = [r + L * (j + 1) for j in range(npts)]  # n >= L, away from any small-n effect
        c = lagrange(xs[:D + 1], [s[x] for x in xs[:D + 1]])
        assert all(evalp(c, x) == s[x] for x in xs[D + 1:]), f'C_{k} not a degree-{D} quasipolynomial mod {L}'
        # also check the small n (n >= 1) in this class
        assert all(evalp(c, x) == s[x] for x in range(r if r else L, T, L)), f'C_{k}: small-n mismatch'
        out[r] = c + [Fr(0)] * (D + 1 - len(c))
    return L, out


def top_coeff(k):
    """Coefficient of n^(k+1) in C_k: only keys with k + 2 factors have a pole of order k + 2 at z = 1."""
    keys = load(k)
    tot = Fr(0)
    for ms, num in keys:
        if len(ms) == k + 2:
            p = 1
            for m in ms:
                p *= m
            tot += Fr(sum(num.values()), p)
    return tot / factorial(k + 1)


def analytic(k, e_min):
    """C_k's coefficients of degree >= e_min - 1, exactly, from its poles of order >= e_min (all at roots of order
    dividing 6, which is asserted). Returns {r mod 6: coefficients low..high (degrees below e_min - 1 set to 0)}."""
    from poles import ROOTS, W, key_principal, add_principal
    keys = load(k)
    orders = {o for ms, _ in keys for o in range(1, max(ms) + 1) if sum(1 for m in ms if m % o == 0) >= e_min}
    assert orders <= {1, 2, 3, 6}, f'C_{k}: poles of order >= {e_min} at roots of order {sorted(orders)}'
    acc = {r: [W() for _ in range(k + 2)] for r in range(6)}
    for o in sorted(orders):
        for zeta in ROOTS[o]:
            for ms, num in keys:
                cs = key_principal(num, ms, zeta, o, e_min)
                if cs:
                    add_principal(acc, cs, zeta)
    out = {}
    for r in range(6):
        row = []
        for d, x in enumerate(acc[r]):
            assert x.b == 0, 'not rational'
            row.append(x.a if d >= e_min - 1 else Fr(0))
        out[r] = row
    return out


def polymul(a, b):
    out = [Fr(0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                out[i + j] += x * y
    return out


def main(imax=None, quiet=False, src=None, fit_max=5):
    global SRC
    if src:
        SRC = src
    if imax is None:
        imax = int(sys.argv[1]) if len(sys.argv) > 1 else 4
    global print
    _print = print
    print = (lambda *a, **k: None) if quiet else _print
    Ck, Lk = {}, {}
    for k in range(2, min(imax + 1, fit_max) + 1):
        Lk[k], Ck[k] = quasi(k)
        print(f'C_{k}: degree {k + 1}, fitted on residues mod {Lk[k]}; top coefficient {Ck[k][0][-1]}'
              f' (pole formula {top_coeff(k)})', flush=True)
    for k in range(fit_max + 1, imax + 2):  # only the top coefficients of C_k enter: degrees >= 2k - imax
        e_min = 2 * k - imax + 1
        Lk[k], Ck[k] = 6, analytic(k, e_min)
        print(f'C_{k}: coefficients of n^{e_min - 1}..n^{k + 1} from poles of order >= {e_min}: '
              + '; '.join(f'r={r}: ' + ', '.join(str(x) for x in Ck[k][r][e_min - 1:]) for r in range(6)), flush=True)
    global LAST_CK
    LAST_CK = (Ck, Lk)
    L = lcm(*Lk.values())
    results = {}
    for i in range(1, imax + 1):
        theta = {}  # (m, r) -> value
        for nblocks in range(1, i + 1):
            for lam in combinations_with_replacement(range(2, i + 2), nblocks):
                if sum(k - 1 for k in lam) > i:
                    continue
                m = sum(lam)
                w = Fr(1)
                for k in lam:
                    w /= factorial(k)
                for c in Counter(lam).values():
                    w /= factorial(c)
                for r in range(L):
                    prod = [Fr(1)]
                    for k in lam:
                        prod = polymul(prod, Ck[k][r % Lk[k]])
                    d = 2 * m - i
                    val = prod[d] if 0 <= d < len(prod) else Fr(0)
                    theta[(m, r)] = theta.get((m, r), Fr(0)) + w * val
        ms = sorted({m for m, _ in theta})
        rows = {}
        for r in range(L):
            rows[r] = tuple(theta[(m, r)] for m in ms)
        distinct = sorted(set(rows.values()))
        results[i] = (ms, rows, distinct)
        print(f'\nq! gamma_{i}(q) = sum_m theta_m (q)_m, m = {ms[0]}..{ms[-1]};'
              f' {len(distinct)} distinct form(s) over n mod {L}')
        for form in distinct:
            res = [r for r in range(L) if rows[r] == form]
            mods = ' (all n)' if len(res) == L else f' (n mod {L} in {res[:6]}{"..." if len(res) > 6 else ""})'
            print('  ' + ' + '.join(f'({v})(q)_{m}' for m, v in zip(ms, form) if v) + mods)
    print = _print
    return L, results


if __name__ == '__main__':
    main()
