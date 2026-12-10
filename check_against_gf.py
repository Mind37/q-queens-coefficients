"""Check the all-q formulas for gamma_0..gamma_7 against the exact generating functions for q = 2..8.

gamma_i(q; n) is the coefficient of n^(2q-i) in a_q(n). It comes only from poles of P/D of order >= 2q - i + 1. For
i <= 7 these are at roots of unity of order 1, 2, 3 or 6, expanded exactly (poles.py):
P/D = sum_s c_s / (1 - z/zeta)^s + ...,  [z^n] 1/(1 - z/zeta)^s = C(n+s-1, s-1) zeta^(-n).

Sources (data/queens/gf_q*.txt, line 1 = P, line 2 = D):
- q = 2..6: OEIS generating functions (Lucas, Landau, Kotesovec, Karavaev). These do not come from our programs,
  so q <= 6 is an independent check of the connected-flat formulas.
- q = 7: the seven-queens paper (a different method).
- q = 8: the eight-queens generating function.
"""
import json
from fractions import Fraction as Fr
from math import comb, factorial
from gamma_from_connected import main as derive  # noqa: E402

import os
REF = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'data', 'queens', 'gf_q{}.txt')


def load_gf(q):
    P, D = (list(map(int, line.split())) for line in open(REF.format(q)).read().strip().split('\n')[:2])
    return P, D


def shift(c, zeta):
    """Coefficients in t of c(zeta (1 - t))."""
    out = [Fr(0)] * len(c)
    for i, ci in enumerate(c):
        for j in range(i + 1):
            out[j] += ci * zeta ** i * comb(i, j) * (-1) ** j
    return out


def pole_order(D, zeta):
    e, c = 0, [Fr(x) for x in D]
    while True:
        t = shift(c, zeta)
        if t[0] != 0:
            return e
        # divide c by (1 - z/zeta)
        q, rem = [Fr(0)] * (len(c) - 1), c[:]
        for i in range(len(c) - 1):  # c = (1 - z/zeta) q  =>  q_i = sum_{j<=i} c_j zeta^(j-i)
            q[i] = rem[i]
            rem[i + 1] += q[i] / zeta
        c = q
        e += 1


def top_coeffs(P, D, q, imax):
    """{r mod 6: [gamma_0..gamma_imax]} from the poles of P/D of order >= 2q - imax + 1. Poles at roots of order 1, 2,
    3 and 6 are expanded exactly in Q(w); the denominators are Kotesovec's products, in which every other root has
    order <= 2q - 8 < 2q - imax + 1 for imax <= 7."""
    from poles import ROOTS, W, taylor, series_div, add_principal
    need = max(1, 2 * q - imax + 1)
    acc = {r: [W() for _ in range(2 * q + 1)] for r in range(6)}
    for o, roots in ROOTS.items():
        for zeta in roots:
            Dt = taylor(D, zeta, 2 * q + 3)
            e = next(i for i, x in enumerate(Dt) if not x.iszero())
            if e < need:
                continue
            Dt = taylor(D, zeta, e + 2 * q + 2)[e:]
            Pt = taylor(P, zeta, e)
            b = series_div(Pt, Dt, e)
            add_principal(acc, {e - u: b[u] for u in range(e)}, zeta)
    out = {}
    for r in range(6):
        row = []
        for i in range(imax + 1):
            x = acc[r][2 * q - i] if 2 * q - i >= 0 else W()
            assert x.b == 0
            row.append(x.a)
        out[r] = row
    return out


def falling(q, m):
    out = 1
    for j in range(m):
        out *= q - j
    return out


if __name__ == '__main__':
    imax = 7
    L, formulas = derive(imax, quiet=True)
    allok = True
    for q in range(2, 9):
        P, D = load_gf(q)
        actual = top_coeffs(P, D, q, imax)
        top = min(imax, 2 * q)
        for r in range(6):
            for i in range(0, top + 1):
                if i == 0:
                    pred = Fr(1, factorial(q))
                else:
                    ms, rows, _ = formulas[i]
                    pred = sum(v * falling(q, m) for m, v in zip(ms, rows[r])) / factorial(q)  # rows are mod 60
                ok = pred == actual[r][i]
                allok &= ok
                if not ok:
                    print(f'  MISMATCH q={q} n = {r} mod 6, gamma_{i}: formula {pred}, GF {actual[r][i]}')
        print(f'q={q}: gamma_0..gamma_{top}, every n mod 6: ' + ('all equal' if allok else 'see above'), flush=True)
    print('ALL MATCH' if allok else 'MISMATCHES FOUND')
    raise SystemExit(0 if allok else 1)
