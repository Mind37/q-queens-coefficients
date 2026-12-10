"""A check of the all-q formulas for gamma_0..gamma_7 that does not use poles.py.

For q = 2..6 the exact generating function P/D (from the OEIS: Lucas, Landau, Kotesovec, Karavaev) has period L_q =
1, 2, 6, 60, 840. On each residue class n = r mod L_q, a_q(n) is a polynomial of degree 2q, so 2q + 1 exact values
determine it. We interpolate it exactly (two further values per class are checked), read off the coefficients of
n^(2q), ..., n^(2q-7), and compare them with the formulas of gamma_from_connected.py. Exits with status 1 on any
mismatch.
"""
import sys
from fractions import Fraction as Fr
from math import factorial

from gamma_from_connected import lagrange, evalp, main as derive
from check_against_gf import load_gf, falling

PERIOD = {2: 1, 3: 2, 4: 6, 5: 60, 6: 840}
IMAX = 7


def series(P, D, T):
    s = []
    for n in range(T):
        v = (P[n] if n < len(P) else 0) - sum(D[i] * s[n - i] for i in range(1, min(n, len(D) - 1) + 1))
        assert v % D[0] == 0
        s.append(v // D[0])
    return s


L, formulas = derive(IMAX, quiet=True)
ok_all = True
for q, Lq in PERIOD.items():
    P, D = load_gf(q)
    deg = 2 * q
    npts = deg + 1 + 2
    s = series(P, D, Lq * (npts + 1) + 1)
    ok = True
    for r in range(Lq):
        xs = [r + Lq * (j + 1) for j in range(npts)]
        c = lagrange(xs[:deg + 1], [s[x] for x in xs[:deg + 1]])
        if not all(evalp(c, x) == s[x] for x in xs[deg + 1:]):
            print(f'q={q}: a_q is not a degree-{deg} polynomial on n = {r} mod {Lq}')
            ok = False
            continue
        for i in range(0, min(IMAX, deg) + 1):
            actual = c[deg - i]
            # every n = r mod Lq, taken mod 60 (the formulas' period divides 60), must give this value
            reps = sorted({(r + Lq * j) % L for j in range(L)})
            if i == 0:
                preds = {Fr(1, factorial(q))}
            else:
                ms, rows, _ = formulas[i]
                preds = {sum(v * falling(q, m) for m, v in zip(ms, rows[r60])) / factorial(q) for r60 in reps}
            pred = preds.pop() if len(preds) == 1 else None
            if pred != actual:
                print(f'MISMATCH q={q}, n = {r} mod {Lq}, gamma_{i}: formula {pred}, interpolation {actual}')
                ok = False
    print(f'q={q}: period {Lq}, gamma_0..gamma_{min(IMAX, deg)} by interpolation on every residue class: '
          + ('all equal' if ok else 'MISMATCH'), flush=True)
    ok_all &= ok
print('ALL MATCH' if ok_all else 'MISMATCHES FOUND')
sys.exit(0 if ok_all else 1)
