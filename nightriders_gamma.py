"""gamma_0..gamma_3 of the q-nightriders counting quasipolynomial for every q, from the nightrider C_1..C_4
(data/nightriders/engine_k*.txt, from the Mind37/nightriders archive), with checks against Part V (Thm 7.2, Thm 7.3) and the exact generating
functions for q = 2, 3, 4 (data/nightriders/gf_q*.txt)."""
import json
from fractions import Fraction as Fr
from math import factorial
import gamma_from_connected as G
from check_against_gf import top_coeffs, falling

import os
D = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'data', 'nightriders')
L, res = G.main(3, src=os.path.join(D, 'engine_k{}.txt'), fit_max=3)

# Part V: leading term (-5k/24)^i q^{2i}/i! with k = 4 moves, i.e. theta_{i,2i} = (-5/6)^i / i!; Thm 7.3 for gamma_2
ok = True
for i in (1, 2, 3):
    ms, rows, distinct = res[i]
    top = {m: v for m, v in zip(ms, rows[0])}[2 * i]
    ok &= top == Fr(-5, 6) ** i / factorial(i)
print('Part V Thm 7.2 (top terms (-5/6)^i/i!):', ok)
allok = ok
ms, rows, _ = res[2]
def chz_gamma2(q, k=4, l=(2, 2, 2)):
    lin = Fr(k, 8) + Fr(11 * l[0], 32) + Fr(53 * l[1], 144) + Fr(27 * l[2], 80)
    return (Fr(5 * k, 24) ** 2 * (q - 2) * (q - 3) + lin * (q - 2) + (k - 1)) / (2 * factorial(q - 2))
ok2 = all(sum(v * falling(q, m) for m, v in zip(ms, rows[r])) / factorial(q) == chz_gamma2(q)
          for q in range(2, 13) for r in range(L))
print('Part V Thm 7.3 (gamma_2) for q = 2..12:', ok2)
allok &= ok2
for q in (2, 3, 4):
    P, Dq = (list(map(int, line.split())) for line in open(os.path.join(D, f'gf_q{q}.txt')).read().split('\n')[:2])
    act = top_coeffs(P, Dq, q, 3)
    for r in range(6):
        for i in range(1, 4):
            ms, rows, _ = res[i]
            pred = sum(v * falling(q, m) for m, v in zip(ms, rows[r % L])) / factorial(q)
            if pred != act[r][i]:
                allok = False; print('MISMATCH', q, r, i, pred, act[r][i])
print('gamma_1..gamma_3 equal the exact generating functions for q = 2, 3, 4, every n mod 6:', allok)
raise SystemExit(0 if allok else 1)
