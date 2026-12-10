"""Generate the coefficient tables of the paper from the computation itself (no number typed by hand).

Each theta_{i,m}(n) has period dividing 6 and is written as  a + b(-1)^n + c[3|n] + d(-1)^n[3|n],
where [3|n] is 1 when 3 divides n and 0 otherwise.
Writes tables.md (queens gamma_4..gamma_7, nightriders gamma_1..gamma_3) and splices it into gamma-paper.md at
<<TABLES>>, producing gamma-paper_full.md.
"""
import os
import sys
from fractions import Fraction as Fr

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..'))
os.chdir(os.path.join(HERE, '..'))
import gamma_from_connected as G  # noqa: E402


def decompose(vals):
    """vals[r] for r = 0..5 (n mod 6) -> (a, b, c, d)."""
    assert vals[2] == vals[4] and vals[1] == vals[5], 'not of the form a + b(-1)^n + (c + d(-1)^n)[3|n]'
    e0, o0, e3, o3 = vals[2], vals[1], vals[0], vals[3]  # even/odd, not div 3 / div 3
    a, b = (e0 + o0) / 2, (e0 - o0) / 2
    c, d = (e3 + o3) / 2 - a, (e3 - o3) / 2 - b
    return a, b, c, d


def frac(x):
    x = Fr(x)
    if x.denominator == 1:
        return f'{x.numerator}'
    s = '-' if x < 0 else ''
    return f'{s}{abs(x.numerator)}/{x.denominator}'


def term(a, b, c, d):
    parts = []
    for coef, basis in ((a, ''), (b, '(-1)^n'), (c, '[3\\mid n]'), (d, '(-1)^n[3\\mid n]')):
        if coef == 0:
            continue
        f = frac(coef)
        if basis:
            f = (f'({f})' if '/' in f and not f.startswith('-') else
                 f'-({f[1:]})' if '/' in f else f) + '\\,' + basis
        parts.append(f)
    if not parts:
        return '0'
    out = parts[0]
    for p in parts[1:]:
        out += ' - ' + p[1:] if p.startswith('-') else ' + ' + p
    return out


def table(res, L, idx, caption):
    rows = []
    for i in idx:
        ms, R, _ = res[i]
        for j, m in enumerate(ms):
            vals = [R[r % L][j] for r in range(6)]
            t = term(*decompose(vals))
            if t != '0':
                rows.append(f'| {i} | {m} | ${t}$ |')
    return '\n'.join([f'Table: {caption}', '', '| $i$ | $m$ | $\\theta_{i,m}(n)$ |', '|---:|---:|:---|'] + rows)


Lq, resq = G.main(7, quiet=True)
QSRC = G.SRC
Ln, resn = G.main(3, quiet=True, src=os.path.join(HERE, '..', 'data', 'nightriders', 'engine_k{}.txt'), fit_max=3)
G.SRC = QSRC
out = []
out.append(table(resq, Lq, [1, 2, 3, 4], 'Queens: $q!\\,\\gamma_i(q;n) = \\sum_m \\theta_{i,m}(n)\\,(q)_m$ for $i \\le 4$. '
                 'The rows for $i \\le 3$ reproduce Part III; $\\gamma_4$ is new. \\label{tab:q14}'))
out.append('')
out.append(table(resq, Lq, [5, 6, 7], 'Queens: $\\theta_{i,m}(n)$ for $i = 5, 6, 7$. Here $[3\\mid n]$ is 1 when 3 divides $n$ '
                 'and 0 otherwise. \\label{tab:q57}'))
out.append('')
out.append(table(resn, Ln, [1, 2, 3], 'Nightriders: $\\theta_{i,m}(n)$ for $i \\le 3$. The rows for $i \\le 2$ reproduce '
                 'Part V; the constant part of $\\gamma_3$ is new. \\label{tab:n13}'))
tables = '\n'.join(out) + '\n'
open(os.path.join(HERE, 'tables.md'), 'w').write(tables)
src = open(os.path.join(HERE, 'gamma-paper.md')).read()
open(os.path.join(HERE, 'gamma-paper_full.md'), 'w').write(src.replace('<<TABLES>>', tables))
print(tables)
