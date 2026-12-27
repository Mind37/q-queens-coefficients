"""Generate the paper's tables from the computation itself (no number typed by hand) and splice them into
gamma-paper.md, producing gamma-paper_full.md.

Each periodic value has period dividing 6 and is written as  a + b(-1)^n + c[3|n] + d(-1)^n[3|n],
where [3|n] is 1 when 3 divides n and 0 otherwise. Tables are LaTeX floats, so none is split across pages.

Placeholders in gamma-paper.md:
  <<CTABLE>>   connected coefficients c_{k,t} used for queens (Table tab:ckt)
  <<G4TABLE>>  the worked derivation of gamma_4 (tab:g4)
  <<POLETABLE>> bounds on pole orders, and the actual orders, for C_6, C_7, C_8 (tab:poles)
  <<TABLES>>   theta_{i,m} for queens (tab:q14, tab:q57, tab:q89) and nightriders (tab:n13)
  <<NCTABLE>>  connected coefficients c_{k,t} used for nightriders (tab:nckt)
Works both in math/q-queens/gamma (mind37) and in the Mind37/q-queens-coefficients repository.
The queens values for i = 8, 9 and all c_{k,t} come from gamma_to_9.json (run gamma_to_9.py first).
"""
import json
import os
import sys
from collections import Counter
from fractions import Fraction as Fr
from itertools import combinations_with_replacement
from math import factorial

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.join(HERE, '..')
sys.path.insert(0, ROOT)
os.chdir(ROOT)
import gamma_from_connected as G  # noqa: E402

NIGHT = next(p for p in (os.path.join(ROOT, 'data', 'nightriders', 'engine_k{}.txt'),
                         os.path.join(ROOT, '..', 'engine', 'runs', 'nightriders', 'engine_k{}.txt'))
             if os.path.exists(p.format(1)))


def decompose(vals):
    """vals[r] for r = 0..5 (n mod 6) -> (a, b, c, d)."""
    assert vals[2] == vals[4] and vals[1] == vals[5], 'not of the form a + b(-1)^n + (c + d(-1)^n)[3|n]'
    e0, o0, e3, o3 = vals[2], vals[1], vals[0], vals[3]
    a, b = (e0 + o0) / 2, (e0 - o0) / 2
    return a, b, (e3 + o3) / 2 - a, (e3 - o3) / 2 - b


def frac(x):
    x = Fr(x)
    return f'{x.numerator}' if x.denominator == 1 else f'{"-" if x < 0 else ""}{abs(x.numerator)}/{x.denominator}'


def term(a, b, c, d):
    parts = []
    for coef, basis in ((a, ''), (b, '(-1)^n'), (c, '[3\\mid n]'), (d, '(-1)^n[3\\mid n]')):
        if coef == 0:
            continue
        f = frac(coef)
        if basis:
            f = (f'({f})' if '/' in f and not f.startswith('-') else f'-({f[1:]})' if '/' in f else f) + '\\,' + basis
        parts.append(f)
    if not parts:
        return '0'
    out = parts[0]
    for p in parts[1:]:
        out += ' - ' + p[1:] if p.startswith('-') else ' + ' + p
    return out


def wave_term(v):
    """The same for a function of n mod 60, given by its 60 values, with three more kinds of term."""
    def mean(d, r):
        return sum(v[r::d]) / Fr(60 // d)
    e, f, g = (mean(4, 0) - mean(4, 2)) / 2, (mean(4, 1) - mean(4, 3)) / 2, (mean(5, 0) - mean(1, 0)) / 2
    u = [x - (e, f, -e, -f)[r % 4] - g * (2, 0, -1, -1, 0)[r % 5] for r, x in enumerate(v)]
    assert all(u[r] == u[r % 6] for r in range(60)), 'other waves present'
    h = ((u[4] + u[1]) - (u[2] + u[5])) / 4                 # coefficient of chi(n) = 0, 1, -1 (n mod 3)
    w = [x - h * (0, 1, -1)[r % 3] for r, x in enumerate(u[:6])]
    out = term(*decompose(w))
    for coef, basis in ((h, '\\chi(n)'), (e, '\\cos(\\pi n/2)'), (f, '\\sin(\\pi n/2)'), (g, '\\kappa(n)')):
        if coef:
            a = frac(abs(coef))
            out += (' - ' if coef < 0 else ' + ') + (f'({a})' if '/' in a else a) + '\\,' + basis
    return out


def split_rows(first, second, t):
    """One table row, or two when the term has order-4 and order-5 waves and would be too wide."""
    if '\\cos' not in t:
        return [[first, second, f'${t}$']]
    j = t.rindex(' + ', 0, t.index('\\cos'))
    return [[first, second, f'${t[:j]}$'], ['', '', f'$\\quad{{}}{t[j:]}$']]


def latex_table(label, caption, cols, header, groups):
    """A booktabs table float; `groups` is a list of row lists, separated by a little vertical space."""
    lines = ['```{=latex}', '\\begin{table}[htbp]', '\\centering', '\\small',
             f'\\caption{{{caption}}}\\label{{{label}}}', '\\vspace{4pt}', f'\\begin{{tabular}}{{{cols}}}', '\\toprule',
             ' & '.join(header) + ' \\\\', '\\midrule']
    for g, rows in enumerate(groups):
        if g:
            lines.append('\\addlinespace')
        lines += [' & '.join(r) + ' \\\\' for r in rows]
    lines += ['\\bottomrule', '\\end{tabular}', '\\end{table}', '```']
    return '\n'.join(lines) + '\n'


def theta_table(res, L, idx, label, caption):
    groups = []
    for i in idx:
        ms, R, _ = res[i]
        rows = []
        for j, m in enumerate(ms):
            t = term(*decompose([R[r % L][j] for r in range(6)]))
            if t != '0':
                rows.append([str(i) if not rows else '', str(m), f'${t}$'])
        groups.append(rows)
    return latex_table(label, caption, 'rrl', ['$i$', '$m$', '$\\theta_{i,m}(n)$'], groups)


def ck_table(Ck, Lk, imax, label, caption):
    groups = []
    for k in sorted(Ck):
        rows = []
        for t in range(min(k + 1, imax + 1 - k) + 1):
            vals = [Ck[k][r % Lk[k]][k + 1 - t] for r in range(60)]
            assert all(vals[r] == vals[r % 6] for r in range(60))
            rows.append([str(k) if not rows else '', str(t), f'${term(*decompose(vals[:6]))}$'])
        groups.append(rows)
    return latex_table(label, caption, 'rrl', ['$k$', '$t$', '$c_{k,t}(n)$'], groups)


# ---- queens
Lq, resq = G.main(7, quiet=True)
CkQ, LkQ = G.LAST_CK
QSRC = G.SRC
# ---- nightriders
Ln, resn = G.main(3, quiet=True, src=NIGHT, fit_max=3)
CkN, LkN = G.LAST_CK
G.SRC = QSRC

tables = (theta_table(resq, Lq, [1, 2, 3, 4], 'tab:q14',
                      'Queens: $q!\\,\\gamma_i(q;n) = \\sum_m \\theta_{i,m}(n)\\,(q)_m$ for $1 \\le i \\le 4$. '
                      'The rows for $i \\le 3$ reproduce Part III; $\\gamma_4$ is new.')
          + '\n' + theta_table(resq, Lq, [5, 6, 7], 'tab:q57',
                               'Queens: $\\theta_{i,m}(n)$ for $i = 5, 6, 7$. Here $[3\\mid n]$ is 1 when 3 divides $n$ '
                               'and 0 otherwise.')
          + '\n' + theta_table(resn, Ln, [1, 2, 3], 'tab:n13',
                               'Nightriders: $\\theta_{i,m}(n)$ for $i \\le 3$. The rows for $i \\le 2$ reproduce '
                               'Part V; the constant part of $\\gamma_3$ is new.'))

NINE = json.load(open('gamma_to_9.json'))
rows9 = []
for i9 in (8, 9):
    rows = []
    for m in range(1, 2 * i9 + 1):
        v = [Fr(NINE['theta'][r][i9][m]) for r in range(60)]
        if any(v):
            rows += split_rows(str(i9) if not rows else '', str(m), wave_term(v))
    rows9.append(rows)
for i7 in range(1, 8):
    ms7, R7, _ = resq[i7]
    assert all(Fr(NINE['theta'][r][i7][m]) == v for r in range(60) for m, v in zip(ms7, R7[r % Lq]))
WAVES = ('$\\chi(n) = 0, 1, -1$ for $n \\equiv 0, 1, 2 \\pmod 3$, and $\\kappa(n) = 2, 0, -1, -1, 0$ for '
         '$n \\equiv 0, 1, 2, 3, 4 \\pmod 5$')
q89 = latex_table('tab:q89', 'Queens: $\\theta_{i,m}(n)$ for $i = 8, 9$. Here ' + WAVES + '.', 'rrl',
                  ['$i$', '$m$', '$\\theta_{i,m}(n)$'], rows9)
at = tables.index('```{=latex}', tables.index('tab:q57'))
tables = tables[:at] + q89 + '\n' + tables[at:]

groups = []
for k in range(2, 11):
    rows = []
    for t in range(len(NINE['c'][str(k)][0])):
        v = [Fr(NINE['c'][str(k)][r][t]) for r in range(60)]
        rows += split_rows(str(k) if not rows else '', str(t), wave_term(v))
    groups.append(rows)
ctable = latex_table('tab:ckt',
                     'Queens: the connected coefficients $c_{k,t}(n)$, the coefficient of $n^{k+1-t}$ in $C_k(n)$, used '
                     'for $\\gamma_0, \\dots, \\gamma_9$: those with $t \\le 10 - k$. $C_1(n) = n^2$; coefficients not '
                     'listed for $k \\le 4$ are zero. Here ' + WAVES + '.', 'rrl',
                     ['$k$', '$t$', '$c_{k,t}(n)$'], groups)
nctable = ck_table(CkN, LkN, 3, 'tab:nckt',
                   'Nightriders: the connected coefficients $c_{k,t}(n)$ used for $\\gamma_0, \\dots, \\gamma_3$: '
                   'those with $t \\le 4 - k$. $C_1(n) = n^2$.')


# ---- worked gamma_4
def cval(k, t, r):
    if k == 1:
        return Fr(1) if t == 0 else Fr(0)
    return CkQ[k][r % LkQ[k]][k + 1 - t] if 0 <= t <= k + 1 else Fr(0)


i = 4
theta4, grows = {}, []
for nb in range(1, i + 1):
    for lam in combinations_with_replacement(range(2, i + 2), nb):
        if sum(k - 1 for k in lam) > i:
            continue
        tau = i - sum(k - 1 for k in lam)
        w = Fr(1)
        for k in lam:
            w /= factorial(k)
        for c in Counter(lam).values():
            w /= factorial(c)
        Svals = set()
        for r in range(6):
            def total(j, left):
                if j == len(lam):
                    return Fr(1) if left == 0 else Fr(0)
                return sum(cval(lam[j], t, r) * total(j + 1, left - t) for t in range(left + 1))
            Svals.add(total(0, tau))
        assert len(Svals) == 1
        S = Svals.pop()
        m = sum(lam)
        theta4[m] = theta4.get(m, Fr(0)) + w * S
        grows.append([f'$\\{{{", ".join(map(str, lam))}\\}}$', str(m), f'${frac(w)}$', f'${frac(S)}$', f'${frac(w * S)}$'])
ms, R, _ = resq[4]
assert all(theta4.get(m, Fr(0)) == v for m, v in zip(ms, R[0])), 'worked derivation disagrees with theta_4'
gtable = latex_table('tab:g4',
                     'The derivation of $q!\\,\\gamma_4$ by Theorem \\ref{thm:reduction}: one row per multiset '
                     '$\\lambda$ of block sizes $k_j \\ge 2$ with $\\sum (k_j - 1) \\le 4$, its weight '
                     '$w = 1/(\\prod k_j!\\prod m_\\lambda(s)!)$, the sum $S = \\sum \\prod c_{k_j,t_j}$ over '
                     '$t_1 + \\dots + t_r = 4 - \\sum(k_j - 1)$, and its contribution $wS$ to '
                     '$\\theta_{4,|\\lambda|}$. All entries are constant in $n$.',
                     'lrrrr', ['$\\lambda$', '$|\\lambda|$', '$w$', '$S$', '$wS$'], [grows])

# ---- pole-order bounds and actual orders for C_6, C_7, C_8
prow = []
for k in ('6', '7', '8'):
    req = 2 * int(k) - 8
    cells = []
    for o in map(str, range(1, 8)):
        b = NINE['E'][k][o]
        a = NINE['actual'][k].get(o)
        assert (a is None) == (b < req)
        cells.append(f'{b}' if a is None else f'{b} ({a or "--"})')
    assert all(v < req for o, v in NINE['E'][k].items() if int(o) > 7)
    prow.append([f'$C_{k}$', str(req)] + cells)
ptable = latex_table('tab:poles',
                     'Pole orders for $\\gamma_9$. The required order is $2k - 8$. The entries are the bounds $E_k(o)$ on '
                     'the order of the pole of $C_k$ at a primitive $o$-th root of unity; for $o \\ge 8$ they are all below '
                     'the required order. Where the bound reaches the required order, the actual order of the pole is '
                     'given in parentheses, or a dash if it is below the required order.',
                     'lrrrrrrrr', ['', 'required'] + [f'$o = {o}$' for o in range(1, 8)], [prow])

open(os.path.join(HERE, 'tables.md'), 'w').write('\n'.join([tables, ctable, gtable, ptable, nctable]))
src = open(os.path.join(HERE, 'gamma-paper.md')).read()
for ph, tb in (('<<TABLES>>', tables), ('<<CTABLE>>', ctable), ('<<G4TABLE>>', gtable), ('<<POLETABLE>>', ptable),
               ('<<NCTABLE>>', nctable)):
    assert src.count(ph) == 1, ph
    src = src.replace(ph, tb)
open(os.path.join(HERE, 'gamma-paper_full.md'), 'w').write(src)
print('tables written')
