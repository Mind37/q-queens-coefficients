"""Write the three figures of the introduction as TikZ: figure_groups.tex, figure_shapes.tex, figure_factors.tex.

The queens' positions are checked: the attack lines drawn are exactly the attacks that hold, and the groups are the
connected components. The factor chart is read off Kotesovec's formula and compared with gamma_to_9.json.
"""
import json
import os
from itertools import combinations
from math import gcd

HERE = os.path.dirname(os.path.abspath(__file__))
GREY = ['gray!45', 'gray!20', 'white']


def write(name, lines):
    with open(os.path.join(HERE, name), 'w') as f:
        f.write('\n'.join(lines) + '\n')


def line(a, b):
    """Direction of the common line of two squares: r, c, u (x+y), v (x-y), or None."""
    (x, y), (X, Y) = a, b
    return 'r' if y == Y else 'c' if x == X else 'u' if x + y == X + Y else 'v' if x - y == X - Y else None


def components(pts):
    left, out = set(pts), []
    while left:
        comp, new = set(), {left.pop()}
        while new:
            comp |= new
            new = {p for p in left if any(line(p, q) for q in new)}
            left -= new
        out.append(comp)
    return out


def queen(p, label='Q', fill='black', text='white', dx=0.0, dy=0.0):
    x, y = p[0] + 0.5 + dx, p[1] + 0.5 + dy
    return [f'\\fill[{fill}] ({x},{y}) circle (0.34);', f'\\draw[line width=0.5pt] ({x},{y}) circle (0.34);',
            f'\\node[{text}, font=\\scriptsize\\bfseries] at ({x},{y}) {{{label}}};']


def grid(n, m=None):
    m = m or n
    return [f'\\draw[gray!45, line width=0.3pt] (0,0) grid ({n},{m});', f'\\draw[line width=0.8pt] (0,0) rectangle ({n},{m});']


def seg(a, b, style='line width=1.3pt'):
    return f'\\draw[{style}] ({a[0] + 0.5},{a[1] + 0.5}) -- ({b[0] + 0.5},{b[1] + 0.5});'


# Figure 1: a placement of eight queens splits into groups linked by attacks.
A = [(1, 9), (4, 9), (4, 7)]
N = 12


def search():
    """First choice of a diagonal pair B and three single queens with no attack between different groups."""
    free = [(x, y) for x in range(N) for y in range(N) if not any(line((x, y), a) for a in A)]
    far = lambda p, S, d: all(abs(p[0] - X) + abs(p[1] - Y) >= d for X, Y in S)  # noqa: E731
    for b in free:
        c = (b[0] + 2, b[1] + 2)
        if c not in free or b[0] < 6 or not far(b, A, 5):
            continue
        rest = [p for p in free if not line(p, b) and not line(p, c) and far(p, A + [b, c], 3)]
        for three in combinations(rest, 3):
            if not any(line(p, q) for p, q in combinations(three, 2)) and all(far(p, set(three) - {p}, 4) for p in three):
                return [b, c], list(three)
    raise SystemExit('no placement found')


B, singles = search()
pts = A + B + singles
assert len(singles) == 3 and sorted(map(sorted, components(pts))) == sorted(map(sorted, [A, B] + [[s] for s in singles]))
edges = [(p, q) for p, q in combinations(pts, 2) if line(p, q)]
assert {frozenset(e) for e in edges} == {frozenset((A[0], A[1])), frozenset((A[1], A[2])), frozenset(B)}
def disc(x, y, fill):
    return f'\\filldraw[fill={fill}, draw=black, line width=0.7pt] ({x},{y}) circle (0.33);'


t = ['\\begin{tikzpicture}[scale=0.42]'] + grid(N) + [seg(p, q) for p, q in edges]
for group, fill in ((A, 'black'), (B, 'gray!55'), (singles, 'white')):
    t += [disc(x + 0.5, y + 0.5, fill) for x, y in group]
for y, fill, text in ((8.6, 'black', 'a linked group of 3 queens: part of $C_3(n)$'), (6.0, 'gray!55', 'a linked group of 2 queens: part of $C_2(n)$'),
                      (3.4, 'white', '3 single queens: $C_1(n)^3 = (n^2)^3$')):
    t += [disc(13.4, y, fill), f'\\node[right, font=\\small] at (14.0,{y}) {{{text}}};']
t.append('\\end{tikzpicture}')
write('figure_groups.tex', t)


# Figure 2: a tree, a cycle through three pieces, a cycle through two pieces.
def panel(pts, segs, shift, title, sub, twin=None, n=6):
    """segs: pairs of indices that are drawn; every other attack must follow from a drawn line through three queens."""
    drawn = [(pts[i], pts[j]) for i, j in segs]
    assert all(line(a, b) for a, b in drawn)
    out = [f'\\begin{{scope}}[shift={{({shift},0)}}]'] + grid(n) + [seg(a, b) for a, b in drawn]
    for i, p in enumerate(pts):
        if twin and i in twin:
            continue
        out += queen(p, str(i + 1))
    if twin:
        i, j = twin
        assert pts[i] == pts[j]
        out += queen(pts[i], '', 'gray!55', 'black', 0.17, 0.17) + queen(pts[j], f'{i + 1}{j + 1}', 'black', 'white', -0.06, -0.06)
    out += [f'\\node[font=\\small] at ({n / 2},-0.8) {{{title}}};', f'\\node[font=\\small] at ({n / 2},-1.9) {{{sub}}};', '\\end{scope}']
    return out


WANT = {frozenset(e) for e in [(0, 1), (1, 2), (0, 2), (1, 3), (2, 4)]}


def attacks(pts):
    return {frozenset(e) for e in combinations(range(len(pts)), 2) if line(pts[e[0]], pts[e[1]])}


row = [(0, 4), (2, 4), (5, 4)]                             # 1, 2, 3 in a row; 4 below 2; 5 on a diagonal of 3
tree = next(row + [(2, y), (5 - d, 4 - d)] for y in range(3) for d in (3, 2, 4)
            if attacks(row + [(2, y), (5 - d, 4 - d)]) == WANT)
cyc = [(1, 1), (4, 1), (4, 4), (1, 3)]
att = {frozenset(e) for e in combinations(range(4), 2) if line(cyc[e[0]], cyc[e[1]])}
assert att == {frozenset(e) for e in [(0, 1), (1, 2), (0, 2), (0, 3)]}, att
two = [(2, 2), (2, 2), (4, 4)]
t = ['\\begin{tikzpicture}[scale=0.62]']
t += panel(tree, [(0, 1), (1, 2), (1, 3), (2, 4)], 0, '(a) a tree', '$n^{k+1}$, $k = 5$')
t += panel(cyc, [(0, 1), (1, 2), (0, 2), (0, 3)], 8.4, '(b) a cycle', '$n^{k}$, $k = 4$')
# (c): row and column through the shared square, drawn as dashed lines, and a third queen on a diagonal
c = panel(two, [(0, 2)], 16.8, '(c) two queens on one square', '$n^{k}$, $k = 3$, weight $\\frac12$', twin=(0, 1))
c[3:3] = ['\\draw[dashed, line width=0.9pt] (0,2.5) -- (6,2.5);', '\\draw[dashed, line width=0.9pt] (2.5,0) -- (2.5,6);']
t += c + ['\\end{tikzpicture}']
write('figure_shapes.tex', t)

# Figure 3: the first coefficient gamma_i in which each cyclotomic factor appears.
fib = [0, 1, 1, 2, 3, 5, 8, 13]
first = {}                                                # order m -> (k, i); exponent 2(q-k+1) = 2q+1-i
for k in range(3, 7):
    for m in range(fib[k - 1] + 1, fib[k] + 1):
        first[m] = (k, 2 * k - 1)
assert first == {2: (3, 5), 3: (4, 7), 4: (5, 9), 5: (5, 9), 6: (6, 11), 7: (6, 11), 8: (6, 11)}
theta = json.load(open(os.path.join(HERE, '..', 'gamma_to_9.json')))['theta']


def order_occurs(i, m):
    """Does gamma_i (some q) have a component at the primitive m-th roots of unity? Exact test for m | 60, m <= 5."""
    from fractions import Fraction as F
    for col in range(19):
        f = [F(theta[r][i][col]) for r in range(60)]
        # projection on orders dividing d: average over the subgroup dZ; Moebius over d | m
        proj = [F(0)] * 60
        for d in [d for d in range(1, m + 1) if m % d == 0]:
            q, mu = m // d, 1
            for p in (2, 3, 5):
                if q % (p * p) == 0:
                    mu = 0
                elif q % p == 0:
                    mu = -mu
            if mu:
                for r in range(60):
                    proj[r] += mu * sum(f[(r + d * j) % 60] for j in range(60 // gcd(d, 60))) / F(60 // d)
        if any(proj):
            return True
    return False


for m in (2, 3, 4, 5):
    seen = [i for i in range(10) if order_occurs(i, m)]
    assert min(seen) == first[m][1], (m, seen)
assert not any(order_occurs(i, 6) for i in range(10))

t = ['\\begin{tikzpicture}[xscale=0.86, yscale=0.62]']
rows = [(3, '$\\Phi_2$', '$2q-4$'), (4, '$\\Phi_3$', '$2q-6$'), (5, '$\\Phi_4,\\ \\Phi_5$', '$2q-8$'), (6, '$\\Phi_6,\\ \\Phi_7,\\ \\Phi_8$', '$2q-10$')]
for i in range(12):
    t.append(f'\\node[font=\\small] at ({i + 0.5},4.45) {{$\\gamma_{{{i}}}$}};')
t.append('\\node[left, font=\\small] at (-0.2,4.45) {factor};')
t.append('\\node[right, font=\\small] at (12.2,4.45) {exponent};')
for j, (k, name, ex) in enumerate(rows):
    y, i = 3 - j, 2 * k - 1
    t.append(f'\\fill[gray!{25 if k < 6 else 45}] ({i},{y}) rectangle (12,{y + 1});')
    t.append(f'\\node[left, font=\\small] at (-0.2,{y + 0.5}) {{{name}}};')
    t.append(f'\\node[right, font=\\small] at (12.2,{y + 0.5}) {{{ex}}};')
    t.append(f'\\node[font=\\small\\bfseries] at ({i + 0.5},{y + 0.5}) {{{k}}};')
t += ['\\draw[gray!60, line width=0.3pt] (0,0) grid (12,4);', '\\draw[line width=0.8pt] (0,0) rectangle (12,4);',
      '\\draw[line width=0.8pt, dashed] (10,-0.35) -- (10,4.9);', '\\end{tikzpicture}']
write('figure_factors.tex', t)
print('figures written; all positions and the factor chart checked')
