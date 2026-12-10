"""Exact principal parts at roots of unity of order dividing 6, in Q(w) with w = exp(2 pi i / 3), w^2 = -1 - w.

For a rational function F(z) = sum_n f(n) z^n, a pole at zeta of order e contributes sum_{s<=e} c_s C(n+s-1, s-1)
zeta^(-n) to f(n), whose terms have degree <= e - 1 in n. So the coefficients of n^d, d >= d0, come only from poles of
order >= d0 + 1. `top_part` adds those contributions over the given roots and returns, for each residue r mod 6, the
polynomial in n (exact rationals) whose coefficients of degree >= d0 are the true ones.
"""
from fractions import Fraction as Fr
from math import comb, factorial


class W:
    """a + b w, w = exp(2 pi i/3)."""
    __slots__ = ('a', 'b')

    def __init__(self, a=0, b=0):
        self.a, self.b = Fr(a), Fr(b)

    def __add__(self, o):
        o = o if isinstance(o, W) else W(o)
        return W(self.a + o.a, self.b + o.b)
    __radd__ = __add__

    def __neg__(self):
        return W(-self.a, -self.b)

    def __sub__(self, o):
        return self + (-(o if isinstance(o, W) else W(o)))

    def __mul__(self, o):
        if not isinstance(o, W):
            return W(self.a * o, self.b * o)
        # (a + b w)(c + d w) = ac + (ad + bc) w + bd w^2,  w^2 = -1 - w
        ac, bd = self.a * o.a, self.b * o.b
        return W(ac - bd, self.a * o.b + self.b * o.a - bd)
    __rmul__ = __mul__

    def inv(self):
        # 1/(a + b w) = (a + b w^2)/(a^2 - ab + b^2) = (a - b - b w)/N
        N = self.a * self.a - self.a * self.b + self.b * self.b
        return W((self.a - self.b) / N, -self.b / N)

    def __truediv__(self, o):
        return self * (o.inv() if isinstance(o, W) else W(Fr(1) / o))

    def iszero(self):
        return self.a == 0 and self.b == 0

    def __repr__(self):
        return f'({self.a} + {self.b}w)'


ONE, WW = W(1), W(0, 1)
# the roots of order 1, 2, 3, 6: 1, -1, w, w^2, -w^2 (= 1 + w), -w
ROOTS = {1: [ONE], 2: [W(-1)], 3: [WW, WW * WW], 6: [-(WW * WW), -WW]}


def power(z, k):
    out = ONE
    for _ in range(k):
        out = out * z
    return out


def zeta_pows(zeta, N):
    p = [ONE]
    for _ in range(N):
        p.append(p[-1] * zeta)
    return p


def taylor(coeffs, zeta, K, zp=None):
    """Taylor coefficients in t (0..K-1) of sum_i coeffs[i] z^i at z = zeta (1 - t)."""
    if zp is None:
        zp = zeta_pows(zeta, len(coeffs))
    out = [W() for _ in range(K)]
    for i, c in enumerate(coeffs):
        if c == 0:
            continue
        zc = zp[i] * c
        for j in range(min(i, K - 1) + 1):
            out[j] = out[j] + zc * (comb(i, j) * (-1) ** j)
    return out


def series_div(a, b, K):
    out = []
    inv0 = b[0].inv()
    for i in range(K):
        v = a[i] if i < len(a) else W()
        for j in range(i):
            if i - j < len(b):
                v = v - out[j] * b[i - j]
        out.append(v * inv0)
    return out


def series_mul(a, b, K):
    out = [W() for _ in range(K)]
    for i, x in enumerate(a[:K]):
        if x.iszero():
            continue
        for j, y in enumerate(b[:K - i]):
            out[i + j] = out[i + j] + x * y
    return out


def binom_poly(s):
    """C(n + s - 1, s - 1) as a polynomial in n (low to high)."""
    poly = [Fr(1)]
    for r in range(1, s):
        poly = [Fr(0)] + poly
        for u in range(len(poly) - 1):
            poly[u] += r * poly[u + 1]
    return [x / factorial(s - 1) for x in poly]


def add_principal(acc, cs, zeta, period=6):
    """acc[r] += sum_s cs[s] C(n+s-1, s-1) zeta^(-n) for n = r mod period (zeta^period = 1)."""
    zinv = zeta.inv()
    for r in range(period):
        f = power(zinv, r)
        for s, c in cs.items():
            if c.iszero():
                continue
            for d, x in enumerate(binom_poly(s)):
                acc[r][d] = acc[r][d] + f * c * x


def key_principal(num, ms, zeta, order, e_min):
    """Principal part at zeta of z * num(z) / prod(1 - z^m) (num: {deg: coeff}), if the pole order is >= e_min.
    Returns {s: c_s} or None."""
    e = sum(1 for m in ms if m % order == 0)
    if e < e_min:
        return None
    K = e
    zp = zeta_pows(zeta, max(max(num) + 2, max(ms) + 1))
    numc = [0] * (max(num) + 2)
    for d, c in num.items():
        numc[d + 1] += c  # the factor z
    Pt = taylor(numc, zeta, K, zp)
    den = [ONE] + [W()] * (K - 1)
    for m in ms:
        fm = [1] + [0] * (m - 1) + [-1]  # 1 - z^m
        ft = taylor(fm, zeta, K + 1, zp)
        if m % order == 0:
            assert ft[0].iszero()
            ft = ft[1:]  # divide by t
        den = series_mul(den, ft, K)
    b = series_div(Pt, den, K)  # F = t^(-e) * sum b_u t^u
    return {e - u: b[u] for u in range(K)}  # coefficient of 1/(1 - z/zeta)^s = t^-s
