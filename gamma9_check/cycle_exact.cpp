// Leading coefficients c_{k,0} (k <= 10) and second coefficients c_{k,1} (k <= 9) of C_k for queens, exactly, over Q.
// Paper, Section 5. No floating point, no modular arithmetic, nothing fitted.
//
// Board [-1/2,1/2]^2. Directions 0 row (y), 1 column (x), 2 x+y, 3 x-y. On the line of direction d at coordinate t the
// points are p(r,t); for every direction e != d the coordinate of p is ce*r + de*t.
// Trees:  W_d(t) = 1 + z * integral of H(p(r,t)) dr,  H = product of the four W at p.
// Cycles: f J (d,t) = z * integral of H(p(r,t)) * sum_{e != d} f_e(e(p)) dr. J is the one-step operator (diagonal to
// diagonal has kernel weight 1/2, which cancels |dv/dr| = 2). The parity of the diagonals splits the trace of the limit
// operator into tr J^m + tr J'^m, J' = J restricted to the two diagonal directions.
// tr J^m = integral over s of G_m(s), G_m(s) = <v_a, v_b>, a + b = m, v_j = j steps from the base line s.
// For fixed s every v_j is piecewise polynomial in t, with breakpoints affine in s. Every comparison of two breakpoints
// made at a sample s0 is recorded with the interval of s on which it holds. On the intersection of these intervals the
// combinatorics is constant, so v_j is one polynomial in (s, t) on each cell. These polynomials are computed symbolically.
//
// clang++ -O2 -std=c++17 -I/opt/homebrew/include cycle_exact.cpp -L/opt/homebrew/lib -lgmpxx -lgmp -o cycle_exact
// ./cycle_exact [K = 9] [threads = 8]
#include <gmpxx.h>
#include <algorithm>
#include <array>
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <map>
#include <mutex>
#include <thread>
#include <vector>
using namespace std;
typedef mpq_class Q;
typedef vector<Q> Poly;
static int K = 9;
static const int OM = 10, G = 8;                          // tree orders, grid 1/G (Lemma 6: 2^3 suffices up to order 10)
static Q q(long a, long b = 1) { Q x(a, b); x.canonicalize(); return x; }
static const int CE[4][4] = {{0, 1, 1, 1}, {1, 0, 1, -1}, {-1, 1, 0, 2}, {1, 1, 2, 0}};
static const int DE[4][4] = {{0, 0, 1, -1}, {0, 0, 1, 1}, {1, 0, 0, -1}, {-1, 0, -1, 0}};
static Q half_(int d) { return d < 2 ? q(1, 2) : q(1); }  // range of the coordinate: [-half, half]

struct Aff { Q a, b; bool operator==(const Aff& o) const { return a == o.a && b == o.b; } };   // a*s + b
struct Nongeneric {};
struct Ctx {                                              // sample point and the interval on which all comparisons hold
  Q s, lo, hi;
  Q val(const Aff& x) const { return x.a * s + x.b; }
  int cmp(const Aff& x, const Aff& y) {
    if (x == y) return 0;
    Q da = x.a - y.a, db = x.b - y.b, v = da * s + db;
    if (v == 0) throw Nongeneric();
    if (da != 0) { Q z = -db / da; if (z < s) { if (z > lo) lo = z; } else if (z < hi) hi = z; }
    return sgn(v);
  }
  vector<Aff> sorted(vector<Aff> v) {
    vector<pair<Q, int>> k;
    for (size_t i = 0; i < v.size(); i++) k.push_back({val(v[i]), (int)i});
    sort(k.begin(), k.end());
    vector<Aff> out;
    for (auto& p : k) if (out.empty() || cmp(out.back(), v[p.second]) != 0) out.push_back(v[p.second]);
    return out;
  }
  vector<Aff> clipped(const vector<Aff>& v, const Q& h) { // sorted, inside [-h, h], with both ends
    Aff A{0, -h}, B{0, h};
    vector<Aff> w{A, B};
    for (auto& x : v) if (cmp(x, A) > 0 && cmp(x, B) < 0) w.push_back(x);
    return sorted(w);
  }
};

static Q ev(const Poly& p, const Q& x) { Q r = 0; for (int i = (int)p.size() - 1; i >= 0; i--) r = r * x + p[i]; return r; }
// Rules on n equally spaced interior nodes (i+1)/(n+1) of [0,1]: quadrature weights and interpolation matrices.
static vector<vector<Q>> QW(16);
static vector<vector<Poly>> LB(16);
static void rules() {
  for (int n = 1; n < 16; n++) {
    LB[n].resize(n); QW[n].resize(n);
    for (int i = 0; i < n; i++) {
      Poly p{1};
      for (int j = 0; j < n; j++) if (j != i) {           // times (x - xj)/(xi - xj)
        Q xj = q(j + 1, n + 1), d = q(i - j, n + 1);
        Poly r(p.size() + 1);
        for (size_t u = 0; u < p.size(); u++) { r[u + 1] += p[u] / d; r[u] -= p[u] * xj / d; }
        p = r;
      }
      LB[n][i] = p;
      Q w = 0; for (size_t u = 0; u < p.size(); u++) w += p[u] / (long)(u + 1);
      QW[n][i] = w;
    }
  }
}
static Poly fit(const vector<Q>& y, const Q& a, const Q& b) {   // polynomial in t through the nodes of [a,b]
  int n = y.size(); Poly loc(n);
  for (int i = 0; i < n; i++) for (int u = 0; u < n; u++) loc[u] += y[i] * LB[n][i][u];
  Poly out{0}; Q h = 1 / Q(b - a);                         // substitute x = (t - a) h
  for (int u = n - 1; u >= 0; u--) {
    Poly r(out.size() + 1);
    for (size_t j = 0; j < out.size(); j++) { r[j + 1] += out[j] * h; r[j] -= out[j] * a * h; }
    r[0] += loc[u]; out = r;
  }
  while (out.size() > 1 && out.back() == 0) out.pop_back();
  return out;
}
static bool zero(const Poly& p) { for (auto& c : p) if (c != 0) return false; return true; }

static vector<vector<Poly>> W[2];                         // W[type][order][cell], cells of length 1/G; type 1 on [-1,1]
static int lev[2][OM + 1];                                // breakpoints of order <= o lie in 2^-lev Z (plus the ends)
static vector<Q> grid[2][OM + 1];
static void Wat(int d, const Q& t, int e, vector<Q>& out) {
  int ty = d >= 2; Q x = (t + half_(d)) * G; mpz_class c = x.get_num() / x.get_den();
  int cells = ty ? 2 * G : G, i = min((int)c.get_si(), cells - 1);
  out.assign(e + 1, 0); out[0] = 1;
  for (int o = 1; o <= e; o++) out[o] = ev(W[ty][o][i], t);
}
static vector<Q> mul(const vector<Q>& a, const vector<Q>& b) {
  vector<Q> c(a.size());
  for (size_t i = 0; i < a.size(); i++) for (size_t j = 0; i + j < a.size(); j++) c[i + j] += a[i] * b[j];
  return c;
}
static vector<Q> Hrest(int d, const Q& r, const Q& t, int e) {  // product of the three W of the directions other than d
  vector<Q> p, w; bool first = true;
  for (int x = 0; x < 4; x++) if (x != d) { Wat(x, CE[d][x] * r + DE[d][x] * t, e, w); if (first) p = w, first = false; else p = mul(p, w); }
  return p;
}
static void rrange(int d, const Q& t, Q& lo, Q& hi) {
  lo = q(-1, 2); hi = q(1, 2);
  if (d == 2) { lo = max(lo, Q(t - q(1, 2))); hi = min(hi, Q(t + q(1, 2))); }
  if (d == 3) { lo = max(lo, Q(t - q(1, 2))); hi = min(hi, Q(t + q(1, 2))); }
}
static void clean(vector<Q>& b, const Q& lo, const Q& hi) {
  vector<Q> c{lo, hi}; for (auto& x : b) if (x > lo && x < hi) c.push_back(x);
  sort(c.begin(), c.end()); c.erase(unique(c.begin(), c.end()), c.end()); b = c;
}
static void trees() {
  int al[OM + 1] = {0}, de[OM + 1] = {0};
  for (int o = 2; o <= OM; o++) { de[o] = max(al[o - 1], de[o - 1]); al[o] = max({al[o - 1], de[o - 1], o >= 3 ? de[o - 2] + 1 : 0}); }
  for (int o = 0; o <= OM; o++) {
    long m = 1L << al[o]; for (long i = 0; i <= m; i++) grid[0][o].push_back(q(i, m) - q(1, 2));
    if (o == 0) grid[1][o] = {q(-1), q(1)};
    else { m = 1L << de[o]; for (long i = -m; i <= m; i++) grid[1][o].push_back(q(i, m)); }
    if ((1 << max(al[o], de[o])) > G) { puts("grid too coarse"); exit(1); }
  }
  for (int ty = 0; ty < 2; ty++) W[ty].assign(OM + 1, {});
  for (int o = 1; o <= OM; o++) for (int ty = 0; ty < 2; ty++) {
    int d = ty ? 2 : 0, cells = ty ? 2 * G : G; vector<Poly> res;
    for (int c = 0; c < cells; c++) {
      Q a = q(c, G) - half_(d), b = a + q(1, G); vector<Q> y;
      for (int i = 0; i <= o; i++) {                       // degree <= o
        Q t = a + (b - a) * q(i + 1, o + 2), lo, hi, tot = 0; rrange(d, t, lo, hi);
        vector<Q> br; for (int e = 0; e < 4; e++) if (e != d) for (auto& g : grid[e >= 2][o - 1]) br.push_back((g - DE[d][e] * t) / CE[d][e]);
        clean(br, lo, hi);
        vector<Q> wt; Wat(d, t, o - 1, wt);
        for (size_t p = 0; p + 1 < br.size(); p++) for (int j = 0; j < o; j++) {
          Q r = br[p] + (br[p + 1] - br[p]) * q(j + 1, o + 1);
          vector<Q> h = Hrest(d, r, t, o - 1); Q s = 0;
          for (int u = 0; u < o; u++) s += h[u] * wt[o - 1 - u];
          tot += s * QW[o][j] * (br[p + 1] - br[p]);
        }
        y.push_back(tot);
      }
      res.push_back(fit(y, a, b));
    }
    W[ty][o] = res;
  }
}

struct BP {                                               // polynomial in two variables, total degree <= n
  int n; vector<Q> c;
  BP(int n = 0) : n(n), c((n + 1) * (n + 1)) {}
  Q& at(int i, int j) { return c[i * (n + 1) + j]; }
  const Q& at(int i, int j) const { return c[i * (n + 1) + j]; }
  bool zero() const { for (auto& x : c) if (x != 0) return false; return true; }
};
static BP bmul(const BP& f, const BP& g) {
  BP h(f.n + g.n);
  for (int i = 0; i <= f.n; i++) for (int j = 0; i + j <= f.n; j++) if (f.at(i, j) != 0)
    for (int a = 0; a <= g.n; a++) for (int b = 0; a + b <= g.n; b++) if (g.at(a, b) != 0) h.at(i + a, j + b) += f.at(i, j) * g.at(a, b);
  return h;
}
static void badd(BP& f, const BP& g) { for (int i = 0; i <= g.n; i++) for (int j = 0; i + j <= g.n; j++) if (g.at(i, j) != 0) f.at(i, j) += g.at(i, j); }

// H on target line (d,t) at the point where the coordinate of direction x is X: polynomials in (X,t), orders 0..OH,
// for the cells (length 1/4, enough up to order 7) of the four coordinates that contain the sample point.
static const int OH = 7, GH = 4;
static const vector<BP>& Hpoly(int d, int x, const Q& X0, const Q& t0) {
  static thread_local map<array<int, 6>, vector<BP>> memo;
  array<int, 6> key{d, x, 0, 0, 0, 0}; Q al[4], be[4];
  for (int w = 0; w < 4; w++) {                           // coordinate w = al X + be t
    if (w == d) al[w] = 0, be[w] = 1;
    else { al[w] = q(CE[d][w]) / CE[d][x]; be[w] = DE[d][w] - al[w] * DE[d][x]; }
    Q y = (al[w] * X0 + be[w] * t0 + half_(w)) * GH; mpz_class c = y.get_num() / y.get_den();
    if (y < 0 || y > (w < 2 ? GH : 2 * GH)) { puts("outside the board"); exit(1); }
    key[2 + w] = c.get_si();
  }
  auto it = memo.find(key); if (it != memo.end()) return it->second;
  vector<BP> H;
  for (int w = 0; w < 4; w++) {
    vector<BP> V{BP(0)}; V[0].at(0, 0) = 1; BP lin(1); lin.at(1, 0) = al[w]; lin.at(0, 1) = be[w];
    for (int o = 1; o <= OH; o++) {
      const Poly& p = W[w >= 2][o][key[2 + w] * (G / GH)]; BP v(o), pw(0); pw.at(0, 0) = 1;
      for (size_t i = 0; i < p.size(); i++) { if (i) pw = bmul(pw, lin); for (int a = 0; a <= pw.n; a++) for (int b = 0; a + b <= pw.n; b++) v.at(a, b) += p[i] * pw.at(a, b); }
      V.push_back(v);
    }
    if (!w) { H = V; continue; }
    vector<BP> N; for (int o = 0; o <= OH; o++) { BP v(o); for (int i = 0; i <= o; i++) badd(v, bmul(H[i], V[o - i])); N.push_back(v); }
    H = N;
  }
  return memo[key] = H;
}

struct PW { vector<Aff> br; vector<BP> p; };              // cells in t, polynomials in (s,t)
struct State { vector<PW> f[4]; };                        // f[d][e]; empty if direction d is absent

static State first(Ctx& X, int d0, int E, bool diag, bool eval) {
  State S;
  for (int d = 0; d < 4; d++) if (d != d0 && !(diag && d < 2)) for (int e = 0; e <= E; e++) {
    // p = intersection of line (d0, s) and line (d, t): r = (s - DE t)/CE on the target line d
    Q c0 = CE[d][d0], e0 = DE[d][d0], wt = (d >= 2 && d0 >= 2) ? q(1, 2) : q(1);
    vector<Aff> v; for (auto& g : grid[d >= 2][e]) v.push_back({0, g});
    for (int x = 0; x < 4; x++) if (x != d && x != d0) {  // coordinate x at p: cs*s + ct*t
      Q cs = CE[d][x] / c0, ct = DE[d][x] - CE[d][x] * e0 / c0;
      for (auto& g : grid[x >= 2][e]) if (ct != 0) v.push_back({-cs / ct, g / ct});
    }
    PW P; P.br = X.clipped(v, half_(d));
    if (eval) for (size_t i = 0; i + 1 < P.br.size(); i++) {
      Q t = (X.val(P.br[i]) + X.val(P.br[i + 1])) / 2, r = (X.s - e0 * t) / c0, lo, hi; rrange(d, t, lo, hi);
      BP u(e); if (r > lo && r < hi) { u = Hpoly(d, d0, X.s, t)[e]; for (auto& z : u.c) z *= wt; }
      P.p.push_back(u);
    }
    S.f[d].push_back(P);
  }
  return S;
}

struct Lim { Q v, u, w, c; bool operator<(const Lim& o) const { return v < o.v; } };   // X = u s + w t + c, value v

static State step(Ctx& X, const State& S, int j1, int E, bool diag, bool eval) {   // v_{j1} from v_{j1 - 1}
  State T;
  for (int d = 0; d < 4; d++) if (!(diag && d < 2)) for (int e = 0; e <= E; e++) {
    vector<Aff> v; for (auto& g : grid[d >= 2][e]) v.push_back({0, g});
    for (int e1 = 0; e1 <= e; e1++) for (int x = 0; x < 4; x++) {
      if (x == d || S.f[x].empty()) continue;             // breakpoints of the source merged with those of W
      vector<Aff> F = S.f[x][e1].br; for (auto& g : grid[x >= 2][e - e1]) F.push_back({0, g}); F = X.sorted(F);
      vector<Aff> H[4]; for (int y = 0; y < 4; y++) for (auto& g : grid[y >= 2][e - e1]) H[y].push_back({0, g});
      H[x] = F;
      for (int y = 0; y < 4; y++) for (int w = y + 1; w < 4; w++) if (y != d && w != d) {
        Q sl = q(DE[d][w]) / CE[d][w] - q(DE[d][y]) / CE[d][y];
        if (sl == 0) { puts("parallel"); exit(1); }
        Q ky = 1 / (CE[d][y] * sl), kw = 1 / (CE[d][w] * sl);
        for (auto& A : H[y]) for (auto& B : H[w]) v.push_back({B.a * kw - A.a * ky, B.b * kw - A.b * ky});
      }
    }
    sort(v.begin(), v.end(), [](const Aff& m, const Aff& n) { return m.a != n.a ? m.a < n.a : m.b < n.b; });
    v.erase(unique(v.begin(), v.end()), v.end());         // drop exact duplicates before the recorded comparisons
    PW P; P.br = X.clipped(v, half_(d));
    const int D = e + j1 - 1;                             // total degree of the result
    if (eval) for (size_t i = 0; i + 1 < P.br.size(); i++) {
      Q t = (X.val(P.br[i]) + X.val(P.br[i + 1])) / 2, rl, rh; rrange(d, t, rl, rh); BP out(D);
      for (int e1 = 0; e1 <= e; e1++) for (int x = 0; x < 4; x++) {
        if (x == d || S.f[x].empty()) continue;
        const PW& f = S.f[x][e1]; const int e2 = e - e1; const Q ce = CE[d][x], de = DE[d][x];
        Q xl = ce * rl + de * t, xh = ce * rh + de * t; if (xl > xh) swap(xl, xh);
        vector<Q> fv; vector<Lim> all, L;
        for (auto& B : f.br) { fv.push_back(X.val(B)); all.push_back({fv.back(), B.a, 0, B.b}); }
        for (int w = 0; w < 4; w++) if (w != d) for (auto& g : grid[w >= 2][e2]) {   // r = (g - DE t)/CE
          Q wt = de - ce * DE[d][w] / CE[d][w], c = ce * g / CE[d][w]; all.push_back({wt * t + c, 0, wt, c});
        }
        sort(all.begin(), all.end());
        for (auto& l : all) if (l.v >= xl && l.v <= xh && (L.empty() || L.back().v != l.v)) L.push_back(l);
        if (L.front().v != xl || L.back().v != xh) { puts("range"); exit(1); }
        for (size_t p = 0; p + 1 < L.size(); p++) {
          Q mid = (L[p].v + L[p + 1].v) / 2;
          const BP& g = f.p[int(upper_bound(fv.begin(), fv.end(), mid) - fv.begin()) - 1]; if (g.zero()) continue;
          const BP& h = Hpoly(d, x, mid, t)[e2];
          // integrand sum over s^a X^b t^c, a <= g.n; antiderivative in X; substitute the limits
          vector<BP> A(g.n + 1, BP(g.n + h.n + 1));       // A[a](X,t)
          for (int a = 0; a <= g.n; a++) for (int b = 0; a + b <= g.n; b++) if (g.at(a, b) != 0)
            for (int b2 = 0; b2 <= h.n; b2++) for (int c = 0; b2 + c <= h.n; c++) if (h.at(b2, c) != 0)
              A[a].at(b + b2 + 1, c) += g.at(a, b) * h.at(b2, c) / (long)((b + b2 + 1) * abs(CE[d][x]));
          for (int side = 0; side < 2; side++) {
            const Lim& l = L[p + side]; const int n = g.n + h.n + 1; const Q& k = l.u != 0 ? l.u : l.w; const bool ins = l.u != 0;
            vector<vector<Q>> pw(n + 1, vector<Q>(n + 1)); pw[0][0] = 1;      // (k y + c)^b
            for (int b = 1; b <= n; b++) for (int i2 = 0; i2 < b; i2++) { pw[b][i2] += pw[b - 1][i2] * l.c; pw[b][i2 + 1] += pw[b - 1][i2] * k; }
            for (int a = 0; a <= g.n; a++) for (int b = 1; b <= n; b++) for (int c = 0; b + c <= n; c++) {
              const Q& z = A[a].at(b, c); if (z == 0) continue;
              for (int i2 = 0; i2 <= b; i2++) if (pw[b][i2] != 0) {
                Q y = z * pw[b][i2]; int ds = a + (ins ? i2 : 0), dt = c + (ins ? 0 : i2);
                if (ds + dt > D) { puts("degree"); exit(1); }
                if (side) out.at(ds, dt) += y; else out.at(ds, dt) -= y;
              }
            }
          }
        }
      }
      P.p.push_back(out);
    }
    T.f[d].push_back(P);
  }
  return T;
}

typedef vector<vector<Q>> Tab;                            // [m][k]
static Tab traces(Ctx& X, int d0, bool diag, bool eval, const Q& slo, const Q& shi) {   // integrals over s in [slo,shi]
  int J = (K + 1) / 2; vector<State> v(J + 1);
  v[1] = first(X, d0, K - 2, diag, eval);
  for (int j = 2; j <= J; j++) v[j] = step(X, v[j - 1], j, K - 2 * j + 1, diag, eval);
  Tab R(K + 1, vector<Q>(K + 1));
  for (int m = 2; m <= K; m++) for (int e = 0; e <= K - m; e++) for (int e1 = 0; e1 <= e; e1++) for (int d = 0; d < 4; d++) {
    int a = m / 2; if (v[a].f[d].empty() || v[m - a].f[d].empty()) continue;
    const PW &A = v[a].f[d][e1], &B = v[m - a].f[d][e - e1];
    vector<Aff> u = A.br; u.insert(u.end(), B.br.begin(), B.br.end()); u = X.sorted(u);
    if (!eval) continue;
    size_t i = 0, j = 0; Poly tot(m + e + 1);             // polynomial in s, degree <= k - 1
    for (size_t c = 0; c + 1 < u.size(); c++) {
      Q lo = X.val(u[c]);
      while (X.val(A.br[i + 1]) <= lo) i++;
      while (X.val(B.br[j + 1]) <= lo) j++;
      const BP &f = A.p[i], &g = B.p[j]; if (f.zero() || g.zero()) continue;
      BP h = bmul(f, g);
      for (int side = 0; side < 2; side++) {
        const Aff& l = u[c + side]; Poly pw{1};
        for (int b = 0; b <= h.n; b++) {                  // t^(b+1)/(b+1) at t = l.a s + l.b
          Poly n(pw.size() + 1); for (size_t y = 0; y < pw.size(); y++) { n[y] += pw[y] * l.b; n[y + 1] += pw[y] * l.a; } pw = n;
          for (int x = 0; x + b <= h.n; x++) if (h.at(x, b) != 0) for (size_t y = 0; y < pw.size(); y++) if (pw[y] != 0) {
            Q z = h.at(x, b) * pw[y] / (long)(b + 1); if (side) tot.at(x + y) += z; else tot.at(x + y) -= z;
          }
        }
      }
    }
    Q pl = slo, ph = shi; for (size_t x = 0; x < tot.size(); x++) { R[m][m + e] += tot[x] * (ph - pl) / (long)(x + 1); pl *= slo; ph *= shi; }
  }
  return R;
}

struct Task { int d0; bool diag; Q lo, hi; };
int main(int ac, char** av) {
  if (ac > 1) K = atoi(av[1]);
  int nt = ac > 2 ? atoi(av[2]) : 8;
  if (K < 3 || K > OH + 2) { puts("K must be 3..9"); return 1; }
  bool plan = ac > 3;                                     // only count the cells
  rules(); trees();
  Q f = 1;
  for (int k = 1; k <= OM; k++) {                         // (4): c_{k,0} = (-1)^(k-1) (k-1)! [z^k] integral of W_row
    if (k > 1) f *= -(k - 1);
    Q s = 0; for (int c = 0; c < G; c++) { Poly& p = W[0][k][c]; Q a = q(c, G) - q(1, 2), b = a + q(1, G), pa = a, pb = b;
      for (size_t x = 0; x < p.size(); x++) { s += p[x] * (pb - pa) / (long)(x + 1); pa *= a; pb *= b; } }
    gmp_printf("c_{%d,0} = %Qd\n", k, Q(f * s).get_mpq_t());
  }
  fflush(stdout);
  vector<Task> todo;
  for (int i = 0; i < G / 2; i++) todo.push_back({0, false, q(i, G), q(i + 1, G)});
  for (int i = 0; i < G; i++) for (int g = 0; g < 2; g++) todo.push_back({2, g == 1, q(i, G), q(i + 1, G)});
  Tab tot(K + 1, vector<Q>(K + 1)); mutex mu; long cells[3] = {0}; Q length[3]; int busy = 0; bool bad = false;
  auto work = [&]() {
    for (;;) {
      Task T;
      { lock_guard<mutex> l(mu); if (todo.empty()) { if (!busy) return; } else { T = todo.back(); todo.pop_back(); busy++; goto go; } }
      this_thread::sleep_for(chrono::milliseconds(5)); continue;
    go:
      Ctx X; Q w = T.hi - T.lo;
      for (long a = 5003;; a += 16) {
        X.s = T.lo + w * q(a, 10007); X.lo = T.lo; X.hi = T.hi;
        try { traces(X, T.d0, T.diag, false, 0, 0); break; } catch (Nongeneric&) {}
      }
      Q lo = X.lo, hi = X.hi;
      { lock_guard<mutex> l(mu);
        if (lo > T.lo) todo.push_back({T.d0, T.diag, T.lo, lo});
        if (hi < T.hi) todo.push_back({T.d0, T.diag, hi, T.hi}); }
      Tab R(K + 1, vector<Q>(K + 1)); bool ok = true;
      if (!plan) {                                        // a second sample point: the comparisons must hold on the same interval
        Ctx Y; Y.s = (lo + hi) / 2; Y.lo = lo; Y.hi = hi;
        try { R = traces(Y, T.d0, T.diag, true, lo, hi); } catch (Nongeneric&) { ok = false; }
        if (Y.lo != lo || Y.hi != hi) ok = false;
      }
      { lock_guard<mutex> l(mu); int ty = T.d0 ? 1 + T.diag : 0; cells[ty]++; length[ty] += hi - lo; busy--; if (!ok) bad = true;
        for (int m = 2; m <= K; m++) for (int k = m; k <= K; k++) tot[m][k] += 4 * R[m][k]; }
    }
  };
  vector<thread> th; for (int i = 0; i < nt; i++) th.emplace_back(work);
  for (auto& t : th) t.join();
  gmp_printf("cells: rows %ld (length %Qd), diagonals %ld (%Qd), diagonals only %ld (%Qd)\n", cells[0], length[0].get_mpq_t(), cells[1], length[1].get_mpq_t(), cells[2], length[2].get_mpq_t());
  if (plan) return 0;
  f = 1;
  for (int k = 2; k <= K; k++) {
    f *= -k; Q s = 0; if (k == 2) f = 2;
    for (int m = 2; m <= k; m++) { Q c = f * tot[m][k] / (m == 2 ? 8 : 2 * m); s += c; gmp_printf("  k=%d m=%d  %Qd\n", k, m, c.get_mpq_t()); }
    gmp_printf("c_{%d,1} = %Qd\n", k, s.get_mpq_t());
  }
  puts(bad ? "FAILED: cell check" : "all cell checks passed");
  return bad;
}
