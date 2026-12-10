# The top eight coefficients of the q-queens counting quasipolynomial, for every q

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25072431.svg)](https://doi.org/10.5281/zenodo.25072431)

Archived at Zenodo: [10.5281/zenodo.25072431](https://doi.org/10.5281/zenodo.25072431) always resolves to the latest
version.
- **Version 1.0.3**, [10.5281/zenodo.25073358](https://doi.org/10.5281/zenodo.25073358), revises the paper after review: fuller explanations (component factorisation, pole-order bounds,
  conventions), tables of the connected coefficients used and a worked γ₄, and a corollary on the Φ₂ and Φ₃ factors of
  the denominator. It adds `check_by_interpolation.py`, and the checks now exit nonzero on any mismatch.
- **Version 1.0.2**, [10.5281/zenodo.25072645](https://doi.org/10.5281/zenodo.25072645), revises the paper's introduction (history and background); code and data are unchanged.
- **Version 1.0.1** adds this DOI to the paper; code and data are unchanged.
- **Version 1.0.0** is [10.5281/zenodo.25072432](https://doi.org/10.5281/zenodo.25072432).

Let a_q(n) be the number of ways to place q nonattacking queens on an n × n board. For each q it is a
quasipolynomial in n, a_q(n) = Σᵢ γᵢ(q; n) n^{2q−i}, and q!·γᵢ is a polynomial in q (Chaiken, Hanusa and Zaslavsky).
Formulas were known for γ₀ to γ₃. This repository gives **γ₄, γ₅, γ₆ and γ₇ for every q**, for example

q!·γ₄ = 11(q)₃ + 729/8 (q)₄ + 21799/180 (q)₅ + 14017/288 (q)₆ + 1525/216 (q)₇ + 625/1944 (q)₈,

where (q)_m = q(q−1)⋯(q−m+1).
- **Periods in n:** γ₄ is constant, γ₅ and γ₆ have period 2, and γ₇ has period 6.
- **Nightriders:** the full γ₃ for every q.
- **Denominator:** the reduced denominator of Σ a_q(n) xⁿ contains Φ₃ with multiplicity exactly 2q − 6 for every q ≥ 4
  (and Φ₂ with multiplicity 2q − 4 for q ≥ 3), as Kotěšovec conjectured.

The paper is [`paper/gamma-paper.pdf`](paper/gamma-paper.pdf).

## The idea

By the exponential formula over connected flats of the attack arrangement, q!·a_q(n) is a sum over set partitions of
products of connected contributions C_k(n). A connected flat on k pieces has dimension at most k + 1, so C_k has
degree at most k + 1. Counting degrees then shows that γᵢ depends only on the top coefficients of C₁, …, C_{i+1}
(Theorem 2 of the paper). The eight-queens computation gave C₁ to C₈ exactly, so γ₀ to γ₇ follow for every q.

## Run it

Only the Python 3 standard library is needed. Everything takes under a minute.

```
python3 gamma_from_connected.py 7    # q!·gamma_i for i <= 7, every q  (outputs/gamma_q_all.txt)
python3 check_against_gf.py          # check against the exact generating functions, q = 2..8 (outputs/check_against_gf.log)
python3 nightriders_gamma.py         # nightrider gamma_1..gamma_3, with checks (outputs/nightriders_gamma.log)
python3 check_by_interpolation.py    # independent check, no shared pole code: q = 2..6 (outputs/check_by_interpolation.log)
paper/build.sh                       # tables from the computation, then pandoc and tectonic
```

`check_against_gf.py` expands each exact generating function at its poles of order ≥ 2q − 6, at roots of unity of
order 1, 2, 3 and 6. It reads off γ₀ … γ₇ in every residue class of n mod 6, and compares them with the formulas.
- **Result:** all agree for q = 2, …, 8.
- **Independence:** the generating functions for q ≤ 6 are from the OEIS (Lucas, Landau, Kotěšovec, Karavaev), not
  from our computation.
- **Exit status:** each check script exits with status 1 if anything disagrees.

## Contents

| Path | What it is |
|---|---|
| `gamma_from_connected.py` | The reduction (Theorem 2). C₂ to C₅ are interpolated exactly on each residue class. C₆ to C₈ enter only through their top coefficients, taken from the exact principal parts. |
| `poles.py` | Exact principal parts at roots of unity of order 1, 2, 3 and 6, in ℚ(ω), ω = e^{2πi/3}. |
| `check_against_gf.py` | The check against the exact generating functions. |
| `check_by_interpolation.py` | A second check that does not use `poles.py`: for q = 2..6 it interpolates each exact generating function on every residue class mod its period and compares the top eight coefficients. |
| `nightriders_gamma.py` | The nightrider γ₁ to γ₃, checked against Part V (Thms 7.2, 7.3) and the generating functions for q = 2, 3, 4. |
| `outputs/` | The output of the three scripts. |
| `paper/` | The paper (PDF, LaTeX, Markdown). `make_tables.py` writes its Tables 1–3 directly from the computation. |
| `data/queens/engine_k1..k8` | C₁ to C₈ for queens: the per-key numerators of Σ C_k(n) zⁿ = z Σ ν(z)/Π(1 − z^m). Byte-identical copies of `results/engine_numerators/` in [Mind37/eight-queens](https://github.com/Mind37/eight-queens) (doi:10.5281/zenodo.24991427). |
| `data/queens/gf_q2..q8.txt` | The exact generating functions P/D for 2 to 8 queens (line 1 = P, line 2 = D). q ≤ 7 are copies of `results/lower_q/` in Mind37/eight-queens; q = 8 is from its `result_q8.json`. |
| `data/nightriders/` | C₁ to C₄ and the generating functions for 2 to 4 nightriders, from [Mind37/nightriders](https://github.com/Mind37/nightriders) (doi:10.5281/zenodo.25069434). |

## License and citation

Code: MIT License (see `LICENSE`). Data files: CC BY 4.0. The paper in `paper/` is © 2026 Bill Parker; it is
included so the archive is self-contained.

If you use this, please cite the paper and this archive (see `CITATION.cff`).

The software was developed with substantial assistance from Claude, an AI system by Anthropic. The author reviewed
the work and takes responsibility for it.
