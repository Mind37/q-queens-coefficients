# The top ten coefficients of the q-queens counting quasipolynomial, for every q

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25072431.svg)](https://doi.org/10.5281/zenodo.25072431)

Archived at Zenodo: [10.5281/zenodo.25072431](https://doi.org/10.5281/zenodo.25072431) always resolves to the latest
version.
- **Version 2.0.0**, [10.5281/zenodo.25697008](https://doi.org/10.5281/zenodo.25697008), extends the results from γ₇ to γ₉, and is by Bill Parker and Gabriel Arellano. It adds formulas for
  the top two coefficients of every C_k, the exponents of Φ₄ to Φ₈ in the denominator, an exact verification of the
  coefficients for q ≤ 8, and the programs in `gamma9_check/`.
- **Version 1.0.3**, [10.5281/zenodo.25073358](https://doi.org/10.5281/zenodo.25073358), revises the paper after review: fuller explanations (component factorisation, pole-order bounds,
  conventions), tables of the connected coefficients used and a worked γ₄, and a corollary on the Φ₂ and Φ₃ factors of
  the denominator. It adds `check_by_interpolation.py`, and the checks now exit nonzero on any mismatch.
- **Version 1.0.2**, [10.5281/zenodo.25072645](https://doi.org/10.5281/zenodo.25072645), revises the paper's introduction (history and background); code and data are unchanged.
- **Version 1.0.1** adds this DOI to the paper; code and data are unchanged.
- **Version 1.0.0** is [10.5281/zenodo.25072432](https://doi.org/10.5281/zenodo.25072432).

Let a_q(n) be the number of ways to place q nonattacking queens on an n × n board. For each q it is a
quasipolynomial in n, a_q(n) = Σᵢ γᵢ(q; n) n^{2q−i}, and q!·γᵢ is a polynomial in q (Chaiken, Hanusa and Zaslavsky).
Formulas were known for γ₀ to γ₃. This repository gives **γ₄ to γ₉ for every q**, for example

q!·γ₄ = 11(q)₃ + 729/8 (q)₄ + 21799/180 (q)₅ + 14017/288 (q)₆ + 1525/216 (q)₇ + 625/1944 (q)₈,

where (q)_m = q(q−1)⋯(q−m+1).
- **Periods in n:** γ₄ is constant, γ₅ and γ₆ have period 2, γ₇ and γ₈ have period 6, and γ₉ has period 60.
- **Nightriders:** the full γ₃ for every q.
- **Denominator:** the reduced denominator of Σ a_q(n) xⁿ contains Φ₂ with multiplicity exactly 2q − 4 (q ≥ 3),
  Φ₃ with 2q − 6 (q ≥ 4), Φ₄ and Φ₅ with 2q − 8 (q ≥ 5), and Φ₆, Φ₇ and Φ₈ with 2q − 10 (q ≥ 6), as Kotěšovec
  conjectured.

The paper is [`paper/gamma-paper.pdf`](paper/gamma-paper.pdf).

## The idea

By the exponential formula over connected flats of the attack arrangement, q!·a_q(n) is a sum over set partitions of
products of connected contributions C_k(n). A connected flat on k pieces has dimension at most k + 1, so C_k has
degree at most k + 1. Counting degrees then shows that γᵢ depends only on the top coefficients of C₁, …, C_{i+1}
(Theorem 3 of the paper). The eight-queens computation gave C₁ to C₈ exactly, so γ₀ to γ₇ follow for every q.

γ₈ and γ₉ need three more numbers: the leading coefficients of C₉ and C₁₀, which come from trees of attack lines
(Theorem 4), and the second coefficient of C₉, which comes from configurations with a single cycle (Theorem 5). These
numbers and the one-cycle formula were found by Gabriel Arellano
([q-queens-c9](https://github.com/gabrielareto/q-queens-c9)). They are recomputed here in `gamma9_check/`.

## Run it

The scripts below need only the Python 3 standard library (3.10 or later) and take about a minute in total. The programs in
`gamma9_check/` take a few minutes more; some need numpy, and one needs a C++ compiler and GMP.

```
python3 gamma_from_connected.py 7    # q!·gamma_i for i <= 7, every q  (outputs/gamma_q_all.txt)
python3 check_against_gf.py          # check against the exact generating functions, q = 2..8 (outputs/check_against_gf.log)
python3 nightriders_gamma.py         # nightrider gamma_1..gamma_3, with checks (outputs/nightriders_gamma.log)
python3 check_by_interpolation.py    # independent check, no shared pole code: q = 2..6 (outputs/check_by_interpolation.log)
python3 gamma_to_9.py                # gamma_0..gamma_9 for every q, with checks (gamma_to_9.json, outputs/gamma_to_9.log)
python3 exact_check.py               # exact proof of the values for q = 2..8 (outputs/exact_check.log)
python3 phi678_check.py              # exact input to the theorem on Phi_6, Phi_7, Phi_8 (outputs/phi678_check.log)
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
| `gamma_from_connected.py` | The reduction (Theorem 3), through γ₇. C₂ to C₅ are interpolated exactly on each residue class. C₆ to C₈ enter only through their top coefficients, taken from the exact principal parts. |
| `poles.py` | Exact principal parts at roots of unity of order 1, 2, 3 and 6, in ℚ(ω), ω = e^{2πi/3}. |
| `check_against_gf.py` | The check against the exact generating functions. |
| `check_by_interpolation.py` | A second check that does not use `poles.py`: for q = 2..6 it interpolates each exact generating function on every residue class mod its period and compares the top eight coefficients. |
| `gamma_to_9.py`, `gamma_to_9.json` | γ₀ to γ₉ and every c_{k,t} used. Takes c_{9,0}, c_{10,0} and c_{9,1} from `gamma9_check/cycle_exact.log`, and compares γ₀ to γ₉ with the generating functions for q = 2..8. |
| `exact_check.py` | The exact verification of Section 3, by integer polynomial division. It does not test the three extra numbers, which first matter at q = 9. |
| `phi678_check.py` | The exact computation behind the exponents of Φ₆, Φ₇ and Φ₈ (Theorem 6). |
| `gamma9_check/` | The three extra numbers, recomputed, and their checks. It has its own README. |
| `nightriders_gamma.py` | The nightrider γ₁ to γ₃, checked against Part V (Thms 7.2, 7.3) and the generating functions for q = 2, 3, 4. |
| `outputs/` | The output of the scripts in the top folder. |
| `paper/` | The paper (PDF, LaTeX, Markdown). `make_tables.py` writes its tables, and `make_figures.py` its figures, directly from the computation. Run `gamma_to_9.py` first. |
| `data/queens/engine_k1..k8` | C₁ to C₈ for queens: the per-key numerators of Σ C_k(n) zⁿ = z Σ ν(z)/Π(1 − z^m). Byte-identical copies of `results/engine_numerators/` in [Mind37/eight-queens](https://github.com/Mind37/eight-queens) (doi:10.5281/zenodo.24991427). |
| `data/queens/gf_q2..q8.txt` | The exact generating functions P/D for 2 to 8 queens (line 1 = P, line 2 = D). q ≤ 7 are copies of `results/lower_q/` in Mind37/eight-queens; q = 8 is from its `result_q8.json`. |
| `data/nightriders/` | C₁ to C₄ and the generating functions for 2 to 4 nightriders, from [Mind37/nightriders](https://github.com/Mind37/nightriders) (doi:10.5281/zenodo.25069434). |

## License and citation

Code: MIT License (see `LICENSE`). Data files: CC BY 4.0. The paper in `paper/` is © 2026 Bill Parker and Gabriel Arellano; it is
included so the archive is self-contained.

If you use this, please cite the paper and this archive (see `CITATION.cff`).

The software and the paper were developed with substantial assistance from two AI systems, Anthropic Claude Opus 5.6 and
OpenAI Astra 6.3. Gabriel Arellano's own derivations and programs, in
[q-queens-c9](https://github.com/gabrielareto/q-queens-c9), were developed with ChatGPT. The authors take responsibility for
the work.
