# The three inputs for γ₈ and γ₉

γ₈ and γ₉ need three numbers that the eight-queens data does not contain: c_{9,0}, c_{10,0} and c_{9,1}, the leading
coefficients of C₉ and C₁₀ and the second coefficient of C₉. They were first found by Gabriel Arellano
([q-queens-c9](https://github.com/gabrielareto/q-queens-c9), commit `2b21652`). The programs here recompute them and share
no code with that repository. Each script `X` has its output in `X.log`, except where noted.

| Script | What it does |
|---|---|
| `cycle_exact.cpp` | c_{k,0} for k ≤ 10 and c_{k,1} for k ≤ 9 from the integral formulas (4) and (7), in exact fractions. Needs GMP; the compile line is at the top of the file. About 2.5 minutes on 9 threads. `../gamma_to_9.py` reads `cycle_exact.log`. |
| `c9_leading.py 10 16` (`c10_leading.log`) | c_{k,0} for k ≤ 10 by a second program, with k ≤ 8 compared to the eight-queens data. |
| `c91_exact.py 110 8` | c_{k,1} for k ≤ 9 from finite boards n ≤ 110 modulo 8 primes (Section 8, check 6). It fits a recurrence, so it is a check and not a proof. |
| `cycle_check.py` | c_{k,1} from finite boards in floating point. |
| `residual_check.py`, `slope.py` | The tree and one-cycle formulas at k = 9 against exact counts of nine queens for n ≤ 15 (check 5). Numerical evidence, not a proof. |
| `count9.c` | The nine-queen counts used by `residual_check.py`. |
| `assemble_check.py [clone]` | Rebuilds the γ₈ and γ₉ tables from the generating functions and compares them with `../gamma_to_9.json` and with Arellano's tables (check 7). Needs a clone of the repository above. |
| `index_check.py` | Random test of the bound on the minors in Lemma 8. |

`c91_exact.py`, `cycle_check.py`, `residual_check.py`, `slope.py` and `assemble_check.py` need numpy.
