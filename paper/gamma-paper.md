---
title: "The top eight coefficients of the $q$-queens counting quasipolynomial, for every $q$"
author: '`Bill Parker\\[2pt]\small Mind37`{=latex}'
date: "December 10, 2026"
documentclass: article
classoption: [11pt]
geometry: margin=1in
numbersections: true
colorlinks: true
linkcolor: blue
urlcolor: blue
header-includes: |
  \usepackage{amsmath,amssymb,amsthm}
  \usepackage{booktabs,longtable}
  \newtheorem{theorem}{Theorem}
  \newtheorem{lemma}{Lemma}
  \newtheorem{corollary}{Corollary}
  \theoremstyle{remark}
  \newtheorem{remark}{Remark}
abstract: |
  Let $a_q(n)$ be the number of ways to place $q$ mutually nonattacking queens on an $n \times n$ board. For fixed
  $q$ it is a quasipolynomial in $n$ of degree $2q$, $a_q(n) = \sum_i \gamma_i(q; n)\, n^{2q-i}$, and Chaiken,
  Hanusa and Zaslavsky showed that $q!\,\gamma_i$ is a polynomial in $q$. Explicit formulas were known for
  $\gamma_0, \dots, \gamma_3$. We observe that, by the exponential formula over connected flats of the attack
  arrangement, $\gamma_i$ depends only on the top coefficients of the connected contributions $C_1, \dots, C_{i+1}$
  for at most $i+1$ pieces. Using the exact connected contributions computed for eight queens, we obtain
  $\gamma_4, \gamma_5, \gamma_6, \gamma_7$ explicitly, for every $q$. $\gamma_4$ is constant in $n$; $\gamma_5$ and
  $\gamma_6$ have period 2; $\gamma_7$ has period 6. For example,
  $$q!\,\gamma_4 = 11(q)_3 + \tfrac{729}{8}(q)_4 + \tfrac{21799}{180}(q)_5 + \tfrac{14017}{288}(q)_6
  + \tfrac{1525}{216}(q)_7 + \tfrac{625}{1944}(q)_8 .$$
  The formulas reproduce every corresponding coefficient of the exact generating functions for $2 \le q \le 8$,
  including those for $q \le 6$ that come from independent sources. The periodic part of $\gamma_5$ has the opposite
  sign to the one stated in Part III of the series, and agrees with the series' own formulas for three and four
  queens. The same argument gives the full coefficient $\gamma_3$ for nightriders.

  \medskip

  \noindent\textbf{Keywords:} nonattacking queens, quasipolynomial, exponential formula, intersection lattice,
  Ehrhart theory, nightrider.

  \noindent\textbf{MSC 2020:} 05A15 (primary); 05B35, 52B20 (secondary).
---

# Introduction

The eight queens puzzle asks for a way to place eight queens on a chessboard so that no two attack each other, that
is, no two share a row, a column or a diagonal. Max Bezzel posed it in 1848; Franz Nauck published all 92 solutions
in 1850 and asked the same question for $n$ queens on an $n \times n$ board [13]. That question is still open in an
important sense: the number of solutions is known exactly only for $n \le 29$ (OEIS A000170 [11]), and its rate of
growth was determined only in 2021 [14].

A second line of work fixes the number of queens and lets the board grow. Let $a_q(n)$ be the number of ways to
place $q$ queens on an $n \times n$ board so that no two attack each other. Lucas found $a_2(n)$ in 1891 and Landau
$a_3(n)$ in 1896. Formulas for four, five and six queens were found by computer, by Kotěšovec and Karavaev, between
1992 and 2010 [8], and the cases $q = 7$ and $q = 8$ were settled recently [12, 9]. Each of these formulas is a
separate and rapidly growing object: the one for eight queens has a recurrence of order 477 and a period of
232,792,560.

This paper asks instead what can be said for every $q$ at once about large boards. Most sets of $q$ squares contain
no attacking pair, so $a_q(n)$ is close to $\binom{n^2}{q} \approx n^{2q}/q!$, and the corrections come from the
placements in which a few queens attack. There are $n(n-1)(5n-1)/3 \approx \tfrac53 n^3$ attacking pairs of
squares, and each extends to about $n^{2q-4}/(q-2)!$ placements of $q$ queens, which gives the second term
$-\tfrac53\, n^{2q-1}/(q-2)!$. Each further term accounts for finer interactions: two attacking pairs, three queens
on one line, and so on. The question is how far this expansion can be carried for general $q$.

For each fixed $q$, Chaiken, Hanusa and Zaslavsky [3] showed, using the inside-out polytopes of Beck
and Zaslavsky [1], that $a_q(n)$ is a quasipolynomial in $n$ of degree $2q$:
$$a_q(n) = \gamma_0(q; n)\, n^{2q} + \gamma_1(q; n)\, n^{2q-1} + \cdots + \gamma_{2q}(q; n),$$
with each $\gamma_i$ periodic in $n$. They also proved that, in each residue class of $n$, $q!\,\gamma_i$ is a
polynomial in $q$ of degree $2i$ [4, Thm 5.1]. Bogart and Woods [2] recently placed this in a general framework of
*two-level polynomials* and named the computation of these leading coefficients, as functions of $q$, as the natural
next problem.

Explicit formulas are known for the first four coefficients. Kotěšovec [8] conjectured $\gamma_1$ and $\gamma_2$
from his formulas for small $q$; Chaiken, Hanusa and Zaslavsky proved them and found $\gamma_3$ [5, Thm 3.1]
(see also [6, Cor 5.1]):
$$\gamma_0 = \frac{1}{q!}, \quad \gamma_1 = -\frac{5/3}{(q-2)!}, \quad
\gamma_2 = \frac{\tfrac{25}{9}(q-2)_2 + \tfrac{61}{6}(q-2) + 3}{2!\,(q-2)!},$$
$$\gamma_3 = -\frac{\tfrac{125}{27}(q-2)_4 + \tfrac{305}{6}(q-2)_3 + \tfrac{681}{5}(q-2)_2 + 73(q-2) + 2}{3!\,(q-2)!}.$$
They also proved that $\gamma_4$ is constant in $n$ and that $\gamma_5$ has period 2, and gave the periodic part of
$\gamma_5$; the constant parts of $\gamma_4$ and $\gamma_5$ were left open [5, Section 5].

**Results.** Theorem \ref{thm:reduction} below expresses $\gamma_i$ for every $q$ through the connected contributions $C_k$ of the
exponential formula with $k \le i+1$, and only through their top coefficients. The eight-queens computation [9]
produced $C_1, \dots, C_8$ exactly, so we obtain $\gamma_0, \dots, \gamma_7$ for every $q$
(Tables \ref{tab:q14} and \ref{tab:q57}). In particular:

\begin{theorem}\label{thm:gamma4}
For every $q \ge 1$ and $n \ge 1$,
$$q!\,\gamma_4(q) = 11(q)_3 + \tfrac{729}{8}(q)_4 + \tfrac{21799}{180}(q)_5 + \tfrac{14017}{288}(q)_6
+ \tfrac{1525}{216}(q)_7 + \tfrac{625}{1944}(q)_8 ,$$
\begin{align*}
q!\,\gamma_5(q; n) = {}& -\Bigl(\tfrac{43}{12} - \tfrac{(-1)^n}{4}\Bigr)(q)_3 - \tfrac{4679}{27}(q)_4
- \tfrac{741133}{1080}(q)_5 - \tfrac{38717}{54}(q)_6 \\
& - \tfrac{51773}{180}(q)_7 - \tfrac{14615}{288}(q)_8 - \tfrac{7625}{1944}(q)_9 - \tfrac{625}{5832}(q)_{10},
\end{align*}
where $(q)_m = q(q-1)\cdots(q-m+1)$. $\gamma_6$ has period 2 and $\gamma_7$ has period 6, with the coefficients in
Table \ref{tab:q57}.
\end{theorem}

The periodic part of $\gamma_5$ is $+(-1)^n/(4\,(q-3)!)$. Part III states it as $-(-1)^n/(4\,(q-3)!)$
[5, Thm 3.1(III)], but the explicit formulas for three and four queens in the same series [6, eq. (5.1)], which
contain $+(-1)^n\, n/4$ and $+(-1)^n\, n^3/4$, have our sign (Section 5).

For nightriders the same method, with the connected contributions from [10], gives the full $\gamma_3$, whose
periodic part was found in [6, Thm 7.3] (Table \ref{tab:n13}).

# The reduction to connected contributions

Label the pieces $1, \dots, q$ and give piece $i$ the position $p_i \in \mathbb{Z}^2$. A rider has finitely many
nonzero linear *attack forms* $\ell : \mathbb{Z}^2 \to \mathbb{Z}$; for the queen they are $x$, $y$, $x - y$,
$x + y$. Pieces $i$ and $j$ attack along $\ell$ when $\ell(p_i) = \ell(p_j)$, and the attack arrangement in
$\mathbb{R}^{2q}$ consists of the hyperplanes $H^\ell_{ij} = \{\ell(p_i) = \ell(p_j)\}$. Let $N_q(n) = q!\,a_q(n)$ be
the number of points of $\{1, \dots, n\}^{2q}$ on none of them (two pieces on one square lie on every hyperplane of
their pair, so they are excluded automatically). By inclusion--exclusion over the intersection lattice [1, 3],
$$N_q(n) = \sum_F \mu(\hat 0, F)\, L_F(n), \qquad L_F(n) = \#\bigl(F \cap \{1, \dots, n\}^{2q}\bigr).$$

For a flat $F$ on pieces $[k]$, let $G_F$ be the graph on $[k]$ with an edge $ij$ whenever $F \subseteq H^\ell_{ij}$
for some $\ell$; $F$ is *connected* if $G_F$ is. Put
$$C_k(n) = \sum_{F \text{ connected on } [k]} \mu(\hat 0, F)\, L_F(n), \qquad\text{so } C_1(n) = n^2 .$$
Both $\mu$ and $L_F$ are multiplicative over the connected components of a flat, which gives the exponential formula
[9, Section 5]: for every $n \ge 1$,
$$N_q(n) = \sum_{\pi} \prod_{B \in \pi} C_{|B|}(n), \tag{1}$$
the sum over all set partitions $\pi$ of $[q]$.

\begin{lemma}\label{lem:dim}
A connected flat on $k$ pieces has dimension at most $k + 1$.
\end{lemma}

\begin{proof}
Take a spanning tree $T$ of $G_F$ and, for each edge $e = ij$, a form $\ell_e$ with $F \subseteq H^{\ell_e}_{ij}$.
The $k - 1$ linear forms $f_e(p) = \ell_e(p_i) - \ell_e(p_j)$ are independent: if $v$ is a leaf of $T$ with edge $e$,
then $f_e$ is the only one involving the coordinates of $p_v$, which it does through $\ell_e \ne 0$, so a linear
relation has zero coefficient on $f_e$; remove $v$ and repeat. Hence $\dim F \le 2k - (k-1)$.
\end{proof}

\begin{lemma}\label{lem:quasi}
$C_k(n)$ is a quasipolynomial in $n \ge 1$ of degree at most $k + 1$.
\end{lemma}

\begin{proof}
Every attack form is a difference, so $F$ is invariant under translating all pieces by the same vector, and
$L_F(n) = E_Q(n - 1)$, where $E_Q$ is the Ehrhart function of the rational polytope $Q = F \cap [0, 1]^{2k}$. $Q$
contains a neighbourhood of $(\tfrac12, \dots, \tfrac12)$ in $F$, so $\dim Q = \dim F \le k + 1$, and $E_Q(t)$ is a
quasipolynomial of that degree for $t \ge 0$.
\end{proof}

Write $C_k(n) = \sum_{t=0}^{k+1} c_{k,t}(n)\, n^{k+1-t}$ with periodic $c_{k,t}$; for $n \ge 1$ this
representation is unique. In particular $c_{1,0} = 1$ and $c_{1,t} = 0$ for $t > 0$.

\begin{theorem}\label{thm:reduction}
For $q \ge 1$, $i \ge 0$ and $n \ge 1$,
$$q!\,\gamma_i(q; n) = \sum_{\lambda} \frac{(q)_{|\lambda|}}{\prod_j k_j!\, \prod_s m_\lambda(s)!}
\sum_{t_1 + \cdots + t_r = i - \sum_j (k_j - 1)} \ \prod_{j=1}^{r} c_{k_j, t_j}(n),$$
where $\lambda = \{k_1, \dots, k_r\}$ runs over the multisets of integers $k_j \ge 2$ with
$\sum_j (k_j - 1) \le i$, $|\lambda| = \sum_j k_j$, and $m_\lambda(s)$ is the multiplicity of $s$ in $\lambda$.
Consequently $q!\,\gamma_i = \sum_{m=2}^{2i} \theta_{i,m}(n)\,(q)_m$, where $\theta_{i,m}$ depends only on the top
$i - k + 2$ coefficients of $C_k$ for $2 \le k \le i + 1$, and the period of $\gamma_i$ in $n$ divides the least
common multiple of the periods of those coefficients.
\end{theorem}

\begin{proof}
Group the partitions in (1) by the multiset $\lambda$ of the sizes of their non-singleton blocks, and let
$m = |\lambda|$. There are $\binom{q}{m}\, m!/(\prod_j k_j! \prod_s m_\lambda(s)!)$ such partitions: choose the $m$
pieces in non-singleton blocks, then split them into blocks of the given sizes. Each contributes
$C_1(n)^{q-m} \prod_j C_{k_j}(n) = n^{2q - 2m} \prod_j C_{k_j}(n)$. By Lemma \ref{lem:quasi} the product
$\prod_j C_{k_j}$ has degree at most $\sum_j (k_j + 1) = m + r$, so its coefficient of $n^{2m - i}$, which is what
the group contributes to $n^{2q-i}$, is $\sum_{t_1 + \cdots + t_r = \tau} \prod_j c_{k_j,t_j}$ with
$\tau = i - \sum_j (k_j - 1)$, and it vanishes when $\tau < 0$. Then each $k_j \le i + 1$, and $m \le 2i$ because
$k_j \le 2(k_j - 1)$. Divide by $q!$ and use the uniqueness of the quasipolynomial coefficients.
\end{proof}

\begin{remark}
Theorem \ref{thm:reduction} gives the form of [4, Thm 5.1], in which $\theta_{i,m}$ is a sum over subspaces of the
intersection lattice of codimension at most $i$. Grouping those subspaces into connected components replaces the
classification of subspace types by the counting functions $C_k$ of at most $i + 1$ pieces, which can be computed
once and for all. The top term $\theta_{i,2i}$ comes from $\lambda = \{2, \dots, 2\}$ alone and equals
$c_{2,0}^{\,i}/(2^i\, i!)$; for queens $c_{2,0} = -10/3$, giving $(-5/3)^i/i!$, in agreement with [4, Thm 5.1].
\end{remark}

The proof uses only that the attack forms are nonzero linear forms applied to differences, so Theorem
\ref{thm:reduction} holds for every rider.

# Computing the top coefficients of $C_k$

The eight-queens computation [9] gives each $C_k$, $k \le 8$, as an exact rational function,
$$\sum_{n \ge 0} C_k(n)\, z^n = z \sum_{\kappa} \frac{\nu_\kappa(z)}{\prod_{m \in \kappa} (1 - z^m)},$$
a sum over *keys* $\kappa$, multisets of vertex denominators, with integer numerators $\nu_\kappa$. Its poles are at
roots of unity of order dividing some $m$, so the period of $C_k$ divides $L_k$, the least common multiple of the
$m$ that occur, and a pole at a root of order $o$ has order at most $\#\{m \in \kappa : o \mid m\}$.

**$C_2, \dots, C_5$.** Here $L_k = 1, 2, 6, 60$. On each residue class modulo $L_k$, $C_k$ is a polynomial of degree
at most $k + 1$ (Lemma \ref{lem:quasi}), determined by $k + 2$ of its values, which we interpolate exactly from the
power series. As a consistency check, the interpolants reproduce every other value up to $n \approx 10 L_k$.

**$C_6, C_7, C_8$.** Their periods are $840$, $360{,}360$ and $232{,}792{,}560$, but only the top coefficients are
needed: $c_{k,t}$ with $t \le i - k + 1$, the coefficients of $n^d$ for $d \ge 2k - i$. A pole of order $e$
contributes $\sum_{s \le e} c_s \binom{n+s-1}{s-1}\zeta^{-n}$, of degree at most $e - 1$, so these coefficients come
only from poles of order at least $2k - i + 1$. For $i = 7$ such poles occur only at roots of unity of order 1, 2 or 3
(checked key by key). We expand each key at those roots exactly, in $\mathbb{Q}(\omega)$ with
$\omega = e^{2\pi i/3}$, and sum the principal parts. Where both methods apply ($C_4$, $C_5$, and $C_6$ interpolated
modulo 840) they agree.

The whole computation of $\gamma_0, \dots, \gamma_7$ takes about ten seconds.

# The coefficients

Tables \ref{tab:q14} and \ref{tab:q57} list $\theta_{i,m}(n)$ for queens, and Table \ref{tab:n13} for nightriders.
Each has period dividing 6 and is written as $a + b(-1)^n + c\,[3 \mid n] + d\,(-1)^n [3 \mid n]$.

<<TABLES>>

For queens, $\gamma_6$ depends on $n$ only through $\theta_{6,3}$, $\theta_{6,4}$, $\theta_{6,5}$, and $\gamma_7$
through $\theta_{7,4}, \dots, \theta_{7,7}$. The period-3 part of $\gamma_7$ comes from the cube roots of unity, the
poles of order $2q - 6$ that Kotěšovec's denominators predict [8]. For nightriders,
$$q!\,\gamma_3 = -\Bigl(\tfrac{11}{12} - \tfrac{(-1)^n}{4}\Bigr)(q)_2 - \tfrac{397}{75}(q)_3
- \tfrac{1686697}{432000}(q)_4 - \tfrac{1871}{1728}(q)_5 - \tfrac{125}{1296}(q)_6 .$$

# Checks

1. **Known coefficients.** For queens, the derived $\gamma_1, \gamma_2, \gamma_3$ equal the formulas of
   [5, Thm 3.1] quoted above, and $\gamma_2$ equals Kotěšovec's
   $(25q + 4)(2q - 3)/(36\,(q-2)!)$ [8, p. 682]. For nightriders, the top terms $\theta_{i,2i} = (-5/6)^i/i!$ agree
   with [6, Thm 7.2], $\gamma_2$ agrees with [6, Thm 7.3] for $q \le 12$, and the periodic part of $\gamma_3$,
   $(-1)^n/(4\,(q-2)!)$, agrees with the value $(-1)^n (3k/8)/(3!\,(q-2)!)$, $k = 4$, of [6, Thm 7.3].
2. **Exact generating functions.** For each $q = 2, \dots, 8$ we expanded the exact generating function $P_q/D_q$
   of $a_q$ at its poles of order at least $2q - 6$, which lie at roots of unity of order 1, 2, 3 or 6, and read
   off $\gamma_0, \dots, \gamma_7$ in every residue class of $n$ modulo 6. All agree with Theorem \ref{thm:reduction}
   and the tables. For $q \le 6$ these generating functions do not come from our computation: they are due to Lucas
   ($q = 2$), Landau ($q = 3$), Kotěšovec ($q = 4, 5$) and Karavaev ($q = 6$) [8, 11], whose formulas for
   $q = 4, 5, 6$ are confirmed by [9]. For $q = 7$ the generating function is from [12], found by a different
   method; for $q = 8$ it is from [9]. For nightriders the same check passes for $q = 2, 3, 4$ against [10].
3. **The sign in $\gamma_5$.** The explicit three- and four-queen formulas [6, eq. (5.1)] contain
   $+(-1)^n\,n/4$ and $+(-1)^n\,n^3/4$, the terms in $n^{2q-5}$. These are $(-1)^n/(4\,(q-3)!)$ at $q = 3, 4$, our
   sign. The OEIS formulas for $q = 4$ and $q = 5$ (A061994, A108792) give $+1/4$ and $+1/8$ as well. The minus sign
   in [5, Thm 3.1(III)] and in its Lemma 3.4 appears to be a misprint.

# Remarks

$\gamma_8$ would require the top coefficient of $C_9$, that is, part of a nine-queen computation. In Part III the
authors note that their subspace method could complete $\gamma_5$ and $\gamma_6$, and $\gamma_3$ for nightriders,
given the relevant volumes [5, Section 5]; Theorem \ref{thm:reduction} carries this out, through $\gamma_7$, because the connected
contributions bundle together all subspaces with the same components. The same computation for five
nightriders would give the nightrider $\gamma_4$, whose periodic part is in [6, Thm 7.3].

# Code and data availability

The programs and their output are on GitHub at <https://github.com/Mind37/q-queens-coefficients> and archived at
Zenodo, doi:[10.5281/zenodo.25072431](https://doi.org/10.5281/zenodo.25072431) (all versions). They comprise the derivation of Theorem \ref{thm:reduction}, the exact principal parts, the checks of
Section 5 and the script that generates Tables \ref{tab:q14}--\ref{tab:n13}; together they run in under a minute.
The repository also holds copies of the inputs: the connected contributions $C_1, \dots, C_8$ for queens from the
eight-queens archive [9], $C_1, \dots, C_4$ for nightriders from [10], and the exact generating functions used in
Section 5. The code is released under the MIT license and the data under CC BY 4.0.

# Acknowledgments {.unnumbered}

The theory is that of Seth Chaiken, Christopher Hanusa and Thomas Zaslavsky, and the formulas for small $q$ that made
the checks possible are Václav Kotěšovec's and Artem Karavaev's. The software, computations and drafting of this paper
were carried out with some assistance from Anthropic Claude Opus 5.5. The author reviewed the work and takes full
responsibility for it.

# References {.unnumbered}

[1] M. Beck and T. Zaslavsky, Inside-out polytopes, *Adv. Math.* 205 (2006), 134--162.

[2] T. Bogart and K. Woods, Counting with two-level polynomials, *Electron. J. Combin.*, to appear (2026);
arXiv:2507.05473.

[3] S. Chaiken, C. R. H. Hanusa and T. Zaslavsky, A $q$-queens problem. I. General theory, *Electron. J. Combin.*
21 (2014), no. 3, #P3.33.

[4] S. Chaiken, C. R. H. Hanusa and T. Zaslavsky, A $q$-queens problem. II. The square board, *J. Algebraic Combin.*
41 (2015), 619--642.

[5] S. Chaiken, C. R. H. Hanusa and T. Zaslavsky, A $q$-queens problem. III. Nonattacking partial queens,
*Australas. J. Combin.* 74 (2019), 305--331.

[6] S. Chaiken, C. R. H. Hanusa and T. Zaslavsky, A $q$-queens problem. V. Some of our favorite pieces: queens,
bishops, rooks, and nightriders, *J. Korean Math. Soc.* 57 (2020), 1407--1433.

[7] M. Köppe and S. Verdoolaege, Computing parametric rational generating functions with a primal Barvinok
algorithm, *Electron. J. Combin.* 15 (2008), #R16.

[8] V. Kotěšovec, *Non-attacking chess pieces (chess and mathematics)*, 6th ed., self-published, 2013.

[9] B. Parker, Eight nonattacking queens on an $n \times n$ board: the exact generating function and a minimal
recurrence of order 477, Zenodo, 2026, doi:10.5281/zenodo.24991427.

[10] B. Parker, Three and four nonattacking nightriders on an $n \times n$ board: exact generating functions,
Zenodo, 2026, doi:10.5281/zenodo.25069434.

[11] The On-Line Encyclopedia of Integer Sequences, A000170, A036464, A047659, A061994, A108792, A176186,
<https://oeis.org>.

[12] B. Parker, Seven nonattacking queens on an $n \times n$ board: the exact generating function and a minimal
recurrence of order 197, Zenodo, 2026, doi:10.5281/zenodo.24911089.

[13] J. Bell and B. Stevens, A survey of known results and research areas for $n$-queens, *Discrete Math.* 309(1)
(2009), 1--31.

[14] M. Simkin, The number of $n$-queens configurations, *Adv. Math.* 427 (2023), 109127. arXiv:2107.13460.
