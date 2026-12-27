---
title: "The top ten coefficients of the $q$-queens counting quasipolynomial, for every $q$"
author: '`Bill Parker\\[2pt]\small Mind37 LLC \and Gabriel Arellano\\[2pt]\small Oikobit LLC`{=latex}'
date: "December 27, 2026"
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
  \usepackage{needspace}
  \usepackage{tikz}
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
  for at most $i+1$ pieces. The exact connected contributions computed for eight queens give
  $\gamma_4, \dots, \gamma_7$ explicitly, for every $q$. For $\gamma_8$ and $\gamma_9$ we also need the leading
  coefficients of $C_9$ and $C_{10}$, which come from trees of attack lines, and the second coefficient of $C_9$, which
  comes from configurations with a single cycle. We prove formulas for these two coefficients that hold for every $C_k$,
  and evaluate them exactly. $\gamma_4$ is
  constant in $n$, and $\gamma_5, \dots, \gamma_9$ have minimal periods 2, 2, 6, 6 and 60 for all large enough $q$.
  For example,
  $$q!\,\gamma_4 = 11(q)_3 + \tfrac{729}{8}(q)_4 + \tfrac{21799}{180}(q)_5 + \tfrac{14017}{288}(q)_6
  + \tfrac{1525}{216}(q)_7 + \tfrac{625}{1944}(q)_8 .$$
  The formulas reproduce every corresponding coefficient of the exact generating functions for $2 \le q \le 8$,
  including those for $q \le 6$ that come from independent sources. The periodic part of $\gamma_5$ has the opposite
  sign to the one stated in Part III of the series, and agrees with the series' own formulas for three and four
  queens. As a consequence, the reduced denominator of $\sum_n a_q(n)\,x^n$ contains the cyclotomic factor $\Phi_3$
  with multiplicity exactly $2q - 6$ for every $q \ge 4$, and $\Phi_4$ and $\Phi_5$ with multiplicity exactly
  $2q - 8$ for every $q \ge 5$. With a bound on the periods of the top four coefficients of every $C_k$ we also obtain
  $\Phi_6$, $\Phi_7$ and $\Phi_8$, with multiplicity exactly $2q - 10$ for every $q \ge 6$. All of these are the
  exponents that Kotěšovec conjectured. The same reduction gives the full coefficient $\gamma_3$ for
  nightriders.

  \medskip

  \noindent\textbf{Keywords:} nonattacking queens, quasipolynomial, exponential formula, intersection lattice,
  Ehrhart theory, nightrider.

  \noindent\textbf{MSC 2020:} 05A15 (primary); 05B35, 52B20 (secondary).
---

# Introduction

The eight queens puzzle asks for a way to place eight queens on a chessboard so that no two attack each other, that
is, no two share a row, a column or a diagonal. Max Bezzel posed it in 1848; Franz Nauck published all 92 solutions
in 1850 and asked the same question for $n$ queens on an $n \times n$ board [13]. That question is still open in an
important sense: the number of solutions is known exactly only for $n \le 30$ (OEIS A000170 [11]), and its rate of
growth was determined only in 2021 [14].

A second line of work fixes the number of queens and lets the board grow. Let $a_q(n)$ be the number of ways to
place $q$ queens on an $n \times n$ board so that no two attack each other. Lucas found $a_2(n)$ in 1891 and Landau
$a_3(n)$ in 1896. Formulas for four, five and six queens were found by computer, by Kotěšovec and Karavaev, between
1992 and 2010 [8], and the cases $q = 7$ and $q = 8$ were settled recently [12, 9]. Each of these formulas is a
separate and rapidly growing object: the one for eight queens has a recurrence of order 477 and a period of
232,792,560.

This paper asks instead what can be said for every $q$ at once about large boards. For fixed $q$, as
$n \to \infty$, most sets of $q$ squares contain no attacking pair, so $a_q(n)$ is close to $\binom{n^2}{q} \approx n^{2q}/q!$, and the corrections come from the
placements in which a few queens attack. There are $n(n-1)(5n-1)/3 \approx \tfrac53 n^3$ attacking pairs of
squares, and each extends to about $n^{2q-4}/(q-2)!$ placements of $q$ queens, which gives the second term
$-\tfrac53\, n^{2q-1}/(q-2)!$. Each further term accounts for finer interactions: two attacking pairs, three queens
on one line, and so on. The question is how far this expansion can be carried for general $q$. The answers below
are exact formulas for the leading coefficients, valid for every fixed $q$. They do not give the complete counting
quasipolynomial for arbitrary $q$, nor a uniform approximation when $q$ grows with $n$; in particular they say nothing
about the classical case $q = n$.

The idea is to count by inclusion and exclusion, and to sort the terms by the groups of queens that are linked by attacks
(Figure \ref{fig:groups}). A group of $k$ queens contributes a signed function $C_k(n)$ of the board size that does not depend on
$q$, and the queens outside all groups are free. A group of $k$ queens has at most $k + 1$ degrees of freedom, against $2k$ for free queens. So a
large group affects only later terms of the expansion, and the first terms, for every $q$, need only small groups.

\begin{figure}[t]
\centering
\input{figure_groups.tex}
\caption{Eight squares chosen on a board, with lines for the attacks. They fall into a group of three, a group of two and
three single queens. Summing over all ways to split the $q$ queens into such groups gives the number of nonattacking placements.
$C_k(n)$ collects the signed terms of all linked groups of $k$ queens, and a single queen contributes $C_1(n) = n^2$.}
\label{fig:groups}
\end{figure}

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
$\gamma_5$; the constant parts of $\gamma_4$ and $\gamma_5$ were left open [5, Section 5]. For two simpler pieces, the bishop and the
anassa, Santos [17] gives explicit expressions for all coefficients.

**Results.** Theorem \ref{thm:reduction} below expresses $\gamma_i$ for every $q$ through the connected contributions $C_k$ of the
exponential formula with $k \le i+1$, and only through their top coefficients. The eight-queens computation [9]
produced $C_1, \dots, C_8$ exactly, which gives $\gamma_0, \dots, \gamma_7$ for every $q$
(Tables \ref{tab:q14} and \ref{tab:q57}). For $\gamma_8$ and $\gamma_9$ three more numbers are needed: the leading
coefficients of $C_9$ and $C_{10}$ and the second coefficient of $C_9$. Sections 4 and 5 find them without a nine-queen
computation, and Table \ref{tab:q89} gives the result. In particular:

\begin{theorem}\label{thm:gamma4}
For every $q \ge 1$ and $n \ge 1$ (with $\gamma_i = 0$ for $i > 2q$),
$$q!\,\gamma_4(q) = 11(q)_3 + \tfrac{729}{8}(q)_4 + \tfrac{21799}{180}(q)_5 + \tfrac{14017}{288}(q)_6
+ \tfrac{1525}{216}(q)_7 + \tfrac{625}{1944}(q)_8 ,$$
\begin{align*}
q!\,\gamma_5(q; n) = {}& -\Bigl(\tfrac{43}{12} - \tfrac{(-1)^n}{4}\Bigr)(q)_3 - \tfrac{4679}{27}(q)_4
- \tfrac{741133}{1080}(q)_5 - \tfrac{38717}{54}(q)_6 \\
& - \tfrac{51773}{180}(q)_7 - \tfrac{14615}{288}(q)_8 - \tfrac{7625}{1944}(q)_9 - \tfrac{625}{5832}(q)_{10},
\end{align*}
where $(q)_m = q(q-1)\cdots(q-m+1)$. $\gamma_6$ and $\gamma_7$ are given in Table \ref{tab:q57}. For $q \ge 3$,
$\gamma_5$ and $\gamma_6$ have minimal period 2 (for $q \le 2$ they vanish), and for $q \ge 4$, $\gamma_7$ has
minimal period 6 (for $q \le 3$ it vanishes).
\end{theorem}

\begin{theorem}\label{thm:gamma89}
For every $q \ge 1$ and $n \ge 1$, $\gamma_8$ and $\gamma_9$ are given by Table \ref{tab:q89}. For $q \ge 4$,
$\gamma_8$ has minimal period 6 (for $q \le 3$ it vanishes), and for $q \ge 5$, $\gamma_9$ has minimal period 60 (for
$q \le 4$ it vanishes).
\end{theorem}

The first two coefficients of $C_k$ can be found for every $k$ because they come from simple shapes
(Figure \ref{fig:shapes}). If the attack lines link the $k$ queens in a tree, each further queen can slide along one line, and
the group has $k + 1$ degrees of freedom. A cycle takes one of them away. Trees therefore give the leading coefficient, and
configurations with a single cycle the second one.

\begin{figure}[t]
\centering
\input{figure_shapes.tex}
\caption{The shapes behind the top two coefficients of $C_k(n)$. (a) Lines that link the queens in a tree. Queens 1, 2 and 3
share one row, which counts as a single link and not as a cycle. (b) A cycle: queens 1, 2 and 3 are linked by a row, a column
and a diagonal. (c) Queens 1 and 2 share a row and a column (dashed), which forces them onto the same square. This is a cycle through
two pieces, and it counts with an extra factor $\frac12$ (Lemma \ref{lem:cycle}).}
\label{fig:shapes}
\end{figure}

The first version of this paper, by the first author, stopped at $\gamma_7$ and noted that $\gamma_8$ needs the leading
coefficient of $C_9$. The second author then found that number, and went on to the formula for the second coefficient of $C_k$
(Theorem \ref{thm:cycle}), the two further numbers and $\gamma_9$ [16]. The present version proves the formulas,
recomputes the numbers and both tables with separate programs, and adds the results on the denominator below.

The periodic parts determine exponents in the reduced denominator $D_q$ of $\sum_n a_q(n)\,x^n$, for which Kotěšovec
conjectured a formula. Theorem \ref{thm:denominator} confirms his exponents of $\Phi_2, \dots, \Phi_8$ for every $q$. The
last three need no further coefficient in full, only a bound on the period of the top coefficients of every $C_k$
(Lemma \ref{lem:low}). Figure \ref{fig:factors} shows the pattern.

\begin{figure}[t]
\centering
\input{figure_factors.tex}
\caption{Where each cyclotomic factor first appears. A row is shaded from the first $\gamma_i$ whose dependence on $n$ involves
roots of unity of that order; this $i$ fixes the exponent of the factor in $D_q$ as $2q + 1 - i$. The number in the first
shaded cell is the size $k$ of the groups of queens that cause it. The coefficients left of the dashed line are given in full in
this paper. The last row is found without computing $\gamma_{10}$ and $\gamma_{11}$.}
\label{fig:factors}
\end{figure}

The periodic part of $\gamma_5$ is $+(-1)^n/(4\,(q-3)!)$. Part III states it as $-(-1)^n/(4\,(q-3)!)$
[5, Thm 3.1(III)], but the explicit formulas for three and four queens in the same series [6, eq. (5.1)], which
contain $+(-1)^n\, n/4$ and $+(-1)^n\, n^3/4$, have our sign (Section 8).

For nightriders, which attack along lines of slope $\pm 2$ and $\pm 1/2$, the same method, with the connected
contributions from [10], gives the full $\gamma_3$, whose periodic part was found in [6, Thm 7.3]
(Table \ref{tab:n13}).

# The reduction to connected contributions

Label the pieces $1, \dots, q$ and give piece $i$ the position $p_i \in \mathbb{Z}^2$. A rider has finitely many
nonzero linear *attack forms* $\ell : \mathbb{Z}^2 \to \mathbb{Z}$. For the queen they are $x$, $y$, $x - y$,
$x + y$; for the nightrider, which moves any number of knight's steps in one direction, they are $2x - y$, $2x + y$,
$x - 2y$, $x + 2y$, constant along the moves $(1, 2)$, $(1, -2)$, $(2, 1)$, $(2, -1)$. Pieces $i$ and $j$ attack along $\ell$ when $\ell(p_i) = \ell(p_j)$, and the attack arrangement in
$\mathbb{R}^{2q}$ consists of the hyperplanes $H^\ell_{ij} = \{\ell(p_i) = \ell(p_j)\}$. Let $N_q(n) = q!\,a_q(n)$ be
the number of points of $\{1, \dots, n\}^{2q}$ on none of them (two pieces on one square lie on every hyperplane of
their pair, so they are excluded automatically). By inclusion--exclusion over the intersection lattice [1, 3],
$$N_q(n) = \sum_F \mu(\hat 0, F)\, L_F(n), \qquad L_F(n) = \#\bigl(F \cap \{1, \dots, n\}^{2q}\bigr).$$

For a flat $F$ on pieces $[k]$, let $G_F$ be the graph on $[k]$ with an edge $ij$ whenever $F \subseteq H^\ell_{ij}$
for some $\ell$; $F$ is *connected* if $G_F$ is. Put
$$C_k(n) = \sum_{F \text{ connected on } [k]} \mu(\hat 0, F)\, L_F(n), \qquad\text{so } C_1(n) = n^2 .$$
Here $F$ runs over the connected flats of the arrangement for $k$ pieces, in $\mathbb{R}^{2k}$. $C_k$ is a signed
inclusion--exclusion contribution, not a count of configurations; for queens,
$C_2(n) = -\tfrac{10}{3}n^3 + 3n^2 - \tfrac23 n$.

Every flat factors along its components. Let the components of $G_F$ have piece sets $B_1, \dots, B_s$. Each
equation of $F$ involves the coordinates of two pieces of the same component, so $F = F_1 \times \cdots \times F_s$,
where $F_j$ is a connected flat in the coordinates of the pieces of $B_j$. Different components involve disjoint
sets of coordinates, so their lattice-point counts multiply: $L_F(n) = \prod_j L_{F_j}(n)$. The interval
$[\hat 0, F]$ of the intersection lattice is the product of the intervals $[\hat 0, F_j]$, so
$\mu(\hat 0, F) = \prod_j \mu(\hat 0, F_j)$ [3, Section 3.2]. Conversely, a set partition of $[q]$ together with
a connected flat on each block determines a flat. Grouping the flats in $N_q(n)$ by the partition into components
therefore gives the exponential formula [9, Section 5]: for every $n \ge 1$,
$$N_q(n) = \sum_{\pi} \prod_{B \in \pi} C_{|B|}(n), \tag{1}$$
the sum over all set partitions $\pi$ of $[q]$. For example, $N_3 = C_1^3 + 3\,C_2 C_1 + C_3$.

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
representation is unique. In particular $c_{1,0} = 1$ and $c_{1,t} = 0$ for $t > 0$, and we set $c_{k,t} = 0$ for
$t < 0$ or $t > k + 1$. We write $(q)_m = q(q-1)\cdots(q-m+1)$, which is 0 for integers $0 \le q < m$; so in the
formulas below, partitions that need more pieces than there are drop out automatically. Likewise
$a_q(n) = \sum_{i=0}^{2q} \gamma_i(q; n)\, n^{2q-i}$ for $n \ge 1$, and we set $\gamma_i = 0$ for $i > 2q$.

```{=latex}
\Needspace{18\baselineskip}
```

\begin{theorem}\label{thm:reduction}
For $q \ge 1$, $i \ge 0$ and $n \ge 1$,
$$q!\,\gamma_i(q; n) = \sum_{\lambda} \frac{(q)_{|\lambda|}}{\prod_j k_j!\, \prod_s m_\lambda(s)!}
\sum_{t_1 + \cdots + t_r = i - \sum_j (k_j - 1)} \ \prod_{j=1}^{r} c_{k_j, t_j}(n),$$
where $\lambda = \{k_1, \dots, k_r\}$ runs over the multisets of integers $k_j \ge 2$ with
$\sum_j (k_j - 1) \le i$ and the $t_j$ run over nonnegative integers, including the empty multiset ($r = 0$, which contributes 1 when $i = 0$ and 0 otherwise),
$|\lambda| = \sum_j k_j$, and $m_\lambda(s)$ is the multiplicity of $s$ in $\lambda$.
Consequently, for $i \ge 1$, $q!\,\gamma_i = \sum_{m=2}^{2i} \theta_{i,m}(n)\,(q)_m$, where $\theta_{i,m}$ depends only on the top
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

In the language of statistical mechanics, $\sum_q a_q(n)\,t^q$ is the partition function of a hard-core lattice gas on the
graph of queen attacks, and the $C_k(n)/k!$ are the coefficients of its logarithm, the Mayer expansion; see [18]. The
expansion used here groups the attack equations by flats.

# The top coefficients of $C_1, \dots, C_8$

This paper takes as input the exact generating functions of the connected contributions computed for eight queens
[9], archived in version 1.0.0 of that record (doi:10.5281/zenodo.24991428), and, for nightriders, those of [10],
version 1.0.0 (doi:10.5281/zenodo.25069435). The new computation only extracts their top coefficients and combines
them by Theorem \ref{thm:reduction}. The eight-queens computation gives each $C_k$, $k \le 8$, as an exact rational
function, assembled from the Ehrhart series of the connected polytopes by pulling triangulations and half-open
decompositions [7]:
$$\sum_{n \ge 0} C_k(n)\, z^n = z \sum_{\kappa} \frac{\nu_\kappa(z)}{\prod_{m \in \kappa} (1 - z^m)},$$
a sum over *keys* $\kappa$, multisets of vertex denominators, with integer numerators $\nu_\kappa$. Its poles are at
roots of unity of order dividing some $m$, so the period of $C_k$ divides $L_k$, the least common multiple of the
$m$ that occur. At a primitive $o$-th root of unity the key $\kappa$ has a pole of order at most
$\#\{m \in \kappa : o \mid m\}$, so $C_k$ has a pole of order at most
$$E_k(o) = \max_\kappa\, \#\{m \in \kappa : o \mid m\}.$$

**$C_2, \dots, C_5$.** Here $L_k = 1, 2, 6, 60$. On each residue class modulo $L_k$, $C_k$ is a polynomial of degree
at most $k + 1$ (Lemma \ref{lem:quasi}), determined by $k + 2$ of its values, which we interpolate exactly from the
power series. As a consistency check, the interpolants reproduce every other value up to $n \approx 10 L_k$.

**$C_6, C_7, C_8$.** Their periods are $840$, $360{,}360$ and $232{,}792{,}560$, but only the top coefficients are
needed: $c_{k,t}$ with $t \le i - k + 1$, the coefficients of $n^d$ for $d \ge 2k - i$. A pole of order $e$
contributes $\sum_{s \le e} c_s \binom{n+s-1}{s-1}\zeta^{-n}$, of degree at most $e - 1$, so these coefficients come
only from poles of order at least $2k - i + 1$, which is $2k - 8$ for $i = 9$. Table \ref{tab:poles} lists the bounds
$E_k(o)$. They exclude all $o \ge 8$. For the remaining $o$ we expand each key exactly and sum the principal parts. The
sums vanish, to the order needed, at every root of order 4 or more, although single keys do have such poles. So $C_6$,
$C_7$ and $C_8$ contribute only through roots of order 1, 2 and 3. The sums were computed modulo three 80-bit primes
$p \equiv 1 \pmod{420}$, for which the roots of unity lie in $\mathbb{F}_p$, and combined by rational reconstruction.

**Exact verification.** Rational reconstruction finds these coefficients but does not prove them, as we have no bound on
their numerators and denominators. The following check, in exact integer arithmetic, does. For $q = 2, \dots, 8$ let
$P_q/D_q$ be the exact generating function of $a_q$ [9, 12, 11], and let $S_q(n)$ be the sum of the terms
$\gamma_i(q; n)\,n^{2q-i}$, $i \le \min(9, 2q)$, computed from the coefficients in question by Theorem \ref{thm:reduction}. On each
residue class modulo 60, $S_q$ is a polynomial of degree at most $2q$, so
$$\sum_{n \ge 0} S_q(n)\,x^n = \frac{V_q(x)}{(1 - x^{60})^{2q+1}}$$
with an explicit polynomial $V_q$. The coefficients of $n^{2q-i}$, $i \le 9$, in $a_q$ are those of $S_q$ if every pole of
$P_q/D_q - V_q/(1 - x^{60})^{2q+1}$ has order at most $\max(0, 2q - 9)$. Over the common denominator this says that the
numerator is divisible by certain powers of cyclotomic polynomials. We verified these divisibilities in $\mathbb{Z}[x]$, for
all seven $q$. They prove the values of $\gamma_i(q; n)$ for $i \le 9$ and $q \le 8$, and these determine the $c_{k,t}$ with
$k \le 8$ and $t \le 10 - k$ by induction on $k$: in $k!\,\gamma_i(k; n)$ the term with $\lambda = \{k\}$ is
$c_{k,i-k+1}(n)$, and all other terms involve only smaller $k$. So Table \ref{tab:ckt} is exact for $k \le 8$, given the generating
functions.

<<POLETABLE>>

Given the inputs, the derivation of $\gamma_0, \dots, \gamma_9$ takes about ten seconds; producing the inputs was
the eight-queens computation itself. Table \ref{tab:ckt} lists every coefficient $c_{k,t}$ used, including the three from
Sections 4 and 5, so the tables of Section 6 can be recomputed from Theorem \ref{thm:reduction} by hand. All have period
dividing 6 except $c_{5,5}$, which has period 60. Table \ref{tab:g4} carries out that computation for $\gamma_4$: summing the
last column by $|\lambda|$ gives the coefficients of Theorem \ref{thm:gamma4}, for example
$\theta_{4,4} = \tfrac{805}{9} + \tfrac{121}{72} = \tfrac{729}{8}$.

<<CTABLE>>

<<G4TABLE>>

# The leading coefficient of $C_k$

For $k \ge 9$ the connected contributions are not known in full, but their top two coefficients can be found without
listing flats. This section treats $c_{k,0}$, the next one $c_{k,1}$. The attack forms are now the queen's four, and
*direction* means one of these forms, or equally the family of parallel lines on which it is constant. A *line* is a
row, column or diagonal of the board; a diagonal may consist of a single square.

**Systems.** A *system* $P$ on $[k]$ consists of four set partitions of $[k]$, one for each direction. A *block* of
$P$ is a block with at least two pieces of one of the four partitions, and stands for the requirement that its pieces
lie on one line of that direction. Let $F(P)$ be the flat of all positions that meet these requirements, and put
$$w(P) = \prod_B (-1)^{|B|-1}(|B|-1)!, \qquad e(P) = \sum_B (|B|-1),$$
over the blocks of $P$. The *incidence graph* of $P$ joins each block to its pieces. Its vertices are the $k$ pieces
and the blocks, and it has $\sum_B |B|$ edges, so when it is connected it has $e(P) - k + 1$ independent cycles. If
$F(P)$ is a connected flat, then the incidence graph is connected, since otherwise the pieces of two components could
move independently.

\begin{lemma}\label{lem:systems}
$\mu(\hat 0, F) = \sum_{P :\, F(P) = F} w(P)$ for every flat $F$.
\end{lemma}

\begin{proof}
Fix positions of the pieces and a direction, and let the pieces fall into classes according to the line of that
direction they lie on. The sum of $\prod_B (-1)^{|B|-1}(|B|-1)!$ over the partitions whose blocks lie within classes is
the sum of the signs of the permutations that preserve every class, sorted by their cycles. It is 1 if every class has
one piece and 0 otherwise. Multiplying over the four directions, $\sum_P w(P)\,\mathbf 1_{F(P)}$ is the indicator
function of the nonattacking positions in $\mathbb{R}^{2k}$, and so is $\sum_F \mu(\hat 0, F)\,\mathbf 1_F$ by Möbius
inversion. The functions $\mathbf 1_F$ are linearly independent: in a nontrivial relation, take a flat $F$ that is
maximal under inclusion among those with nonzero coefficient; a generic point of $F$ lies in none of the others. So the
coefficients agree.
\end{proof}

**Displacements.** Let $T$ be a tree on the pieces whose edges are labelled by directions, and let $F(T)$ be the flat
that requires the ends of each edge to lie on a line of its direction. A point of $F(T)$ is given by the position of
one piece and, freely, a real displacement along each edge. A form $\ell$ vanishes on displacements along its own
direction and on no nonzero displacement along another. Hence
$$\ell(p_i) = \ell(p_j) \text{ on all of } F(T) \iff \text{every edge of the path of } T \text{ from } i \text{ to } j
\text{ has direction } \ell. \tag{2}$$

\begin{lemma}\label{lem:trees}
A connected flat $F$ on $k$ pieces has dimension $k+1$ if and only if $F = F(P)$ for a system $P$ whose incidence graph
is a tree. That system is then the only one with $F(P) = F$, and $\mu(\hat 0, F) = w(P)$. If the incidence graph of $P$
is connected but not a tree, then $\dim F(P) \le k$, with equality when it has exactly one cycle.
\end{lemma}

\begin{proof}
Let $P$ have a connected incidence graph. Replace each block by a tree on its pieces, with all edges of the direction
of the block. This gives a connected graph $\Gamma$ on $[k]$, possibly with parallel edges of different directions, with $e(P)$ edges and the same flat. Let $T$ be a spanning
tree of $\Gamma$, so $\dim F(T) = k+1$. If the incidence graph is a tree, then $\Gamma = T$. Otherwise $\Gamma$ has
another edge $f$, of direction $\ell$ say. The path of $T$ between its ends is not entirely of direction $\ell$, since
blocks of the same direction are disjoint and each was replaced by a tree. By (2) the equation of $f$ does not hold on
$F(T)$, so $\dim F(P) \le k$, with equality if $f$ is the only further edge.

Every connected flat $F$ is $F(P)$ for some $P$, for instance the system of all coincidences that $F$ forces, so the
first claim follows. If the incidence graph of $P$ is a tree, then by (2) two pieces are forced onto a line of
direction $\ell$ only if they are in one block of $P$ of that direction. So any system $P'$ with $F(P') = F(P)$ refines
$P$. Then $e(P') \le e(P) = k-1$, with equality only if $P' = P$, and $e(P') \ge 2k - \dim F = k-1$. Lemma
\ref{lem:systems} gives $\mu$.
\end{proof}

So only trees of blocks contribute to $c_{k,0}$. Three queens on one row form a single block, not a cycle.

The next lemma is contained in Part II [4, Thms 4.1 and 4.2]; we include a proof because we use its method again in Section 7.

\begin{lemma}\label{lem:two}
Let $F$ be a connected flat of dimension $d$. In the quasipolynomial $L_F(n)$ the coefficient of $n^d$ is constant, the
coefficient of $n^{d-1}$ is $0$, and $L_F(-n) = (-1)^d L_F(n)$.
\end{lemma}

\begin{proof}
With $Q = F \cap [0,1]^{2k}$ and its Ehrhart quasipolynomial $E_Q$ we have $L_F(n) = E_Q(n-1)$, as in Lemma
\ref{lem:quasi}. The points of $\{1, \dots, n\}^{2k}$ in $F$ are also the lattice points in the relative interior of
$(n+1)Q$, so Ehrhart reciprocity gives $L_F(n) = (-1)^d E_Q(-n-1) = (-1)^d L_F(-n)$. By a theorem of McMullen [15, Thm 6 and p. 515],
the coefficient of $t^i$ in $E_Q(t)$ is constant if the affine hull of every $i$-dimensional face of $Q$ is spanned by
lattice points. As these affine hulls are rational, it is enough that each contains one lattice point. The affine hull of $Q$ is $F$, which contains 0. The affine hull of a facet is the intersection of $F$ with a
hyperplane on which one coordinate of one piece equals $\varepsilon \in \{0, 1\}$, and it contains the point with all
pieces at $(\varepsilon, \varepsilon)$. So the coefficients of $t^d$ and $t^{d-1}$ in $E_Q$ are constant, and hence so
are those of $n^d$ and $n^{d-1}$ in $L_F$. By the reciprocity the second of these equals its own negative.
\end{proof}

**Counting trees.** For an $n \times n$ board define formal power series in $z$, one for each square $v$ and one for
each line $L$ of the board, by
$$W_L = 1 + z \sum_{v \in L} H_v, \qquad H_v = \prod_{L \ni v} W_L, \tag{3}$$
the product over the four lines through $v$. These equations determine all coefficients recursively.

\begin{theorem}\label{thm:tree}
The part of $C_k(n)$ coming from flats of dimension $k+1$ is
$$T_k(n) = (-1)^{k-1}(k-1)!\,[z^{k-1}] \sum_v H_v(z) ,$$
and $c_{k,0} = \lim_{n \to \infty} T_k(n)/n^{k+1}$ is constant.
\end{theorem}

\begin{proof}
By Lemma \ref{lem:trees}, $T_k(n)$ is the sum of $w(P)$ over the systems $P$ whose incidence graph is a tree and the
assignments of squares to the pieces that satisfy $P$. The sign of $w(P)$ is $(-1)^{e(P)} = (-1)^{k-1}$. Take piece 1 as
the root, on the square $v$, and let $z$ mark the other pieces, with exponential generating functions for their labels.
Let $H_v$ be the series, with absolute weights, for everything that hangs from a piece at $v$, and $W_L$ the series for
what hangs from it in the direction of the line $L$. The latter is either nothing or a block with $p \ge 1$ further
pieces on $L$, of absolute weight $p!$. Each further piece carries its own subtrees in the other three directions. So
with $X_L = z \sum_{v \in L} H_v / W_L$,
$$W_L = \sum_{p \ge 0} p!\,\frac{X_L^p}{p!} = \frac{1}{1 - X_L},$$
which is the first equation of (3). The labels of the other $k-1$ pieces give the factor $(k-1)!$. The limit is
constant by Lemma \ref{lem:two}, and flats of lower dimension do not contribute to it.
\end{proof}

**The limit.** Scale the board to the unit square. A line contains its squares at unit spacing in the $x$-coordinate
(the $y$-coordinate for a column), so the sums in (3) become integrals. In terms of $X_L = 1 - 1/W_L$, let $A(y)$ be the
limit of $X_L$ for the row at height $y$ and, by symmetry, for the column at $y$, and let $D(u)$, an even function, be
the limit for the diagonals at offset $u$. With $z$ rescaled by the factor $n$,
$$A(y) = \int_0^1 \frac{z\,dx}{(1-A(x))(1-D(x-y))(1-D(x+y-1))},$$
$$D(u) = \int_u^1 \frac{z\,dx}{(1-A(x))(1-A(x-u))(1-D(2x-u-1))} \quad (u \ge 0),$$
and summing the first equation of (3) over all rows gives
$$c_{k,0} = (-1)^{k-1}(k-1)!\,[z^k] \int_0^1 \frac{A(y)}{1 - A(y)}\,dy . \tag{4}$$

\begin{lemma}\label{lem:grid}
The coefficients of $z^o$ in $A$ and $D$ are piecewise polynomials of degree at most $o$, with breakpoints in
$2^{-\alpha_o}\mathbb{Z}$ and $2^{-\delta_o}\mathbb{Z}$ respectively, where $\alpha_1 = \delta_1 = 0$ and, for
$o \ge 2$, $\delta_o = \max(\alpha_{o-1}, \delta_{o-1})$ and
$\alpha_o = \max(\alpha_{o-1}, \delta_{o-1}, \delta_{o-2} + 1)$, the last term only for $o \ge 3$.
\end{lemma}

\begin{proof}
The integrands of order $o$ are piecewise polynomials of total degree at most $o - 1$ in the two variables, so the
integrals have degree at most $o$. New breakpoints occur only where two breakpoints of the integrand, or one and an
endpoint, meet. For $D$ the breakpoints in $x$ are $a$, $u + a$ and $(1 + u + c)/2$, which meet at $u = a - a'$ or
$u = \pm(1 + c - 2a)$. For $A$ they are $a$, $y + b$ and $1 - y + c$, which meet at $y = a - b$, $y = 1 + c - a$ or
$y = (1 + c - b)/2$. Only the last one halves, and it needs both diagonal factors at positive order, so each of them has
order at most $o - 2$.
\end{proof}

For $k \le 10$ all breakpoints lie in $\tfrac18\mathbb{Z}$, so interpolation on intervals of length $\tfrac18$ is exact,
and (4) gives, in rational arithmetic,
$$c_{9,0} = \frac{315730076277}{10}, \qquad c_{10,0} = -\frac{21218347318726}{11},$$
together with the values of $c_{2,0}, \dots, c_{8,0}$ in Table \ref{tab:ckt}. Both values were first found by the second
author from a sum over the same trees [16], and confirmed by the first author with separately written programs. The two
derivations rest on the same observation, that only trees of blocks matter.

# The second coefficient of $C_k$

The main result of this section, Theorem \ref{thm:cycle}, was found by the second author [16]. The proof given here follows
the reduction to a single cycle in [16].

\begin{lemma}\label{lem:cycle}
Let $F$ be a connected flat of dimension $k$ on $k$ pieces. Say that two pieces coincide on $F$ if they have the same
position at every point of $F$. Then exactly one of the following holds.
\begin{enumerate}
\item[(a)] No two pieces coincide on $F$. There is exactly one system $P$ with $F(P) = F$. Its incidence graph has
exactly one cycle, which passes through at least three pieces.
\item[(b)] Exactly one pair of pieces coincides on $F$. The systems $P$ with $F(P) = F$ and $e(P) = k$ have exactly one
cycle in their incidence graph, it passes through just these two pieces, and
$$\mu(\hat 0, F) = \tfrac12 \sum_{P :\, F(P) = F,\ e(P) = k} w(P) .$$
\end{enumerate}
\end{lemma}

\begin{proof}
Let $P_0$ be a system with $F(P_0) = F$, and let $\Gamma$ and $T$ be as in the proof of Lemma \ref{lem:trees}. Since
$\dim F = k$, some edge $f$ of $\Gamma$ gives an equation that does not hold on $F(T)$, and then $F(T + f) = F$. The
graph $T + f$ has one cycle, and by (2) this cycle is not all of one direction. Let $P$ be the system whose blocks are
the connected components of the edges of $T + f$ of each direction. All of these are trees, so $e(P) = k$ and
$F(P) = F$, and the incidence graph of $P$ has exactly one cycle. It passes through $m \ge 2$ pieces and $m$ blocks, and
consecutive blocks on it have different directions, since blocks that share a piece do.

\emph{Case $m \ge 3$.} Choose the tree in each block so that the two cycle pieces of a cycle block are joined by an
edge. A point of $F$ is given by the position of one piece, free displacements along the edges off the cycle, and
displacements around the cycle that add up to zero. For two pieces $a \ne b$ on the cycle, the possible values of
$p_a - p_b$ form the intersection of the spans of the directions along the two arcs between them. An arc with at least
two edges spans the plane, as consecutive directions differ, and since $m \ge 3$ at least one arc has two edges. So
$p_a - p_b$ is arbitrary, unless $a$ and $b$ are adjacent on the cycle, when it is an arbitrary displacement along the
edge joining them. Now suppose that $F$ forces two pieces onto a line of direction $\ell$, and take a path between
them. The displacements along its edges off the cycle are free, so all these edges have direction $\ell$. If the path
enters and leaves the cycle at pieces $a \ne b$, then $a$ and $b$ are adjacent and joined by an edge of direction
$\ell$. In every case the two pieces are in one block of $P$. In particular no two pieces coincide, since they would be
in common blocks of all four directions, and every system $P'$ with $F(P') = F$ refines $P$. As
$e(P') \ge 2k - \dim F = k = e(P)$, we get $P' = P$. This is (a).

\emph{Case $m = 2$.} The two cycle pieces $u, v$ lie on two common lines of different directions, so they coincide on
$F$. Identifying them turns $F$ into a connected flat $\bar F$ on $k - 1$ pieces, of dimension $k = (k-1) + 1$. By Lemma
\ref{lem:trees} it is given by a unique system $\bar P$, whose incidence graph is a tree, and by (2) no two of its
pieces coincide. So $u, v$ is the only coincident pair on $F$. If $F(P') = F$, then identifying $u$ and $v$ in $P'$, and
merging blocks of the same direction that now meet, gives a system for $\bar F$, which must be $\bar P$. So $P'$ is
determined by the following choice in each of the four directions. Let $p \ge 0$ be the number of other pieces in the
block of $\bar P$ of that direction that contains $u = v$. Either $u$ and $v$ are joined in one block with these $p$
pieces, with weight $(-1)^{p+1}(p+1)!$, or they are split, and the $p$ pieces are divided between the block of $u$ and
the block of $v$, with total weight
$$(-1)^p \sum_{i=0}^{p} \binom{p}{i}\, i!\,(p-i)! = (-1)^p (p+1)! .$$
If $u$ and $v$ are joined in $t$ directions, then $e(P') = (k-2) + t$, because $e(\bar P) = k-2$ and each joining adds
one. So $t \ge 2$ is necessary for $F(P') = F$, and it is sufficient, since then $u$ and $v$ coincide. Joining instead
of splitting changes the total weight of a direction by the factor $-1$. With $w_0$ the total weight when all four
directions are split, Lemma \ref{lem:systems} gives
$$\mu(\hat 0, F) = w_0 \sum_{t=2}^{4} (-1)^t \binom4t = (6 - 4 + 1)\,w_0 = 3 w_0,$$
while the systems with $e(P') = k$, those with $t = 2$, have total weight $6 w_0$. This is (b).
\end{proof}

For $k = 2$, case (b) is the flat of two queens on one square. It is given by six pairs of attack equations but has
$\mu = 3$, which is the source of the term $3n^2$ of $C_2(n)$.

With $H_v$ as in (3), let $B(z)$ be the symmetric matrix, indexed by the $6n - 2$ lines of the board, whose entry
$B_{LL'}$ is $z H_v$ if $L$ and $L'$ have different directions and meet in the square $v$, and 0 otherwise. (Two
diagonals may cross between squares; then the entry is 0.)

\begin{theorem}\label{thm:cycle}
The part of $C_k(n)$, $k \ge 2$, coming from flats of dimension $k$ is
\begin{equation*}R_k(n) = (-1)^k\, k!\,[z^k] \Bigl( \tfrac18 \operatorname{tr} B(z)^2
+ \sum_{m=3}^{k} \tfrac{1}{2m} \operatorname{tr} B(z)^m \Bigr), \tag{5}\end{equation*}
and $c_{k,1} = \lim_{n \to \infty} R_k(n)/n^k$ is constant.
\end{theorem}

\begin{proof}
By Lemmas \ref{lem:trees} and \ref{lem:cycle}, $R_k(n)$ is the sum of $w(P)$, halved when the cycle passes through two
pieces, over the systems $P$ on $[k]$ whose incidence graph is connected with exactly one cycle and the assignments of
squares that satisfy $P$. The sign of $w(P)$ is $(-1)^{e(P)} = (-1)^k$. Let $m$ be the number of pieces on the cycle, and
choose a first block on the cycle and a sense of traversal, in $2m$ ways. (For $m = 2$, choose the first block and then
its first piece.) The lines of the blocks and the squares of the pieces form a closed sequence
$L_1, v_1, L_2, v_2, \dots, L_m, v_m$, where $v_i$ lies on $L_i$ and $L_{i+1}$, which have different directions. Lines
and squares may repeat in it, because different blocks may lie on the same line and the pieces are labelled. Now count
what is attached. A cycle block has its two cycle pieces and $p \ge 0$ others, and absolute weight $(p+1)!$, so it
contributes
$$\sum_{p \ge 0} (p+1)!\,\frac{X_L^p}{p!} = \frac{1}{(1 - X_L)^2} = W_L^2 .$$
Give one factor $W_L$ to each of its two cycle pieces. In its other two directions a cycle piece carries the factors
$W_L$ of the proof of Theorem \ref{thm:tree}. So each cycle piece at $v$ contributes $z H_v$, and the closed sequences
of length $m$ contribute $\operatorname{tr} B^m$. The labels give $k!$, the marking gives $1/(2m)$, and for $m = 2$
Lemma \ref{lem:cycle}(b) gives a further factor $\tfrac12$, so that the factor is $\tfrac14 \cdot \tfrac12 = \tfrac18$.

By Lemma \ref{lem:two}, $T_k(n)$ has no term in $n^k$ and $R_k(n)$ has a constant leading coefficient. All other
connected flats have dimension at most $k - 1$.
\end{proof}

For $k = 2$, each square lies on 12 ordered pairs of lines of different directions, so (5) gives
$R_2(n) = 2 \cdot \tfrac18 \cdot 12 n^2 = 3n^2$.

**The limit.** Center the board at the origin and scale it to $[-\tfrac12, \tfrac12]^2$. For a direction $d$ let
$L_d(t)$ be the line on which the form $d$ equals $t$, and write $\int_{L_d(t)} dr$ for the integral over its part in the
board, with $r = x$ (and $r = y$ on a column). With $z$ replaced by $z/n$ the sums in (3) are Riemann sums with spacing
$1/n$, and by induction on the order their coefficients converge uniformly to those of
$$W_d(t) = 1 + z \int_{L_d(t)} h(p)\,dr, \qquad h(p) = \prod_d W_d(d(p)). \tag{6}$$
The matrix $B$ acts on functions $f$ of the lines by
$$(Bf)(L) = \sum_{v \in L} z H_v \sum_{L' \ni v,\ L' \ne L} f(L') .$$
One point needs care. The squares of a diagonal meet only every second diagonal of the other family, so each diagonal
family splits into two parity classes, and a diagonal meets only one class of the other family. The squares of a row or
column alternate between the classes. So in the limit there are six kinds of lines: rows, columns, and two classes in
each diagonal family. The functions that take equal values on the two classes are preserved. They are described by four
functions $f_d(t)$, on which $B$ becomes
$$(Jf)_d(t) = z \int_{L_d(t)} h(p) \sum_{e \ne d} f_e(e(p))\,dr .$$
The functions that take opposite values on the two classes and vanish on rows and columns are preserved too. They are
described by two functions, one for each diagonal direction, on which $B$ becomes $J'$, given by the same formula with $d$
and $e$ restricted to these directions. Every function is a sum of one of each kind. In a closed sequence of $m$ lines
the sums carry the factor $n^{-m}$, and the integrands are continuous except on sets of measure zero, so
$$c_{k,1} = (-1)^k\,k!\,[z^k] \Bigl( \tfrac18 \tau_2 + \sum_{m=3}^{k} \tfrac{1}{2m}\,\tau_m \Bigr), \qquad
\tau_m = \operatorname{tr} J^m + \operatorname{tr} J'^m . \tag{7}$$
This is the integral formula of [16], including its treatment of the parity classes. For $m = 2$,
$\tau_2 = 12 z^2 \int h(p)^2\,dp$, of which $J$ contributes $11$ parts and $J'$ one. The parity conditions at the crossings
of diagonals are not independent: four diagonals that form a closed sequence have matching classes in a proportion
$\tfrac18$ of all cases, not $\tfrac1{16}$.

**The value of $c_{9,1}$.** Formula (7) is a finite sum of integrals of piecewise polynomials with rational breakpoints. We
evaluated it in exact rational arithmetic, as follows. Fix the first line of the cycle, of direction $d_0$ at coordinate
$s$, and let $v_j$ be the function obtained from it by $j$ steps of $J$. As $J$ is symmetric, $\operatorname{tr} J^m$ is the
integral over $s$, summed over $d_0$, of the pairing of $v_a$ with $v_b$, where $a = \lfloor m/2 \rfloor$ and $a + b = m$.
For fixed $s$ each coefficient of $v_j$ is a piecewise polynomial in the one variable $t$. Its breakpoints are affine
functions of $s$, namely the values of $t$ at which two breakpoints of the integrand along $L_d(t)$ meet. The program
records each comparison of breakpoints that it makes at a sample value of $s$, together with the interval of $s$ on which
the outcome is the same. On the intersection of these intervals $v_j$ is a single polynomial in $s$ and $t$ on each piece,
computed symbolically by integrating between affine limits, and the integral over $t$ and then $s$ is elementary.
By the symmetries of the square it suffices to treat rows with $0 \le s \le \tfrac12$ and diagonals with
$0 \le s \le 1$. These ranges split into 82 and 107 intervals for $J$, and the diagonals into 8 for $J'$.
For $k = 9$ the terms of (7), with the factor $-9!$, are

| $m$ | contribution to $c_{9,1}$ | $m$ | contribution to $c_{9,1}$ |
|---:|---:|---:|---:|
| 2 | $-283875454068$ | 6 | $-27258765216349/1400$ |
| 3 | $-87652347349601/486$ | 7 | $-4972347328$ |
| 4 | $-17144459695309817/135000$ | 8 | $-2498598851/3$ |
| 5 | $-480024138851227/9000$ | 9 | $-67322725$ |

and their sum is
$$c_{9,1} = -\frac{5697543507717955661}{8505000} .$$
This value was first found in [16], with two programs that evaluate the integral in other ways. The program described here shares
no code with them and agrees for every $m$. It also gives, in the same exact arithmetic, the values of $c_{k,1}$ for $k \le 8$ and, from
(6), those of $c_{k,0}$ for $k \le 10$ in Table \ref{tab:ckt}. Section 8 describes a further check on finite boards.

# The coefficients

Tables \ref{tab:q14}, \ref{tab:q57} and \ref{tab:q89} list $\theta_{i,m}(n)$ for queens, and Table \ref{tab:n13} for
nightriders. For $i \le 7$ each has period dividing 6 and is written as
$a + b(-1)^n + c\,[3 \mid n] + d\,(-1)^n [3 \mid n]$; for $i = 8, 9$ further periodic functions occur, defined in the
caption of Table \ref{tab:q89}.

<<TABLES>>

For queens, $\gamma_6$ depends on $n$ only through $\theta_{6,3}$, $\theta_{6,4}$, $\theta_{6,5}$, and $\gamma_7$
through $\theta_{7,4}, \dots, \theta_{7,7}$. The only term of $\gamma_7$ involving $[3 \mid n]$ is
$\tfrac{16}{9}[3 \mid n]\,(q)_4/q!$, and it comes from a single source: the term $\tfrac{128}{3}[3 \mid n]$ of $c_{4,4}$, that is, from groups of exactly
four queens ($\lambda = \{4\}$, weight $1/24$). Similarly, the terms of $\gamma_9$ of period 4 and 5 all come from
$c_{5,5}$, that is, from groups of exactly five queens.

**The three new inputs.** The number $c_{9,0}$ enters $\theta_{8,9}$ with weight $1/9!$. In $\gamma_9$, $c_{9,1}$ enters
$\theta_{9,9}$ with weight $1/9!$, $c_{10,0}$ enters $\theta_{9,10}$ with weight $1/10!$, and $c_{9,0}$ enters
$\theta_{9,11}$ with weight $c_{2,0}/(2!\,9!)$, from the multiset $\{2, 9\}$. All other entries of Table \ref{tab:q89}
depend only on $C_2, \dots, C_8$. Since $(q)_9 = 0$ for $q \le 8$, $c_{9,0}$ and $c_{9,1}$ matter only for nine or more queens, and
$c_{10,0}$ only for ten or more.

\begin{proof}[Proof of Theorem \ref{thm:gamma89}]
The formulas are Theorem \ref{thm:reduction} with the inputs of Table \ref{tab:ckt}, and $\gamma_i = 0$ for $i > 2q$. It
remains to find the minimal periods. The minimal period of a periodic function is the least common multiple of the
orders of the roots of unity $\zeta$ for which it has a nonzero component along $n \mapsto \zeta^{-n}$. In $\gamma_8$ the
coefficient of $(-1)^n$ is negative in every row where it occurs, so it does not vanish for $q \ge 4$. The function
$\chi$ is odd and $[3 \mid n]$ is even, so they are independent, and $\chi$ occurs only for $m = 4$, with coefficient
$\tfrac{20}{27}(q)_4 \ne 0$. So the orders are 1, 2 and 3. In $\gamma_9$ the terms with $\cos\tfrac{\pi n}{2}$ and
$\sin\tfrac{\pi n}{2}$ (order 4) and with $\kappa$ (order 5) occur only for $m = 5$, multiplied by $(q)_5 \ne 0$, and the
coefficients of $[3 \mid n]$ are all positive. So the orders include 3, 4 and 5, and the others that occur are 1 and 2.
\end{proof}

For nightriders, Theorem \ref{thm:reduction} with $i \le 3$ needs $C_2$, $C_3$, and only the leading coefficient
of $C_4$ (Table \ref{tab:nckt}). $C_2$ and $C_3$ have periods 2 and 60 and are interpolated exactly; $c_{4,0}$ comes
from the poles of order 6, which can occur only at $z = 1$ and $z = -1$ (the bound $E_4(o)$ is below 6 for every
other $o$); it is constant in $n$. The resulting coefficients are in Table \ref{tab:n13}; in particular

<<NCTABLE>>

$$q!\,\gamma_3 = -\Bigl(\tfrac{11}{12} - \tfrac{(-1)^n}{4}\Bigr)(q)_2 - \tfrac{397}{75}(q)_3
- \tfrac{1686697}{432000}(q)_4 - \tfrac{1871}{1728}(q)_5 - \tfrac{125}{1296}(q)_6 .$$

# The denominator of the generating function

Let $D_q$ be the reduced denominator of $\sum_{n \ge 0} a_q(n)\,x^n$, a product of cyclotomic polynomials. With the
Fibonacci numbers $F_1 = F_2 = 1$, $F_3 = 2, \dots$, Kotěšovec [8, p. 22] conjectured that
$$D_q = (1 - x)^{2q+1} \prod_{k=3}^{q}\ \prod_{m = F_{k-1}+1}^{F_k} \Phi_m^{\,2(q-k+1)} . \tag{8}$$
This is known for $q \le 8$ [9]. The same book explains the steps of 2 in the exponents informally [8, p. 21]: a cluster of $k$ attacking
queens leaves $q - k$ queens free, and each free queen contributes a factor of degree 2 in $n$. Theorem \ref{thm:reduction} makes this
precise. What has to be shown is in which coefficient of which $C_k$ each root of unity first occurs. The periodic parts of the $\gamma_i$ determine the exponents of the first factors for
every $q$. To go beyond the tables we first bound the periods of the top coefficients of every $C_k$. The method, McMullen's index, is the one
by which Part II shows that the second coefficient of every subspace vanishes [4, Thm 4.2].

\begin{lemma}\label{lem:low}
For every $k$, $c_{k,0}$, $c_{k,1}$ and $c_{k,2}$ are constant in $n$, and $c_{k,3}$ has period dividing 2.
\end{lemma}

\begin{proof}
Let $F$ be a connected flat of dimension $k + 1 - s$, and $Q = F \cap [0,1]^{2k}$. By McMullen's theorem [15, Thm 6], the
coefficient of $t^{\dim F - r}$ in $E_Q(t)$ has a period dividing the least $a \ge 1$ such that $aA$ contains a lattice
point for the affine hull $A$ of every face of $Q$ of codimension $r$. Call this number the $r$-th index. Since
$L_F(n) = E_Q(n-1)$, the flat $F$ contributes to $c_{k,t}$ only through the coefficients with $r \le t - s$. So it is
enough to show that for $s + r \le 3$ the index is 1, except that it may be 2 for $s = 1$, $r = 2$.

The integers $b$ for which $bA$ contains a lattice point form a group. So if $A$ contains a point of
$\tfrac1a \mathbb{Z}^{2k}$, then the least positive such $b$ divides $a$, and we may look for points of $A$ with small
denominators.

Take a spanning tree $T$ of attack equations of $F$. The points of $F(T)$ are given by the position of a root piece and a
number $\lambda_e$ for each edge, the displacement along $e$ being $\lambda_e v_e$ with
$v_e \in \{(1,0), (0,1), (1,1), (1,-1)\}$. Integral parameters give integral points. Inside $F(T)$, $F$ is given by $s$
further attack equations, which involve only the $\lambda_e$, and $A$ is given inside $F$ by $r$ independent equations
that set a coordinate of a piece to 0 or 1. If at most one of these concerns $x$ and at most one concerns $y$, then $A$
contains a lattice point with all pieces on one square. This settles $r \le 1$, and $r = 2$ with different coordinates.

Otherwise two or more of the equations concern the same coordinate, say $x$. One of them determines the $x$-coordinate of
the root, integrally in the $\lambda_e$, and a single $y$-equation does the same for its $y$-coordinate. Subtracting the
first $x$-equation from the others gives \emph{difference equations} $x(p_a) - x(p_b) = \delta$ with
$\delta \in \{0, \pm 1\}$, in which the $\lambda_e$ have coefficients 0 and $\pm 1$. If $s = 0$ and there is just one of
them, it has an integral solution. There remain two cases, each with two independent equations in the $\lambda_e$: two
difference equations ($s = 0$, $r = 3$), or a difference equation and an attack equation $\ell(p_c) = \ell(p_d)$ ($s = 1$,
$r = 2$). Such a pair has a solution whose denominator divides any given nonzero $2 \times 2$ minor. We show that every
minor is at most 2 in absolute value, and at most 1 for two difference equations.

Each equation runs along a path of $T$, from $a$ to $b$ or from $c$ to $d$. The common edges of two paths in a tree form a
path. Orient both paths so that they traverse it in the same sense, and let $v_e$ point in this sense; this changes minors
only by a sign. The column of a common edge $e$ is then $(\ell(v_e), x(v_e))$, and the minor of two of them is
$$\ell(v_e)\,x(v_f) - \ell(v_f)\,x(v_e) = \pm\det(\ell, x)\,\det(v_e, v_f) .$$
For the four attack forms $\ell$ the first factor is 0 or $\pm 1$, and the second is 0, $\pm 1$ or $\pm 2$. If one of the
two edges is not on both paths, its column has a zero, and the minor is up to sign the product of one entry from each row,
hence at most $2 \cdot 1$, because $|\ell(v_e)| \le 2$ and $|x(v_e)| \le 1$. For two difference equations $\ell = x$, so the
determinant is 0 and the products are at most 1.
\end{proof}

\begin{theorem}\label{thm:denominator}
In $D_q$ the factor
\begin{itemize}
\item $\Phi_2$ has multiplicity exactly $2q - 4$ for $q \ge 3$,
\item $\Phi_3$ has multiplicity exactly $2q - 6$ for $q \ge 4$,
\item $\Phi_4$ and $\Phi_5$ have multiplicity exactly $2q - 8$ for $q \ge 5$,
\item $\Phi_6$, $\Phi_7$ and $\Phi_8$ have multiplicity exactly $2q - 10$ for $q \ge 6$.
\end{itemize}
These are the exponents in (8). For $q \ge 6$ every $\Phi_m$ with $m \ge 9$ has multiplicity at most $2q - 11$.
\end{theorem}

\begin{proof}
By partial fractions, $a_q(n) = \sum_\zeta p_\zeta(n)\,\zeta^{-n}$ for large $n$, over the roots $\zeta$ of
$D_q$ (the poles of the generating function), where $p_\zeta$ is a polynomial of degree exactly
$\operatorname{mult}(\zeta) - 1$ because the fraction is in lowest terms. Hence
$\gamma_i(q; n) = \sum_\zeta [n^{2q-i}]p_\zeta \cdot \zeta^{-n}$, and since the functions $n \mapsto \zeta^{-n}$
are linearly independent, the component of the periodic function $\gamma_i$ along $\zeta^{-n}$ is
$[n^{2q-i}]p_\zeta$. So $\operatorname{mult}(\zeta) = 2q + 1 - \min\{i : \gamma_i \text{ has a nonzero component
along } \zeta^{-n}\}$. (If there is no such $i$, then $\zeta$ is not a root of $D_q$.) For $\zeta = -1$: $\gamma_0, \dots, \gamma_4$ are constant, and the $(-1)^n$ part of
$\gamma_5$ is $1/(4\,(q-3)!) \ne 0$ for $q \ge 3$; so $\operatorname{mult}(-1) = 2q - 4$. For a primitive cube root
of unity $\omega$: $\gamma_0, \dots, \gamma_6$ have period dividing 2, so they have no component along
$\omega^{-n}$, while $\gamma_7$ contains $\tfrac{16}{9\,(q-4)!}[3 \mid n]$ and no other term involving $[3 \mid n]$;
since $[3 \mid n] = (1 + \omega^{n} + \omega^{-n})/3$, its component along $\omega^{-n}$ is
$\tfrac{16}{27\,(q-4)!} \ne 0$ for $q \ge 4$, and $\operatorname{mult}(\omega) = 2q - 6$. The same holds for
$\omega^{-1}$, the other root of $\Phi_3$.

By the tables, $\gamma_0, \dots, \gamma_8$ have components only along roots of order 1, 2 and 3, so a root of order 4 or 5 has
multiplicity at most $2q - 8$. The part of $\gamma_9$ along the roots of order 4 is
$\tfrac{1}{(q-5)!}\bigl(\tfrac{29}{2}\cos\tfrac{\pi n}{2} + 2\sin\tfrac{\pi n}{2}\bigr)$, whose components along $i^{\,n}$
and $i^{-n}$ are $\tfrac{1}{(q-5)!}\bigl(\tfrac{29}{4} \mp i\bigr) \ne 0$. The part along the roots of order 5 is
$\tfrac{8}{5\,(q-5)!}\,\kappa(n)$. The component of $\kappa$ along $\zeta^{-n}$, for $\zeta$ of order 5, is
$\tfrac15(2 - \zeta^2 - \zeta^3)$, which is not 0 because $|\zeta^2 + \zeta^3| < 2$. So the multiplicities are exactly
$2q - 8$ for $q \ge 5$.

\emph{The factors $\Phi_6$, $\Phi_7$, $\Phi_8$.} Let $\zeta$ be a root of unity of order at least 6. By the tables
$\gamma_0, \dots, \gamma_9$ have no component along $\zeta^{-n}$. We need the components of $\gamma_{10}$ and $\gamma_{11}$
along $\zeta^{-n}$, but not the rest of these coefficients. Give $c_{k,t}$, $k \ge 2$, the weight $k - 1 + t \ge 1$. By
Theorem \ref{thm:reduction}, $\gamma_i$ is a combination of products of these coefficients of total weight $i$.

By Lemma \ref{lem:low}, and because $C_2$ has constant coefficients, a nonconstant $c_{k,t}$ has $k \ge 3$ and $t \ge 3$,
so its weight is at least 5. Those of weight 5 and 6 are $c_{3,3}$, $c_{3,4}$ and $c_{4,3}$, of period 2 (Table
\ref{tab:ckt}). In a product of total weight at most 11 with two or more nonconstant factors, these have weights $5 + 5$ or
$5 + 6$, so the product has period dividing 2. A product with a component along $\zeta^{-n}$ therefore has exactly one
nonconstant factor, and this factor has such a component.

We claim that no $c_{k,t}$ of weight at most 10 has a component along $\zeta^{-n}$, and that one of weight 11 can have it
only if $\zeta$ has order 6, 7 or 8. For $k \ge 9$ the weight gives $t \le 3$, and Lemma \ref{lem:low} applies. For
$k \le 8$ use the exact generating functions for $q \le 8$ [9, 12]. Their denominators are given by (8): $\Phi_6$, $\Phi_7$
and $\Phi_8$ have multiplicity $2q - 10$ for $q = 6, 7, 8$ and do not occur for $q \le 5$, and a $\Phi_m$ with $m \ge 9$
that occurs has multiplicity at most $2q - 12$. Hence for $q \le 8$ the claim holds for $\gamma_i(q; n)$ in place of
$c_{k,t}$, with $i$ in place of the weight. Now use induction on the weight and then on $k$. In $\gamma_i(k; n)$ the
coefficient $c_{k,t}$ of weight $i$ occurs with the factor $1/k!$. In every other product the only factor that could have a
component along $\zeta^{-n}$ has smaller weight, or the same weight and smaller $k$. By induction it has none, so neither
has $c_{k,t}$.

It follows that $\gamma_{10}$ has no component along $\zeta^{-n}$ for any $q$, and that in $\gamma_{11}$ it can come only
from single coefficients $c_{k,12-k}$, with $\zeta$ of order 6, 7 or 8. This proves the upper bounds. Here $k \ge 6$,
because $t \le k + 1$, and $k \le 8$ by Lemma \ref{lem:low}. Let $b_k$ be the component of $c_{k,12-k}/k!$. Then the
component of $\gamma_{11}(q; n)$ is
$$A_q = \sum_{k=6}^{\min(q, 8)} \frac{b_k}{(q-k)!} .$$
From the generating functions for $q = 6, 7, 8$ we find, by exact arithmetic in $\mathbb{Q}(\zeta)$, that $A_6 \ne 0$,
$A_7 = A_6$ and $A_8 = \tfrac12 A_6$ for each of the three orders. So $b_7 = b_8 = 0$, and $A_q = A_6/(q-6)! \ne 0$ for
every $q \ge 6$. The multiplicity is $2q + 1 - 11 = 2q - 10$.
\end{proof}

In each case the new period first comes from groups of exactly $k$ queens: $k = 3$ for $\Phi_2$, $k = 4$ for $\Phi_3$,
$k = 5$ for $\Phi_4$ and $\Phi_5$, and $k = 6$ for $\Phi_6$, $\Phi_7$ and $\Phi_8$. In (8) these are the factors with
index $k$. The statement for $\Phi_2$ already follows from Part III, which proves that $\gamma_4$ is constant and that
$\gamma_5$ has a nonzero period-2 part [5]; we know of no earlier proof of the statements for $\Phi_3, \dots, \Phi_8$. That a periodic part can be found
without the rest of its coefficient was already noted in Part III [5, Section 5.1]. Part II conjectures that the period of
$\gamma_i$ divides that of $\gamma_{i+1}$ for every $i$ [4, Conj. 8.5]. For queens and $q \ge 5$ the periods of $\gamma_0, \dots, \gamma_9$ are
1, 1, 1, 1, 1, 2, 2, 6, 6, 60, in agreement with this. The
theorem does not depend on the values of $c_{9,0}$, $c_{9,1}$ and $c_{10,0}$, only on their being constant in $n$.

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
   Because this expansion and the derivation share the code for principal parts, we also checked $q = 2, \dots, 6$
   without it: on each residue class modulo the period ($1, 2, 6, 60, 840$), $a_q(n)$ is a polynomial of degree $2q$,
   which we interpolated exactly from the power series of $P_q/D_q$ (with two further values per class as a check).
   Its top eight coefficients equal the formulas in every residue class. For $\gamma_8$ and $\gamma_9$ we made the same
   comparison for $q = 2, \dots, 8$ in every residue class modulo 60, modulo three 80-bit primes, with poles of order at
   least $2q - 8$; all agree. This tests the part of Table \ref{tab:q89} that comes from $C_2, \dots, C_8$. It does not
   test $c_{9,0}$, $c_{9,1}$ or $c_{10,0}$, which do not matter for $q \le 8$. The divisibility test of Section 3 is an
   exact version of this comparison.
3. **The sign in $\gamma_5$.** The explicit three- and four-queen formulas [6, eq. (5.1)] contain
   $+(-1)^n\,n/4$ and $+(-1)^n\,n^3/4$, the terms in $n^{2q-5}$. These are $(-1)^n/(4\,(q-3)!)$ at $q = 3, 4$, our
   sign. The OEIS formulas for $q = 4$ and $q = 5$ (A061994, A108792) give $+1/4$ and $+1/8$ as well. The minus sign
   in [5, Thm 3.1(III)] and in its Lemma 3.4, which is in the published version as well as on arXiv, appears to be a
   misprint.
4. **The formulas for $c_{k,0}$ and $c_{k,1}$.** For $k = 2, \dots, 8$ the values from (4) and (5) equal those of the
   eight-queens computation, which lists all connected flats and uses neither trees nor cycles.
5. **Nine queens on small boards.** If Theorems \ref{thm:tree} and \ref{thm:cycle} hold for $k = 9$, then
   $C_9(n) - T_9(n) - R_9(n)$ has degree at most 8. We counted $a_9(n)$ directly for $n \le 15$ and computed this
   difference exactly. A fit of the difference divided by $n^8$, for $6 \le n \le 15$, by a linear term and powers
   $n^0, \dots, n^{-3}$ gives a linear term of 0.03% of $c_{9,1}$. Without the factor $\tfrac12$ for the cycles through
   two pieces it is 42%. This is numerical evidence, not a proof.
6. **The value of $c_{9,1}$ from finite boards.** For each $n$, (5) is a finite computation without integrals. We computed
   $R_k(n)$ for $k \le 9$ and $n \le 110$ modulo eight primes just below $2^{20}$. By Lemma \ref{lem:two},
   $R_k(-n) = (-1)^k R_k(n)$, so this gives 221 consecutive values of the quasipolynomial $R_k$. For $k = 9$ their shortest
   linear recurrence has order 96, the same for every prime, and its characteristic polynomial is the product of cyclotomic polynomials
   $\Phi_1^{10}\Phi_2^{8}\Phi_3^{6}\Phi_4^{5}\Phi_5^{4}\Phi_6^{4}\Phi_7\Phi_8^{2}\Phi_9\Phi_{10}^{2}\Phi_{12}$.
   The first 192 values determine it and the other 29 satisfy it; because of the symmetry these are not 29 independent
   tests. The pole at 1 gives the value of $c_{9,1}$ found in Section 5, and the values of $c_{k,1}$ for $k \le 8$ in the
   same way. As we have no a priori bound on the order of the recurrence, this is a check and not a proof.
7. **The tables for $\gamma_8$ and $\gamma_9$.** They agree with those of [16] in every entry and every residue
   class modulo 60. Both start from the data of [9], but no code is shared.

# Remarks

**Beyond $\gamma_9$.** Theorems \ref{thm:tree} and \ref{thm:cycle} give the top two coefficients of every $C_k$. With
Theorem \ref{thm:reduction} this has a general consequence: for every $k \ge 1$, if $C_1, \dots, C_k$ are known in full,
which by itself gives $\gamma_0, \dots, \gamma_{k-1}$, then $\gamma_k$ and $\gamma_{k+1}$ follow as well. The only further
inputs are $c_{k+1,0}$, $c_{k+1,1}$ and $c_{k+2,0}$, and no larger connected contribution is needed in full. Here $k = 8$.
For $\gamma_{10}$ the theorems also give formulas for $c_{10,1}$ and $c_{11,0}$, which we have not evaluated. The one input
they do not cover is the third coefficient $c_{9,2}$ of $C_9$, to which flats of dimension 8 contribute, with
two independent cycles or more coincidences, and also the third coefficient of the tree part $T_9(n)$. For trees that
coefficient is not zero in general: for $k = 2$ it is the term $-\tfrac23 n$ of $C_2(n)$. By Lemma \ref{lem:low},
$c_{9,2}$ is a single number.

**Other pieces.** In Part III the
authors note that their subspace method could complete $\gamma_5$ and $\gamma_6$, and $\gamma_3$ for nightriders,
given the relevant volumes [5, Section 5]; Theorem \ref{thm:reduction} carries this out, through $\gamma_7$, because the connected
contributions bundle together all subspaces with the same components. The same computation for five
nightriders would give the nightrider $\gamma_4$, whose periodic part is in [6, Thm 7.3].

# Conclusion

For a fixed number $q$ of queens on a large board, the count $a_q(n)$ is now known to ten terms, for every $q$ at
once. The first four were known before; $\gamma_4, \dots, \gamma_9$ are given here. What makes this possible is that
$\gamma_i$ sees only groups of at most $i+1$ queens linked by attacks, and only the top coefficients of their counting
functions $C_k$. So a finite computation with eight queens settles $\gamma_0, \dots, \gamma_7$ for any number of queens.

The next two coefficients come from structure rather than from a larger computation. The leading coefficient of $C_k$
is a sum over trees of attack lines, and Theorem \ref{thm:cycle} expresses the second through configurations with a single
cycle. Both hold for every $k$, so no list of nine-queen configurations is needed.

The coefficients also show how the dependence on $n$ enters. $\gamma_0, \dots, \gamma_4$ do not depend on $n$; the parity
of $n$ first matters in $\gamma_5$, its residue modulo 3 in $\gamma_7$, and its residues modulo 4 and 5 in $\gamma_9$. This
determines the exact power of $\Phi_2, \dots, \Phi_5$ in the denominator of the generating function. The primitive roots of
order 6, 7 and 8 first matter in $\gamma_{11}$, and we find their contribution without knowing the rest of that coefficient. For
all of $\Phi_2, \dots, \Phi_8$, and every $q$ large enough for the factor to occur, the power is the one that Kotěšovec
conjectured.

Two questions remain open here. The first is the third coefficient of $C_k$, beginning with the number $c_{9,2}$, which is
what $\gamma_{10}$ needs. The second is Kotěšovec's formula (8) for the factors $\Phi_m$ with $m \ge 9$, where we have only an
upper bound for general $q$. The next group in his pattern is $\Phi_9, \dots, \Phi_{13}$. The method used here for
$\Phi_6$, $\Phi_7$ and $\Phi_8$ would need sharper bounds on the periods of the lower coefficients of $C_k$.

# Code and data availability

The programs and their output are on GitHub at <https://github.com/Mind37/q-queens-coefficients> and archived at
Zenodo, doi:[10.5281/zenodo.25072431](https://doi.org/10.5281/zenodo.25072431) (all versions). They comprise the derivation of Theorem \ref{thm:reduction}, the exact principal parts, the computations of
Sections 4, 5 and 7, the checks of Section 8 and the script that generates every table in this paper; together they run in
well under an hour on a laptop.
The repository also holds copies of the inputs: the connected contributions $C_1, \dots, C_8$ for queens from the
eight-queens archive [9], $C_1, \dots, C_4$ for nightriders from [10], and the exact generating functions used in
Sections 3, 7 and 8. The code is released under the MIT license and the data under CC BY 4.0.

# Author contributions and use of AI {.unnumbered}

B. Parker: the reduction to connected contributions, the eight-queens
computation, $\gamma_4, \dots, \gamma_7$, and the present proofs, programs and text. G. Arellano: started the extension to $\gamma_8$ and
$\gamma_9$; the leading coefficients of $C_9$ and $C_{10}$, the one-cycle formula with its integral form, the second coefficient of
$C_9$, and $\gamma_9$ [16].

AI systems were used throughout. The derivations, programs and tests in [16] were developed by ChatGPT under the direction of
G. Arellano. The software, computations, proofs and drafting of this paper were carried out with assistance from Anthropic Claude
Opus 5.6 and OpenAI Astra 6.3 under the direction of B. Parker. The extension to $\Phi_6$, $\Phi_7$ and $\Phi_8$ and the exact verification of
Section 3 were proposed by Astra 6.3 in a review of an earlier version of the text.

# Acknowledgments {.unnumbered}

The theory of the counting functions is that of Seth Chaiken, Christopher Hanusa and Thomas Zaslavsky, and the formulas for
small $q$ that made the checks possible are Václav Kotěšovec's and Artem Karavaev's.

# References {.unnumbered}

[1] M. Beck and T. Zaslavsky, Inside-out polytopes, *Adv. Math.* 205 (2006), 134--162.

[2] T. Bogart and K. Woods, Counting with two-level polynomials, *Electron. J. Combin.* 33(3) (2026), #P3.18.
doi:10.37236/14617.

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

[15] P. McMullen, Lattice invariant valuations on rational polytopes, *Arch. Math. (Basel)* 31 (1978/79), 509--516.

[16] G. Arellano, Counting nonattacking queens with trees and cycles, code and notes, 2026,
<https://github.com/gabrielareto/q-queens-c9>. Commit `b369ee0` ($c_{9,0}$ and $\gamma_8$) and commit `2b21652`
($c_{10,0}$, $c_{9,1}$, Theorem \ref{thm:cycle} and $\gamma_9$).

[17] E. G. Santos, Counting nonattacking chess piece placements: bishops and anassas, arXiv:2411.16492, 2024.

[18] A. D. Scott and A. D. Sokal, The repulsive lattice gas, the independent-set polynomial, and the Lovász local lemma,
*J. Stat. Phys.* 118 (2005), 1151--1261. arXiv:cond-mat/0309352.
