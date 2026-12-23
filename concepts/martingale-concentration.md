---
id: martingale-concentration
title: Doob martingales and Azuma-Hoeffding (bounded differences, McDiarmid)
areas: [6.7720, probability]
prereqs: [chernoff-mgf-method]
confusable: [lipschitz-concentration-isoperimetry, chernoff-mgf-method]
shares_idea: [coupling-method, sgd-analysis, lipschitz-concentration-isoperimetry]
sources: [sources/6.7720/lec09.pdf#p1, sources/6.7720/lec09.pdf#p2, sources/6.7720/lec09.pdf#p3, sources/6.7720/lec09.pdf#p4, sources/6.7720/lec09.pdf#p5, sources/6.7720/lec09.pdf#p6, sources/6.7720/lec09.pdf#p7, sources/6.7720/lec09.pdf#p8, sources/6.7720/lec11.pdf#p1, sources/6.7720/lec11.pdf#p2, sources/6.7720/lec11.pdf#p3, sources/6.7720/lec11.pdf#p4, sources/6.7720/pset3.pdf#p2, sources/6.7720/pset3.pdf#p3, sources/6.7720/lec12.pdf#p4, sources/6.7720/lec13.pdf#p2, sources/6.7720/lec21.pdf#p4, sources/6.7220/lec19-stochastic-gradient-and-subgradient-methods.pdf#p4]
---

## Statement

The move: to concentrate a **complicated function** $f(X_1,\dots,X_n)$ of independent inputs (chromatic number, TSP length, LCS) without knowing its mean, reveal the inputs one block at a time and track Bob's best guess, the **Doob martingale** $Y_k=\mathbb E[f\mid X_1,\dots,X_k]$. It runs from $Y_0=\mathbb Ef$ to $Y_n=f$. Bound each increment (worst case by bounded differences, or in expectation by coupling the still-hidden inputs), then apply Azuma.

**First layer: martingales (lec09 Def 1).** $\{Y_n\}$ is a martingale w.r.t. $\{X_n\}$ if $\mathbb E|Y_n|<\infty$, $Y_n$ is a function of $X_0,\dots,X_n$, and $\mathbb E[Y_{n+1}\mid X_0,\dots,X_n]=Y_n$: the next increment is unbiased given the past. Not the same as a Markov chain: a betting strategy $W_n=W_{n-1}+f_n(X_0..X_{n-1})X_n$ is a martingale but not Markov; a biased walk on $\mathbb Z$ is Markov but not a martingale (Remark 1).

**Lemma 1.1 (Doob).** $Y_k=\mathbb E_\mu[f(X)\mid X_1,\dots,X_k]$ is a martingale, by the tower property: $\mathbb E[Y_{k+1}\mid X_{\le k}]=\mathbb E[\mathbb E[f\mid X_{\le k+1}]\mid X_{\le k}]=\mathbb E[f\mid X_{\le k}]$.

**Theorem 2.2 (Azuma-Hoeffding).** If $|Y_k-Y_{k-1}|\le c_k$ a.s., then
$$\boxed{\Pr[Y_n-Y_0\ge t]\le\exp\Big(-\frac{t^2}{2\sum_{k=1}^nc_k^2}\Big)}$$

**Theorem 3.1 (McDiarmid).** $X_1,\dots,X_n$ independent, $|f(x)-f(y)|\le L\cdot\#\{i:x_i\ne y_i\}$ (Hamming-Lipschitz): $\Pr[f(X)-\mathbb Ef(X)\ge t]\le\exp(-\frac{t^2}{2L^2n})$. With bounded differences $|f(x)-f(y)|\le\sum_ic_i\mathbb 1[x_i\ne y_i]$, replace $L^2n$ by $\sum_ic_i^2$; the constant improves to $\exp(-\frac{2t^2}{\sum c_i^2})$ (Remark 4).

Read it as: Hoeffding for sums, generalized to any function that no single input can move much. The filtration is a modelling choice: fewer, coarser inputs (each still moving $f$ by $O(1)$) give a smaller $\sum c_k^2$.

## Why it works

**Orthogonal increments (Lemma 2.1, lec09 p4).** $\mathbb EY_n=\mathbb EY_0$, and $\mathbb E(Y_n-Y_0)^2=\sum_k\mathbb E(Y_k-Y_{k-1})^2$: for $k<\ell$, condition on $X_{\le k}$, pull out $(Y_k-Y_{k-1})$, and $\mathbb E[Y_\ell-Y_{\ell-1}\mid X_{\le k}]=0$. The variance version of what Azuma does with MGFs.

**Azuma: peel one increment at a time (lec09 p5).** For $s>0$, write $\Delta_n=Y_n-Y_{n-1}$:
$$\mathbb E[e^{s(Y_n-Y_0)}\mid X_{\le n-1}]=e^{s(Y_{n-1}-Y_0)}\,\mathbb E[e^{s\Delta_n}\mid X_{\le n-1}]\le e^{s(Y_{n-1}-Y_0)}e^{c_n^2s^2/2},$$
because $Y_{n-1}-Y_0$ is known at time $n-1$, and $\Delta_n$ is conditionally mean-zero and in $[-c_n,c_n]$ (conditional Hoeffding's lemma, range $2c_n$, so $(\frac{2c_n}2)^2=c_n^2$). Take expectations and induct: $\mathbb Ee^{s(Y_n-Y_0)}\le e^{s^2\sum c_k^2/2}$. Then Markov and optimize, as in [[chernoff-mgf-method]]: independence is replaced by the martingale property, used one step at a time.

**McDiarmid from Azuma (lec09 p6).** Use the Doob martingale of $f$. For the increment bound (filled in): with $X_k'$ an independent copy of $X_k$ and the hidden coordinates $X_{>k}$ integrated out,
$$Y_k-Y_{k-1}=\mathbb E_{X_{>k},X_k'}\big[f(X_{<k},X_k,X_{>k})-f(X_{<k},X_k',X_{>k})\big],$$
by independence (the conditional law of $X_{>k}$ does not depend on $X_{\le k}$). The two arguments differ only in coordinate $k$, so $|Y_k-Y_{k-1}|\le c_k$. Sharp constant (stated in Remark 4, not proved; optional depth: Boucheron-Lugosi-Massart Thm 6.2): given $X_{<k}$, $Y_k$ ranges over an interval of length $c_k$ (as $X_k$ varies), so Hoeffding's lemma gives $c_k^2/8$ instead of $c_k^2/2$, hence $e^{-2t^2/\sum c_k^2}$.

**Refined increments by coupling (lec11 Cor 3.2).** Instead of a worst-case $c_k$, bound $|Y_k-Y_{k-1}|$ by the *expected* effect of input $k$ on $f$, coupling the hidden inputs identically in the two conditional expectations: $|Y_k-Y_{k-1}|\le\sup_{p_k'}\mathbb E_{X_{>k}}|f(\dots,p_k,\dots)-f(\dots,p_k',\dots)|$. If one input typically matters little because many later inputs will "cover" for it, $c_k$ shrinks. This is the edge to [[coupling-method]].

## Variants and scaling up

- **Doob martingale examples (lec09 §1):** balls in bins (empty-bin count, indicators negatively correlated); edge exposure ($\binom n2$ steps) and vertex exposure ($n$ steps) in random graphs; gambling $W_n$; Galton-Watson $Z_\ell/\mu^\ell$; second-moment martingale $(\sum_kX_k)^2-\sigma^2n$.
- **Conditionally sub-Gaussian or sub-exponential increments**: same proof (Remark 3; [[subgaussian-subexponential]]).
- **Super/submartingales** satisfy the one-sided Azuma bound (lec10 §3; [[optional-stopping]]).
- **Measure-theoretic version (lec09 App. A):** filtration $\mathcal F_0\subseteq\mathcal F_1\subseteq\dots$, adapted $Y_n$, $\mathbb E[Y_n\mid\mathcal F_{n-1}]=Y_{n-1}$; on $\{\pm1\}^n$, $\mathcal F_k$ is the partition into subcubes fixing the first $k$ coordinates. Vocab only.
- **Other notions of Lipschitz**: Gaussian concentration is for Euclidean-Lipschitz $f$ of a Gaussian vector, dimension-free (lec09 Remark 5); for dependent coordinates under Dobrushin's condition, lec21 Thm 2.1 gives $\exp(-\delta t^2/(L^2n))$ and recovers McDiarmid at $\delta=1$ (lec21 Remark 2). See [[lipschitz-concentration-isoperimetry]].
- **Lossy for nonlinear functions** (Remark 6): for triangle counts in $G(n,p)$ each edge moves the count by up to $n-2$ over $\binom n2$ inputs, so McDiarmid is meaningful only for $p\gg n^{-1/3}$; Janson's inequality does better (lec13 p2-3, trimmed lecture, stretch).

## Recognition

- "Show $f(\text{random input})$ concentrates" with $f$ hard to compute (NP-hard, or defined by an optimization) but stable under changing one input.
- Independent inputs plus bounded differences: McDiarmid in one line. Count the inputs carefully; regroup them (vertex exposure, blocks) if each group still moves $f$ by $O(1)$.
- A worst-case Lipschitz constant that is far too pessimistic because typically one input barely matters: refined (expected-effect) increments.
- Adapted process with bounded or controlled increments, not independent (betting, SGD noise): Azuma directly.

## Applications

- **Doob construction and examples** (Lemma 1.1, Lemma 2.1; sources/6.7720/lec09.pdf#p1, #p2, #p3, #p4).
- **Azuma-Hoeffding and McDiarmid** (Thm 2.2, Thm 3.1, Remarks 4-6; sources/6.7720/lec09.pdf#p4, #p5, #p6).
- **Chromatic number of $G(n,p)$, $p$ constant (Thm 4.2):** $\chi$ is 1-Lipschitz under adding or removing one edge, but edge exposure has $\binom n2$ inputs, giving only $e^{-O(\epsilon^2/\log^2n)}$ (with $\mathbb E\chi\gtrsim n/\log n$, Fact 4.1). Vertex exposure: $E_t$ = edges from $v_t$ to earlier vertices, $n$ independent inputs, and changing $E_t$ moves $\chi$ by at most 1 (give $v_t$ a fresh colour), so $\Pr[\chi\notin(1\pm\epsilon)\mathbb E\chi]\le2e^{-\Omega_p(\epsilon^2n/\log^2n)}$ (sources/6.7720/lec09.pdf#p6, #p7).
- **Random function, worked** [pset]: $f:[n]\to[n]$ uniform, $L_n$ = number of values not hit. Changing one $f(x)$ changes $L_n$ by at most 1, so McDiarmid with $L=1$ over $n$ inputs gives $\Pr[|L_n-n(1-\frac1n)^n|\ge t\sqrt n]\le2e^{-t^2/2}$, where $\mathbb EL_n=n(1-\frac1n)^n\approx n/e$: the count of empty bins is $n/e\pm O(\sqrt n)$ (pset3 Ex2; sources/6.7720/pset3.pdf#p2; no official solution; this is the balls-in-bins example of lec09 p2 with $m=n$).
- **Longest common subsequence** [pset]: $L_n=\mathrm{LCS}(x,y)$ for fixed $x$, $y\sim\mathrm{Unif}(\Sigma^n)$ is 1-Lipschitz in each $y_i$; with $\mathbb EL_n\ge n/q$, $\Pr[L_n=(1\pm n^{-1/4})\mathbb EL_n]\ge1-e^{-\Omega(\sqrt n)}$ (pset3 Ex3; sources/6.7720/pset3.pdf#p2, #p3; no official solution).
- **Stochastic Euclidean TSP (lec11):** $n$ uniform points in $[0,1]^d$.
  - Plain McDiarmid: OPT is $2\sqrt d$-Lipschitz per point, giving $2e^{-t^2/8dn}$, an $O(\sqrt n)$ window (p3).
  - Refinement (Thm 1.2, Rhee-Talagrand): Lemma 3.1, $\mathrm{OPT}(P)\le\mathrm{OPT}(P\cup\{p\})\le\mathrm{OPT}(P)+2\,\mathrm{dist}(p,P)$; Prop 2.2, $\mathbb E\,\mathrm{dist}(p,P)\asymp m^{-1/d}$ for $m$ uniform points (layer cake and ball volumes); coupling the unrevealed points gives $c_k=\min\{2\sqrt d,O_d(1)(n-k)^{-1/d}\}$ (Cor 3.2), so $\sum c_k^2=O(\log n)$ for $d=2$ (harmonic sum) and $O_d(n^{1-2/d})$ for $d>2$.
  - Background: $\mathbb E[\mathrm{OPT}]\asymp n^{1-1/d}$ (nearest-neighbour lower bound; grid/snake tour upper bound; Thm 2.1), so the fluctuations are much smaller than the mean (sources/6.7720/lec11.pdf#p1, #p2, #p3, #p4).
- **Stretch (trimmed lectures):** independence number of $G(n,d/n)$ by block exposure, Azuma per block, which pins down $\mathbb E\beta$ together with Paley-Zygmund (sources/6.7720/lec12.pdf#p4); McDiarmid is lossy for triangle counts, $p\gg n^{-1/3}$ only (sources/6.7720/lec13.pdf#p2).
- **SGD noise as martingale differences**: 6.7220's SGD analysis uses only $\mathbb E[g_t\mid x_t]=\nabla f(x_t)$, in expectation (sources/6.7220/lec19-stochastic-gradient-and-subgradient-methods.pdf#p4). The high-probability version applies Azuma (or Freedman) to $\sum_t\langle g_t-\nabla f(x_t),x_t-x^*\rangle$, a martingale (taught directly; not in the notes). See [[sgd-analysis]].

Note (errata): lec11 Cor 3.2 proof writes $\sup_{p'_{k+1}}$ where $\sup_{p'_k}$ is meant; the $C(n,d)$ display on p4 is garbled (the intended values are $O(\log n)$ for $d=2$ and $O_d(n^{1-2/d})$ for $d>2$). lec09's second-moment martingale $(\sum_{k=0}^nX_k)^2-\sigma^2n$ has mean $\sigma^2$, not 0 (harmless offset; it is still a martingale). pset3 Ex3(b) prints the failure probability as $\exp(-O(\sqrt n))$; $\exp(-\Omega(\sqrt n))$ is meant.

### From 6.7720 (lec12, lec13):

- **Block-exposure Doob martingale with a restricted optimum (lec12 Claim 2.3):** for independent sets in $G(n,d/n)$, the restricted optimum $\beta(G)$ (one vertex per block of the partition; see [[second-moment-method]]) changes by $\le1$ when the edges at one block change, so exposing the $n_0=n/L$ blocks gives Azuma concentration of the form $\exp(-\Theta_d(\epsilon^2 n))$, which upgrades an exponentially small second-moment success probability to $1-o(1)$ (sources: sources/6.7720/lec12.pdf#p3, #p4).
- Baseline that [[janson-inequality]] beats: McDiarmid for triangle counts is vacuous below $p\approx n^{-1/3}$ because each edge is $(n-2)$-Lipschitz (sources/6.7720/lec13.pdf#p2).

## Facets

- statement
- derivation
- recognition
- applications
- martingale-definition
- tower-property
- doob-martingale-construction
- exposure-filtrations
- coarser-filtration-fewer-inputs
- martingale-vs-markov
- orthogonal-increments
- conditional-hoeffding-peeling
- azuma-statement
- bounded-differences-to-increments
- mcdiarmid-constant
- refined-increments-by-coupling
- nearest-neighbour-distance
- harmonic-sum-gives-log-n
- concentration-pins-expectation
- lossy-for-nonlinear
- measure-theoretic-filtration

## Miss notes

<!-- lg.py and Claude append short notes here about what went wrong in reviews. -->
- 2026-12-21 (core, recognition): Empty bins: saw independence breaks, indicators negatively correlated, guessed the bound still holds; no proof route offered (no bounded differences / Doob)
- 2026-12-23 (core, doob-martingale-construction): Narrowing 1: identified ball placements as the independent inputs; wrote Z as the count of NONempty bins (complement slip); fell back to Var(Z). Elapsed time includes a 2-day break, ignore
- 2026-12-23 (core, doob-martingale-construction): Narrowing 2: M_0, M_n and mean-zero step right (stated unconditionally); no size bound or product step; asked why D_k not independent if M is Markov (conflated Markov with independent increments)
- 2026-12-23 (core, conditional-hoeffding-peeling): Narrowing 3: |D_k|<=1 by moving one ball with the rest fixed (coupling) unaided; saw only D_n is random given first n-1 balls; stuck on removing the conditioning (tower property)
- 2026-12-23 (core, conditional-hoeffding-peeling): Uniform bound over pasts, tower and induction to e^{ns^2/2} done himself after the narrowing. Practice, not a check. Stopped at exp(ns^2/2 - st) without choosing s
- 2026-12-23 (core, optimize-s): Close: inverted the vertex (s = n/4t instead of t/n), no sanity check in t; skipped the general statement
- 2026-12-23 (core, statement): Close retry: s=t/n, exp(-t^2/2n), sqrt n typical all right; but said the differences must be INDEPENDENT of the past (needs only conditional mean zero + uniform bound). Told the general theorem
