---
id: lipschitz-concentration-isoperimetry
title: Concentration of Lipschitz functions via isoperimetry (and via mixing)
areas: [6.7720, probability]
prereqs: [chernoff-mgf-method, subgaussian-subexponential, dirichlet-form-poincare]
confusable: [martingale-concentration]
shares_idea: [conductance-cheeger, martingale-concentration, path-coupling-dobrushin, synchronous-coupling-ula, integration-by-parts-trick, dirichlet-form-poincare]
sources: [sources/6.7720/lec21.pdf#p1, sources/6.7720/lec21.pdf#p2, sources/6.7720/lec21.pdf#p3, sources/6.7720/lec21.pdf#p4, sources/6.7720/lec21.pdf#p5, sources/6.7720/lec21.pdf#p6, sources/6.7720/lec19.pdf#p5, sources/6.7720/lec07.pdf#p5, sources/6.7720/lec09.pdf#p5, sources/6.7720/pset1.pdf#p1, sources/6.7720/pset2.pdf#p3]
---

## Statement

The move: to show a **Lipschitz function of a random point is nearly constant**, fatten the sublevel set at its median. With $A=\{f\le\mathrm{Med}f\}$ and $f$ $L$-Lipschitz, every point within distance $t/L$ of $A$ has $f\le\mathrm{Med}f+t$. An **isoperimetric inequality** says sets of measure $\frac12$ grow under fattening at least as fast as the extremal sets (half-spaces for the Gaussian), so the complement, the upper tail, is tiny. The **mixing route** reaches the same conclusions from the dynamics: a Poincare inequality bounds the variance, and a contractive coupling gives a sub-Gaussian tail.

**Theorem 1.1 (Gaussian concentration).** $X\sim N(0,I_n)$, $f$ $L$-Lipschitz in Euclidean distance:
$$\boxed{\Pr[|f(X)-\mathbb Ef(X)|\ge t]\le2\exp\Big(-\frac{t^2}{2L^2}\Big)}$$
**dimension-free**: no $n$ anywhere. For $N(0,\sigma^2I)$, replace $L$ by $L\sigma$ (Remark 1).

**Theorem 1.2 (Borell, statement only).** If $H$ is a half-space with $\gamma_n(H)=\gamma_n(A)$, then $\gamma_n(A_t)\ge\gamma_n(H_t)$ for all $t>0$, where $A_t=A+tB_2^n$ is the Minkowski enlargement.

**Theorem 2.1 (concentration under Dobrushin's condition; "bonus material", statement level).** $\mu$ on $[q]^n$ with $\max_i\sum_jR_\mu(i\to j)\le1-\delta$, $f$ Hamming-$L$-Lipschitz: $\Pr_{X\sim\mu}[f(X)\ge\mathbb E_\mu f+t]\le\exp(-\frac{\delta t^2}{L^2n})$. For a product measure $\delta=1$ and this is McDiarmid (Remark 2).

Read it as: "concentration of measure" is isoperimetry in disguise. Small boundary-to-volume ratio for every set of measure $\le\frac12$ is the same as a Cheeger-type bound, i.e. fast mixing; so a measure on which a local chain mixes fast is one on which Lipschitz functions concentrate.

## Why it works

**Theorem 1.1 from Borell (lec21 p3), around the median.** Let $A=\{x:f(x)\le\mathrm{Med}(f)\}$, so $\gamma_n(A)\ge\frac12$.
1. *Lipschitz fattening.* If $\|x-a\|\le t/L$ with $a\in A$, then $f(x)\le f(a)+t\le\mathrm{Med}f+t$. So $A_{t/L}\subseteq\{f\le\mathrm{Med}f+t\}$ and $\Pr[f-\mathrm{Med}f\ge t]\le1-\gamma_n(A_{t/L})$.
2. *Isoperimetry.* $\gamma_n(A_{t/L})\ge\gamma_n(H_{t/L})$ with $H=\{\langle x,v\rangle\le s\}$ of the same measure; since $\gamma_n(A)\ge\frac12$ one may take $s\ge0$, and $s=0$ is the worst case.
3. *One-dimensional Gaussian tail.* By rotation invariance $1-\gamma_n(H_{t/L})=\Pr_{g\sim N(0,1)}[g\ge t/L]\le e^{-t^2/2L^2}$.

This gives the one-sided bound around the median with constant 1. The two-sided bound around the mean with constant 2 needs a separate argument (Maurey-Pisier's interpolation proof, named on p2, not given) or a **median-to-mean step** that costs constants: $|\mathrm{Med}X-\mathbb EX|\le\sqrt{\mathrm{Var}X}$ (pset1 Ex2; proof sketch, taught directly: the median minimizes $c\mapsto\mathbb E|X-c|$, so $|\mathbb EX-\mathrm{Med}X|\le\mathbb E|X-\mathrm{Med}X|\le\mathbb E|X-\mathbb EX|\le\sqrt{\mathrm{Var}X}$), and the median tail itself bounds $\mathrm{Var}f\lesssim L^2$.

**Infinitesimal isoperimetry (lec21 p2-3).** Differentiating Borell at $t=0$: the Gaussian surface area $\gamma_n(\partial A)=\lim_{\epsilon\to0}\frac{\gamma_n(A_\epsilon)-\gamma_n(A)}\epsilon$ satisfies
$$\inf_{0<\gamma_n(A)\le1/2}\frac{\gamma_n(\partial A)}{\gamma_n(A)}\ge\inf_{s\le0}\frac{\Phi'(s)}{\Phi(s)}=\frac{\Phi'(0)}{\Phi(0)}=\sqrt{2/\pi},$$
a dimension-independent Cheeger constant for the Gaussian, which the notes tie to the convergence rate of Langevin dynamics ([[langevin-discretization]]).

**The mixing route (lec21 p1, p4-5).**
- *Variance from Poincare:* $\mathrm{Var}_\mu f\le\frac1\gamma\mathcal E_P(f,f)\le\frac{L^2}{2\gamma}$ for $f$ changing by $\le L$ per transition; for the hypercube this is Efron-Stein, $\mathrm{Var}f\le\frac{nL^2}{4}$ ([[dirichlet-form-poincare]]).
- *Tails from contraction (theme of Thm 2.1; full proof is stretch).* Take the exchangeable pair $X\sim\mu$, $X'$ = one Glauber step from $X$ (exchangeable because the chain is reversible). Set $F(x,x')=\sum_{k\ge0}(P^kf(x)-P^kf(x'))=g(x)-g(x')$ with $g=\sum_kP^kf$ solving the Poisson equation $(\mathrm{Id}-P)g=f$ for centered $f$. The Hamming-contractive coupling $\mathbb E[d_H(X_{k+1},X'_{k+1})\mid X_k,X_k']\le(1-\frac\delta n)d_H(X_k,X_k')$ ([[path-coupling-dobrushin]]) makes the series converge and bounds $v(x)=\frac12\mathbb E[(f(X)-f(X'))F(X,X')\mid X=x]\le\frac{L^2}{2}\sum_k(1-\frac\delta n)^k=\frac{L^2n}{2\delta}$. Stein's exchangeable-pairs lemma (Thm 2.2) then gives $\psi'(s)\le\frac{L^2n}{2\delta}|s|$ for the CGF, so $\psi(s)\le\frac{L^2n}{2\delta}\cdot\frac{s^2}2$, and Chernoff gives the tail ([[chernoff-mgf-method]]). The variance proxy is $L^2n/(2\delta)$ ([[subgaussian-subexponential]]).
- *Gaussian case by coupling (lec21 p5):* run Langevin dynamics from two points with the same Brownian motion; strong convexity of the log-density contracts squared distance, giving an alternative proof of Thm 1.1 ([[synchronous-coupling-ula]]).

## Variants and scaling up

- **Which metric:** McDiarmid is Hamming-Lipschitz under a product measure and gives variance proxy $\sim L^2n$; Gaussian concentration is Euclidean-Lipschitz and dimension-free (lec09 Remark 5). For a sum $\sum_ix_i$ with $x\sim N(0,I)$, the Euclidean Lipschitz constant is $\sqrt n$, so both give $\sqrt n$ fluctuations; for $\|x\|_2$ the Euclidean constant is 1, which gives the thin shell with $O(1)$ fluctuations at once.
- **Dependent coordinates:** Thm 2.1 needs only Dobrushin's condition, not independence; general principle (lec21 p5): a reversible chain with a contractive coupling in a metric $d$ gives sub-Gaussian tails for $d$-Lipschitz functions.
- **Concentration is weaker than mixing:** a measure can concentrate well while natural chains are not even connected (lec21 p2).
- **Log-Sobolev and transport-entropy inequalities** give the sub-Gaussian tail directly from the dynamics; named only (lec21 refs [GL10, Mar19, ELL17]).

## Recognition

- A maximum, norm, optimum value or other non-linear function of a Gaussian vector or matrix: check its Euclidean Lipschitz constant, then Thm 1.1.
- "Dimension-free" or "fluctuations $O(1)$ regardless of $n$": Gaussian concentration.
- Discrete dependent measure (Ising at high temperature, hardcore below threshold) and a Hamming-Lipschitz statistic: Dobrushin plus Thm 2.1.
- Only a variance bound is needed and a spectral gap is known: Poincare, $\mathrm{Var}\le L^2/(2\gamma)$.
- Median vs mean: $|\mathrm{Med}-\mathbb E|\le\sqrt{\mathrm{Var}}$.

## Applications

- **Gaussian concentration from Borell** (Thm 1.1, Thm 1.2, Def 1-3; sources/6.7720/lec21.pdf#p2, #p3).
- **Gaussian isoperimetric constant $\sqrt{2/\pi}$** and its link to Langevin (sources/6.7720/lec21.pdf#p3).
- **Mixing implies concentration**: Poincare variance bound, Efron-Stein, and the level-set heuristic via conductance (sources/6.7720/lec21.pdf#p1, #p2; [[conductance-cheeger]]).
- **Dobrushin implies sub-Gaussian tails** (Thm 2.1-2.2, proof by exchangeable pairs; sources/6.7720/lec21.pdf#p3, #p4, #p5, #p6). $\delta=1$ recovers McDiarmid (sources/6.7720/lec21.pdf#p4; sources/6.7720/lec09.pdf#p5; [[martingale-concentration]]).
- **High-temperature Curie-Weiss:** for $\beta<1$ the magnetization $\langle\sigma,\mathbf1\rangle$ is unimodal and $O(\sqrt n)$-sub-Gaussian, like for $\mathrm{Unif}\{\pm1\}^n$; this is the same regime where Glauber mixes in $O(n\log n)$ (sources/6.7720/lec19.pdf#p5, Remark 2; sources/6.7720/lec21.pdf#p1).
- **SK ground-state energy concentrates:** $Y=\max_\varphi H(\varphi)$ is a Lipschitz function of the Gaussian matrix, giving $\Pr[|Y-\mathbb EY|\ge\gamma n]\le2e^{-\gamma^2n/2}$, much more useful than the union-bound tail (lec07 Remark 3; sources/6.7720/lec07.pdf#p5).
- **Median vs mean** [pset]: $|\mathrm{Med}X-\mathbb EX|\le\sqrt{\mathrm{Var}X}$ (pset1 Ex2; sources/6.7720/pset1.pdf#p1; no official solution).
- **JL by another route** [pset]: $X\mapsto\|Xv\|_2$ is $\|v\|_2$-Lipschitz in $X$ (Frobenius), so the norm concentration in pset2 Ex4 also follows from Thm 1.1 (sources/6.7720/pset2.pdf#p3; the result is homed in [[subgaussian-subexponential]]).

Note (errata, lec21): Thm 2.2's first bullet prints $F(x,x')=F(x',x)$ (symmetric); the proof needs, and p5 says, antisymmetric $F(x,x')=-F(x',x)$. App. A p6 writes "integrating yields $\psi'(s)\le Cs^2/2$"; it should be $\psi(s)\le Cs^2/2$. p1's $\mathrm{Var}_\mu f\le L/\gamma$ should be $L^2/(2\gamma)$.

## Facets

- statement
- derivation
- recognition
- applications
- lipschitz-wrt-metric
- minkowski-enlargement
- median-sublevel-set-fattening
- borell-half-spaces-extremal
- gaussian-surface-area-sqrt-2-over-pi
- median-vs-mean
- dimension-free
- poincare-variance-bound
- efron-stein
- isoperimetry-level-set-heuristic
- exchangeable-pairs-mgf-ode-stretch
- F-solves-poisson-equation
- dobrushin-subgaussian
- mcdiarmid-as-delta-1

## Miss notes

<!-- lg.py and Claude append short notes here about what went wrong in reviews. -->
