---
id: krylov-polynomial-argument
title: The Krylov polynomial argument: an optimal n-step Krylov method beats every degree-n residual polynomial (why sqrt(kappa))
areas: [18.335]
prereqs: [conditioning-condition-number, min-max-rayleigh, trapezoid-aliasing-chebyshev, power-inverse-rayleigh-iteration]
confusable: [gd-quadratic-stability]
shares_idea: [gd-quadratic-stability, momentum-heavy-ball, nesterov-acceleration, chebyshev-acceleration, spectral-contraction, eigenvalue-perturbation-nonnormality, spectral-bias, anderson-acceleration, vector-extrapolation, power-inverse-rayleigh-iteration, fe-interpolation-error-estimates, descent-lemma-rate-hierarchy, stationary-iterations-splitting]
sources: [sources/18.335/course-pages.txt#lec20, sources/18.335/course-pages.txt#lec22, sources/18.335/exam08.pdf#p1, sources/18.335/exam08.pdf#p2, sources/18.335/exam08sol.pdf#p2, sources/18.335/exam13.pdf#p1, sources/18.335/exam13sol.pdf#p1, sources/18.335/github-fall2025/notes/Fall_18.335_Lecture17.pdf#p7, sources/18.335/github-fall2025/notes/Fall_18.335_Lecture17.pdf#p8, sources/18.335/github-fall2025/notes/Fall_18.335_Lecture17.pdf#p9, sources/18.335/github-fall2025/notes/Fall_18.335_Lecture18.pdf#p5, sources/18.335/github-fall2025/notes/Fall_18.335_Lecture18.pdf#p7, sources/18.335/github-fall2025/notes/Fall_18.335_Lecture18.pdf#p8, sources/18.335/github-fall2025/notes/Fall_18.335_Lecture18.pdf#p9, sources/18.335/github-fall2025/notes/Fall_18.335_Lecture18.pdf#p10, sources/18.335/github-fall2025/notes/Fall_18.335_Lecture18.pdf#p11, sources/18.335/github-fall2025/notes/Fall_18.335_Lecture15.pdf#p4, sources/18.335/github-fall2025/notes/Fall_18.335_Lecture15.pdf#p5, sources/18.335/github-fall2025/notes/Fall_18.335_Lecture15.pdf#p6, sources/18.335/github-fall2025/notes/painless-conjugate-gradient.pdf#p41, sources/18.335/github-fall2025/notes/painless-conjugate-gradient.pdf#p42, sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh3.ipynb#cell8]
---

## Statement

The move: any iterate in $x_0+\mathcal K_k(A,r_0)$ has error $e_k=q(A)e_0$ and residual $r_k=q(A)r_0$ for a polynomial $q$ of degree $\le k$ with $q(0)=1$ (a **residual polynomial**). If the method is *optimal* over the Krylov space in some norm, its error is no worse than that of **any** residual polynomial you care to write down. So a convergence proof becomes a polynomial approximation problem on the spectrum: find $q$ with $q(0)=1$ that is small on the eigenvalues, plug it in.

$$\boxed{\frac{\|r_k\|_2}{\|r_0\|_2}\le\kappa_2(V)\min_{\substack{q\in\mathcal P_k\\q(0)=1}}\max_i|q(\lambda_i)|\ \ (\text{GMRES},\ A=V\Lambda V^{-1}),\qquad\frac{\|e_k\|_A}{\|e_0\|_A}\le\min_{q(0)=1}\max_{\lambda\in[\lambda_{min},\lambda_{max}]}|q(\lambda)|\le2\Big(\frac{\sqrt\kappa-1}{\sqrt\kappa+1}\Big)^k\ \ (\text{CG})}$$

so CG needs $k=O(\sqrt\kappa\log\frac1\varepsilon)$ steps, while steepest descent / optimally damped Richardson, stuck with the one-root polynomial $(1-\omega\lambda)^k$, need $O(\kappa\log\frac1\varepsilon)$ (F25 Lecture18#p5, #p9).

Read it as: $\kappa$ vs $\sqrt\kappa$ is "one root repeated $k$ times" vs "$k$ free roots placed optimally". The bound only sees where the eigenvalues are: clusters and outliers are cheap (put roots there), eigenvalues spread uniformly are the worst case, which is why "Krylov methods improve the condition number as they go" and $\kappa$ bounds are pessimistic (course-pages.txt#lec20, #lec22).

## Why it works

**1. Iterates are polynomials** (Lecture17#p7). $x_k=x_0+p_{k-1}(A)r_0$, so $r_k=b-Ax_k=(I-Ap_{k-1}(A))r_0=q_k(A)r_0$ with $q_k(\lambda)=1-\lambda p_{k-1}(\lambda)$, $q_k(0)=1$, and $e_k=x_k-x_*=q_k(A)e_0$ (since $r=-Ae$ and polynomials in $A$ commute). As $p_{k-1}$ ranges over $\mathcal P_{k-1}$, $q_k$ ranges over all residual polynomials of degree $\le k$.

**2. Optimality turns "the method's error" into "min over polynomials".** GMRES minimises $\|r_k\|_2$ over $x_0+\mathcal K_k$, so $\|r_k\|=\min_{q(0)=1}\|q(A)r_0\|$. CG minimises $\|e_k\|_A$ ($f(x_k)=\min_{x_0+\mathcal K_k}f$, Lecture18#p7), so $\|e_k\|_A=\min_{q(0)=1}\|q(A)e_0\|_A$.

**3. Diagonalise.** GMRES: $q(A)=Vq(\Lambda)V^{-1}$, so $\|q(A)r_0\|\le\|V\|\|V^{-1}\|\max_i|q(\lambda_i)|\|r_0\|$ (Lecture17#p7; Kelley Thm 3.1, SIAMFANLCh3.ipynb#cell8). The factor $\kappa(V)$ favours near-normal $A$ (course-pages.txt#lec20). CG ($A=A^*\succ0$, orthonormal eigenbasis, $e_0=\sum c_iv_i$): $\|q(A)e_0\|_A^2=\sum_i\lambda_iq(\lambda_i)^2c_i^2\le\max_i q(\lambda_i)^2\,\|e_0\|_A^2$: no $\kappa(V)$, and the bound is attained for a worst-case $e_0$. Define $E_k(A)=\min_{q(0)=1}\max_i|q(\lambda_i)|$ (Lecture18#p8).

**4. Relax to an interval and use Chebyshev.** $E_k\le\min_{q(0)=1}\max_{\lambda\in[\lambda_1,\lambda_n]}|q(\lambda)|$. The affine map $t(\lambda)=\frac{\lambda_n+\lambda_1-2\lambda}{\lambda_n-\lambda_1}$ sends $[\lambda_1,\lambda_n]\to[-1,1]$ and $0\mapsto\gamma=\frac{\kappa+1}{\kappa-1}>1$. Take
$$q^\star(\lambda)=\frac{T_k(t(\lambda))}{T_k(\gamma)},\qquad\max_{[\lambda_1,\lambda_n]}|q^\star|=\frac1{T_k(\gamma)}$$
since $|T_k|\le1$ on $[-1,1]$ (Lecture18#p8-p9; the same polynomial is Shewchuk's $P_i$, painless-conjugate-gradient.pdf#p41-p42, eqs. (51)-(52)). It is the exact minimiser (taught directly): $q^\star$ attains $\pm1/T_k(\gamma)$ with alternating signs at the $k+1$ extrema of $T_k$; if some $q$ with $q(0)=1$ had smaller max, $q^\star-q$ would alternate in sign at those $k+1$ points, so have $k$ roots in the interval, plus a root at $0$: $k+1$ roots for degree $\le k$, so $q=q^\star$.

**5. Evaluate $T_k(\gamma)$.** For $|x|\ge1$, $T_k(x)=\frac12[(x+\sqrt{x^2-1})^k+(x+\sqrt{x^2-1})^{-k}]$ (Lecture18#p8). With $x=\frac{\kappa+1}{\kappa-1}$: $\sqrt{x^2-1}=\frac{2\sqrt\kappa}{\kappa-1}$ and $x+\sqrt{x^2-1}=\frac{(\sqrt\kappa+1)^2}{(\sqrt\kappa-1)(\sqrt\kappa+1)}=\frac{\sqrt\kappa+1}{\sqrt\kappa-1}$. Dropping the second term, $\frac1{T_k(\gamma)}\le2\big(\frac{\sqrt\kappa-1}{\sqrt\kappa+1}\big)^k\approx2e^{-2k/\sqrt\kappa}$ for $\kappa\gg1$, so $\|e_k\|_A\le\varepsilon\|e_0\|_A$ once $k\ge\frac{\sqrt\kappa}2\log\frac2\varepsilon$ (Lecture18#p9).

**6. The GD/Richardson comparison.** A stationary method with fixed step uses the *fixed* polynomial $(1-\alpha\lambda)^k$; $\min_\alpha\max_i|1-\alpha\lambda_i|=\frac{\lambda_n-\lambda_1}{\lambda_n+\lambda_1}=\frac{\kappa-1}{\kappa+1}$ gives $\|e_k\|_A\le(\frac{\kappa-1}{\kappa+1})^k\|e_0\|_A$, i.e. $O(\kappa\log\frac1\varepsilon)$ steps; exact line search (steepest descent) is at least as good per step as the best fixed $\alpha$, which is how F25 proves the same bound for SD (Lecture18#p5). The power method is the fixed polynomial $z^k$ (monic), and Kaniel-Paige's gain over it is again a Chebyshev polynomial ([[arnoldi-lanczos]]; Lecture15#p4-p6).

## Variants and scaling up

- **Distinct eigenvalues** (Lecture18#p10): $q(\lambda)=\prod_{j=1}^d(1-\lambda/\mu_j)$ over the $d$ distinct eigenvalues vanishes on the spectrum, so CG/GMRES (diagonalisable $A$) are exact after $d$ steps; "exact in $m$ steps" is the useless special case (course-pages.txt#lec22). From the $b$ side: if $b$ is a combination of $d$ eigenvectors with distinct eigenvalues, $\dim\mathcal K$ never exceeds $d$ and GMRES breaks down with the exact solution at step $d$ (exam13 P1(b)).
- **$k$ large outliers** (Lecture18#p10; eigenvalues ascending $0<\lambda_1\le\dots\le\lambda_n$, outliers $\lambda_{n-k+1..n}$): take $q(\lambda)=\big(1-\frac{2\lambda}{\lambda_1+\lambda_{n-k}}\big)\prod_{i=n-k+1}^n(1-\lambda/\lambda_i)$, degree $k+1$. On $[\lambda_1,\lambda_{n-k}]$ each outlier factor lies in $[0,1)$ and the linear factor is at most $\frac{\lambda_{n-k}-\lambda_1}{\lambda_{n-k}+\lambda_1}$ in size; on the outliers $q=0$. So $\|x_{k+1}-x_*\|_A\le\frac{\lambda_{n-k}-\lambda_1}{\lambda_{n-k}+\lambda_1}\|x_0-x_*\|_A$: each outlier costs one step. Combined with Chebyshev on the bulk: $k$ extra steps then the rate of $\kappa_{bulk}=\lambda_{n-k}/\lambda_1$.
- **Clusters** (Lecture18#p10 figure; course-pages.txt#lec20): put a root in each cluster; a few roots buy small $|q|$ on all of them, giving **superlinear convergence**.
- **Singular PSD with $b\in\mathrm{Ran}A$** (exam08 P3(b)): the polynomial only has to be small on the *nonzero* eigenvalues, so the rate is set by $\sqrt{\lambda_m/\lambda_{k+1}}$, the condition number restricted to the range ("it can't be $\kappa(A)$ since that is infinite").
- **Disks** (Zarantonello, Lecture17#p8): for $\gamma\notin B(0,\rho)$, $\min_{p(\gamma)=1}\max_{B(0,\rho)}|p|=(\rho/|\gamma|)^k$, attained by $(\lambda/\gamma)^k$. Shifting: eigenvalues in $B(c,\rho)$, $\rho<|c|$, give $E_k\le(\rho/|c|)^k$, via $q(\lambda)=(1-\lambda/c)^k$. For HPD $A$ this only gives $\approx(\frac{\kappa-1}{\kappa+1})^k$: "CG has better rate" (the interval beats the disk). Kelley's worked example: $\kappa(V)=100$, eigenvalues in a disk of radius $0.1$ about 1: $\|r_k\|/\|r_0\|\le100(0.1)^k=0.1^{k-2}$, a $10^5$ reduction in seven steps (SIAMFANLCh3.ipynb#cell8). Eigenvalues that no disk avoiding 0 can cover may still fit an ellipse (Lecture17#p8). If $A$ is singular, no convergence in general (Lecture17#p7).
- **Normalisation decides the method**: $q(0)=1$ (GMRES, CG, MINRES: solving $Ax=b$, not shift-invariant) vs monic (Arnoldi: eigenvalues, shift-invariant) (course-pages.txt#lec20).
- **Non-normal $A$**: $\kappa(V)$ can be astronomically large and the eigenvalue bound useless; pseudospectra are the honest tool ([[eigenvalue-perturbation-nonnormality]]; TB Examples 35.1-35.2 via course-pages.txt#lec20: similar small $\kappa$, very different GMRES rates for clustered vs circle-around-0 eigenvalues).
- **Preconditioning, read through the polynomial**: make the spectrum of $M^{-1}A$ (or $MA$) clustered away from 0 and not nearly defective ([[preconditioning]]).
- **Non-Krylov routes to $\sqrt\kappa$** (taught directly): Chebyshev iteration runs $q^\star$ itself by its three-term recurrence ([[chebyshev-acceleration]]); heavy ball is that recurrence's stationary limit ([[momentum-heavy-ball]]); Nesterov reaches $\sqrt\kappa$ for general smooth strongly convex $f$ ([[nesterov-acceleration]]), and the first-order lower bound is built on a quadratic, where any method whose iterates lie in the span of past gradients lives in $x_0+\mathcal K_k$, so this argument shows it is tight (U5).
- **Extrapolation and Anderson** on a linear fixed-point map $x\mapsto Mx+f$: the extrapolated residual is $p_m(M)r_0$ with $p_m(1)=1$ (taught directly; U15 reports this as Saad 2025, Acta Numerica, eqs. A(41)-(46), not re-read here) ([[vector-extrapolation]], [[anderson-acceleration]]).
- Same proof pattern as FE interpolation estimates: bound a best approximation by one explicit candidate ([[fe-interpolation-error-estimates]]).

## Recognition

- "How many iterations will CG / GMRES take?", "why does it converge faster than the $\kappa$ bound?", "why does a preconditioner help?": write $r_k=q(A)r_0$, pick a $q$.
- A few isolated eigenvalues (outliers, low-rank perturbation of a nice matrix): one step each.
- Spectrum in an interval with ratio $\kappa$: Chebyshev, $\sqrt\kappa$. In a disk away from 0: $(\rho/|c|)^k$.
- Any "$\sqrt\kappa$ vs $\kappa$" comparison (momentum, acceleration, Chebyshev, CG vs GD): degree-$k$ free roots vs one repeated root.
- Singular or semidefinite operators with consistent right-hand side: restrict to the range.

## Applications

- GMRES and Arnoldi bounds, clusters, outliers, pessimistic $\kappa$ bounds, worst case = spread eigenvalues, monic vs $p(0)=1$, shift-invariance (sources/18.335/course-pages.txt#lec20).
- CG: exact in $m$ steps (useless), $\sqrt\kappa$ bound (pessimistic), superlinear convergence for clusters (sources/18.335/course-pages.txt#lec22).
- Full Chebyshev derivation of the CG bound and $O(\sqrt\kappa\log\frac1\varepsilon)$ (sources/18.335/github-fall2025/notes/Fall_18.335_Lecture18.pdf#p8-p9; Shewchuk §9.2, painless-conjugate-gradient.pdf#p41-p42) [F25 only].
- SD bound $(\frac{\kappa-1}{\kappa+1})^k$ via the best fixed step (Lecture18#p5) [F25 only].
- Distinct-eigenvalue termination, outlier bound with its hint polynomial, cluster picture (Lecture18#p10) [F25 only].
- **[exam] Fall 2008 midterm P3(b)**: CG on PSD $A$, rate from $\sqrt{\lambda_m/\lambda_{k+1}}$ (sources/18.335/exam08.pdf#p1-p2; official solution sources/18.335/exam08sol.pdf#p2).
- **[exam] Fall 2013 midterm P1(b)**: build $b$ so that GMRES breaks down at step $n$ (sources/18.335/exam13.pdf#p1; official solution sources/18.335/exam13sol.pdf#p1).
- GMRES $\kappa(V)$ bound and Zarantonello disk bound (sources/18.335/github-fall2025/notes/Fall_18.335_Lecture17.pdf#p7-p9) [F25 only].
- Kelley Thm 3.1 and the $0.1^{k-2}$ example; residual polynomials, clusters (sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh3.ipynb#cell8).
- Kaniel-Paige vs power method (Fall_18.335_Lecture15.pdf#p4-p6; [[arnoldi-lanczos]]) [F25 only].
- 1D Poisson: $\kappa=\cot^2(\pi h/2)\approx4/(\pi^2h^2)$, so CG needs $O(N)$ iterations (U9; [[discrete-laplacian-spectrum]], [[conjugate-gradient]]).

Note (errata): Lecture18#p8 states the Chebyshev minimax theorem as "$\min\max_{[-1,1]}|q|=1$ over $q=a_k\lambda^k+\dots$ with $a_k=1$, achieved by $T_k$"; $T_k$ has leading coefficient $2^{k-1}$, so the normalisation should be $a_k=2^{k-1}$ (monic minimum $2^{1-k}$). The bound actually used, $1/T_k(\gamma)$ under $q(\gamma)=1$, is correct. Kelley's proof of Thm 3.1 writes $\|F\|$ for $\|V\|$ (SIAMFANLCh3.ipynb#cell8).

## Facets

- statement
- derivation
- recognition
- applications
- residual-polynomial-p(0)=1
- optimality-implies-any-polynomial-bound
- kappa-V-nonnormal-factor
- cg-a-norm-no-kappa-V
- chebyshev-minimax-on-interval
- equioscillation-uniqueness
- T_k-outside-interval-formula
- sqrt-kappa-derivation
- kappa-vs-sqrt-kappa-gd
- distinct-eigenvalue-termination
- outlier-roots
- cluster-counting
- superlinear-convergence
- restricted-condition-number-on-range
- zarantonello-disk
- monic-vs-p0-normalisation
- lower-bound-tightness-on-quadratics
- extrapolation-polynomial-p(1)=1

## Miss notes

<!-- lg.py and Claude append short notes here about what went wrong in reviews. -->
