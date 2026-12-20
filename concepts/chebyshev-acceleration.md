---
id: chebyshev-acceleration
title: Chebyshev acceleration: run the optimal residual polynomial as a three-term recurrence when the spectral interval is known
areas: [18.335]
prereqs: [krylov-polynomial-argument, stationary-iterations-splitting, trapezoid-aliasing-chebyshev]
confusable: [conjugate-gradient, momentum-heavy-ball]
shares_idea: [momentum-heavy-ball, nesterov-acceleration, conjugate-gradient, gd-quadratic-stability, multigrid-two-grid, krylov-polynomial-argument, arnoldi-lanczos, vector-extrapolation]
sources: [sources/18.335/github-fall2025/notes/Fall_18.335_Lecture18.pdf#p8, sources/18.335/github-fall2025/notes/Fall_18.335_Lecture18.pdf#p9, sources/18.335/github-fall2025/notes/Fall_18.335_Lecture15.pdf#p4, sources/18.335/github-fall2025/notes/Fall_18.335_Lecture15.pdf#p5, sources/18.335/github-fall2025/notes/Fall_18.335_Lecture15.pdf#p6, sources/18.335/github-fall2025/notes/painless-conjugate-gradient.pdf#p41, sources/18.335/github-fall2025/notes/painless-conjugate-gradient.pdf#p42, sources/18.335/course-pages.txt#lec22]
---

## Statement

The move: if all you know is that the eigenvalues of an SPD $A$ lie in $[\lambda_{min},\lambda_{max}]$, a fixed-step method has error polynomial $(1-\omega\lambda)^k$, a single $k$-fold root (rate $\frac{\kappa-1}{\kappa+1}$). Use instead the **minimax polynomial for the interval**, the scaled and shifted Chebyshev polynomial, and run it as an iteration. With $d=\frac{\lambda_{max}+\lambda_{min}}2$, $c=\frac{\lambda_{max}-\lambda_{min}}2$, $\theta=\frac dc=\frac{\kappa+1}{\kappa-1}$:
$$e_k=p_k(A)e_0,\qquad p_k(\lambda)=\frac{T_k\big(\frac{d-\lambda}{c}\big)}{T_k(\theta)}.$$
Because $T_{k+1}(z)=2zT_k(z)-T_{k-1}(z)$, the iterates satisfy a three-term recurrence with **no inner products**:
$$\boxed{x_{k+1}=x_k+\omega_{k+1}\tfrac1d\,r_k+(\omega_{k+1}-1)(x_k-x_{k-1}),\quad x_1=x_0+\tfrac1dr_0,\quad\omega_2=\tfrac{2\theta^2}{2\theta^2-1},\ \omega_{k+1}=\frac1{1-\omega_k/(4\theta^2)}}$$
and, with $\rho=\frac{\sqrt\kappa-1}{\sqrt\kappa+1}$,
$$\|e_k\|_2\le\frac1{T_k(\theta)}\|e_0\|_2\le2\rho^k\|e_0\|_2,\qquad \omega_k\to1+\rho^2 .$$
(The recurrence is derived here (taught directly; the course gives the polynomial and bound, Saad §12.3 gives the iteration, not local); the bound is Lecture18#p8-p9 and Shewchuk eqs. 51-52, painless-conjugate-gradient.pdf#p42.)

Read it as: CG's $\sqrt\kappa$ rate, for a known interval and without ever taking an inner product; as $k\to\infty$ the recurrence becomes constant-coefficient heavy ball ([[momentum-heavy-ball]]).

## Why it works

**1. Which polynomial.** Residual polynomials must satisfy $p(0)=1$ (error is $p(A)e_0$) and be small on $[\lambda_{min},\lambda_{max}]$. Map the interval to $[-1,1]$ by $z(\lambda)=\frac{d-\lambda}c$; then $\lambda=0$ goes to $z=\theta>1$. The Chebyshev minimax property (Lecture18#p8-p9; Shewchuk §9.2): among degree-$k$ polynomials with value 1 at $\theta$ (outside $[-1,1]$), $\max_{[-1,1]}|p|$ is smallest for $p=T_k/T_k(\theta)$, and equals $1/T_k(\theta)$, because $T_k$ equioscillates $k+1$ times between $\pm1$. This is the same polynomial as in [[krylov-polynomial-argument]] and the same bound as CG's.

**2. The size of $1/T_k(\theta)$.** For $\theta>1$, $T_k(\theta)=\frac12(w^k+w^{-k})$ with $w=\theta+\sqrt{\theta^2-1}$. With $\theta=\frac{\kappa+1}{\kappa-1}$: $\sqrt{\theta^2-1}=\frac{2\sqrt\kappa}{\kappa-1}$, so $w=\frac{(\sqrt\kappa+1)^2}{\kappa-1}=\frac{\sqrt\kappa+1}{\sqrt\kappa-1}=\frac1\rho$. Hence $T_k(\theta)\ge\frac12\rho^{-k}$, i.e. $\frac1{T_k(\theta)}\le2\rho^k$. Steps to reach $\varepsilon$: $k\approx\frac{\sqrt\kappa}2\log\frac2\varepsilon$, versus $\approx\frac\kappa2\log\frac1\varepsilon$ for the best fixed step.

**3. The recurrence.** Write $z=\frac{d-\lambda}c$. Then
$$p_{k+1}(\lambda)=\frac{2zT_k(z)-T_{k-1}(z)}{T_{k+1}(\theta)}=\frac{2zT_k(\theta)}{T_{k+1}(\theta)}p_k-\frac{T_{k-1}(\theta)}{T_{k+1}(\theta)}p_{k-1}.$$
Let $\omega_{k+1}=\frac{2\theta T_k(\theta)}{T_{k+1}(\theta)}$. Using $T_{k+1}(\theta)+T_{k-1}(\theta)=2\theta T_k(\theta)$, we get $\frac{T_{k-1}}{T_{k+1}}=\omega_{k+1}-1$, and $\frac{2zT_k(\theta)}{T_{k+1}(\theta)}=\omega_{k+1}\frac z\theta=\omega_{k+1}(1-\frac\lambda d)$. So
$$p_{k+1}(\lambda)=\omega_{k+1}\Big(1-\frac\lambda d\Big)p_k(\lambda)+(1-\omega_{k+1})p_{k-1}(\lambda),\qquad p_0=1,\ p_1=1-\frac\lambda d .$$
Apply to $e_0$ ($\lambda\to A$): $e_{k+1}=\omega_{k+1}(I-\frac Ad)e_k+(1-\omega_{k+1})e_{k-1}$. Since $x_k=x_*+e_k$ and $Ae_k=-r_k$, this is $x_{k+1}=\omega_{k+1}(x_k+\frac1dr_k)+(1-\omega_{k+1})x_{k-1}=x_k+\frac{\omega_{k+1}}dr_k+(\omega_{k+1}-1)(x_k-x_{k-1})$. Each step is one matvec (for $r_{k+1}$) and a few vector axpys. For the $\omega$ recurrence, put $t_k=T_k(\theta)/T_{k-1}(\theta)$: $t_{k+1}=2\theta-1/t_k$ and $\omega_{k+1}=2\theta/t_{k+1}$ gives $\omega_{k+1}=\frac1{1-\omega_k/(4\theta^2)}$; $\omega_2=\frac{2\theta^2}{2\theta^2-1}$ from $T_2=2z^2-1$.

**4. The limit is heavy ball.** The fixed point of $\omega=\frac1{1-\omega/(4\theta^2)}$ is $\omega^2-4\theta^2\omega+4\theta^2=0$, $\omega_\infty=2\theta(\theta-\sqrt{\theta^2-1})=2\theta\rho$. With $\theta=\frac{1+\rho^2}{2\rho}$ this is $\omega_\infty=1+\rho^2$. So $\beta=\omega_\infty-1=\rho^2$ and step $\alpha=\frac{1+\rho^2}d=\frac{4}{(\sqrt L+\sqrt\mu)^2}$ with $L=\lambda_{max}$, $\mu=\lambda_{min}$: exactly Polyak's heavy-ball parameters $\alpha=\frac4{(\sqrt L+\sqrt\mu)^2}$, $\beta=\rho^2$ ([[momentum-heavy-ball]]). The stationary version loses the finite-$k$ optimality but keeps the asymptotic rate $\rho$.

## Variants and scaling up

- **Worked example** (computed). $\lambda\in[1,9]$: $\kappa=9$, $\rho=\frac12$, $d=5$, $c=4$, $\theta=\frac54$. $\omega_2=\frac{25/8}{17/8}=\frac{25}{17}$, $\omega_3=\frac1{1-\omega_2/(25/4)}=\frac{17}{13}$, tending to $1+\rho^2=\frac54$. After two steps $p_2(\lambda)=\omega_2(1-\frac\lambda5)^2+1-\omega_2$, so $p_2(1)=p_2(9)=1-\frac{25}{17}\cdot\frac9{25}=\frac8{17}\approx0.47$ and $p_2(5)=-\frac8{17}$ (equioscillation), i.e. $1/T_2(\frac54)=\frac8{17}$. Two steps of the best fixed step give $(\frac{\kappa-1}{\kappa+1})^2=0.64$; the bound $2\rho^2=0.5$.
- **Versus CG.** CG minimises the same quantity over the *actual* Krylov space, so it is at least as good as Chebyshev with the true interval, adapts to clusters and outliers, and needs no spectral bounds; but it needs two inner products per step (global reductions; costly on parallel machines) and applies only to HPD. Chebyshev needs good $\lambda_{min},\lambda_{max}$ estimates (too small an interval fails, too large wastes iterations), but it is a fixed polynomial: no reductions, linear in $b$, and usable as a preconditioner or smoother.
- **Accelerating a stationary iteration.** If $B=I-C^{-1}A$ is self-adjoint with spectrum in $[-\rho_B,\rho_B]$, $\rho_B<1$ (e.g. Jacobi on an SPD matrix, or SSOR, [[stationary-iterations-splitting]]), then $C^{-1}A$ has spectrum in $[1-\rho_B,1+\rho_B]$, $d=1$, $\theta=\frac1{\rho_B}$, and the recurrence applies with $r_k$ replaced by $C^{-1}r_k$ (Chebyshev semi-iteration; taught directly, Saad §12.3).
- **Chebyshev smoother in multigrid** (taught directly). Smoothing only needs to damp the oscillatory part $[a\lambda_{max},\lambda_{max}]$ of the spectrum, $a$ a fixed fraction such as $\frac14$ (a typical choice, not from the course); run degree-$k$ Chebyshev on that interval: $\theta=\frac{1+a}{1-a}$, smoothing factor $1/T_k(\theta)$, with no inner products and no relaxation-order dependence ([[multigrid-two-grid]]).
- **Chebyshev filtering in eigensolvers** (Lecture15#p4-p6 [F25 only]): the same polynomial, now large *outside* the interval, drives the Kaniel-Paige bound $(\tan\phi_1/C_{k-1}(1+2\rho_1))^2$ for the Lanczos/Krylov eigenvalue error, with $\rho_1=\frac{\lambda_1-\lambda_2}{\lambda_2-\lambda_n}$ ([[arnoldi-lanczos]]).
- **Nesterov** is a different route to the same $\sqrt\kappa$: it works for non-quadratic smooth strongly convex functions with $L,\mu$ known ([[nesterov-acceleration]]).

## Recognition

- "$\sqrt\kappa$ iterations, known spectral interval, avoid inner products" (parallel, or an operator that cannot take reductions): Chebyshev.
- A constant-coefficient momentum recurrence $x_{k+1}=x_k-\alpha\nabla f+\beta(x_k-x_{k-1})$ with $\beta=\rho^2$: you are looking at stationary Chebyshev.
- $T_k(\cos\theta)=\cos k\theta$ appears in a convergence proof: a minimax polynomial on an interval with the constraint at a point outside it.
- The bound $2\big(\frac{\sqrt\kappa-1}{\sqrt\kappa+1}\big)^k$ whenever you see it, for CG, Chebyshev or heavy ball.

## Applications

- The minimax polynomial behind the CG bound: Lecture18#p8-p9, Shewchuk §9.2 eqs. 51-52 (sources/18.335/github-fall2025/notes/Fall_18.335_Lecture18.pdf#p8-p9; sources/18.335/github-fall2025/notes/painless-conjugate-gradient.pdf#p41-p42).
- Kaniel-Paige bound with Chebyshev $C_{k-1}$ for Lanczos eigenvalue error (sources/18.335/github-fall2025/notes/Fall_18.335_Lecture15.pdf#p4-p6) [F25 only].
- 2019: "number of steps $\propto\sqrt\kappa$" stated in words (sources/18.335/course-pages.txt#lec22); Chebyshev polynomials and the three-term recurrence appear in the quadrature lectures ([[trapezoid-aliasing-chebyshev]]).
- Heavy ball's parameters and rate on quadratics: stationary limit of the recurrence above ([[momentum-heavy-ball]], [[nesterov-acceleration]]).
- Chebyshev smoother and accelerated Jacobi/SSOR (taught directly; Saad §12.3, optional depth).

Note (errata): the iteration itself ($\omega_k$ recurrence and its heavy-ball limit) is derived here, not read from a course source; Saad §12.3 (not local) is the textbook reference.

## Facets

- statement
- derivation
- recognition
- applications
- chebyshev-three-term-recurrence
- scaled-shifted-chebyshev
- sqrt-kappa-rate
- interval-estimates-needed
- no-inner-products
- heavy-ball-limit
- chebyshev-smoother

## Miss notes

<!-- lg.py and Claude append short notes here about what went wrong in reviews. -->
