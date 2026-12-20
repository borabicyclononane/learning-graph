---
id: broyden-secant
title: Broyden's method: secant updates and least change (BFGS as the optimization relative)
areas: [nonlinear-solvers, 18.335]
prereqs: [approximate-jacobian-newton, newton-local-convergence]
confusable: [approximate-jacobian-newton, anderson-acceleration]
shares_idea: [anderson-acceleration]
sources: [sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh1.ipynb#cell13, sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh1.ipynb#cell15, sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh1.ipynb#cell32, sources/18.335/lec30.pdf#p3, https://arxiv.org/abs/2507.11746 (Saad, Acceleration methods for fixed-point iterations, SS5.2, SS6.7.1)]
---

## Statement

The move: **replace $F'(x_n)$ by a matrix $B_n$ that is corrected after every step so that it matches the secant information just observed, changing it as little as possible.** One evaluation of $F$ per iteration, no derivatives, and the correction is rank one.

Setting (taught directly; Kelley 2022 introduces only the scalar secant method and says Broyden's method "has mostly been replaced by Newton-Krylov" and is not covered, NB/SIAMFANLCh1.ipynb cell 32). The iteration is $s_n=-B_n^{-1}F(x_n)$, $x_{n+1}=x_n+s_n$, and with $y_n=F(x_{n+1})-F(x_n)$ the update is

$$\boxed{B_{n+1}=B_n+\frac{(y_n-B_ns_n)\,s_n^T}{s_n^Ts_n}=\arg\min\{\|B-B_n\|_F:\ Bs_n=y_n\}}$$

For a full step $B_ns_n=-F(x_n)$, so $y_n-B_ns_n=F(x_{n+1})$ and the update is $B_n+F(x_{n+1})s_n^T/\|s_n\|^2$.

Read it as: the **secant equation** $B_{n+1}s_n=y_n$ says the model agrees with the observed change of $F$ along the step; the **no-change condition** $B_{n+1}q=B_nq$ for $q\perp s_n$ says nothing is learned about directions that were not probed. These two conditions force the rank-one formula.

## Why it works

1. **The update is the least change (taught directly).** Any $B$ with $Bs=y$ has $(B-B_n)s=y-B_ns$, and $\|M\|_F\ge\|M\|_2\ge\|Ms\|/\|s\|$, so $\|B-B_n\|_F\ge\|y-B_ns\|/\|s\|$. The rank-one update attains this bound, so it is the minimizer. The same computation shows $B_{n+1}q=B_nq$ for $q\perp s_n$.
2. **Superlinear convergence does not need $B_n\to F'(x^*)$.** Dennis-Moré (taught directly; the theorem is quoted, not proved here): a convergent quasi-Newton iteration is q-superlinear iff $\|(B_n-F'(x^*))s_n\|/\|s_n\|\to0$. Only the error of $B_n$ *along the steps taken* matters. This is the inexact-Newton picture of [[inexact-newton-forcing]]: the step residual is $\|(F'(x^*)-B_n)s_n\|$, so superlinear means the effective forcing term $\eta_n\to0$. Chord ([[approximate-jacobian-newton]]) has $\eta_n=O(\|e_0\|)$; the scalar secant method has $\eta_n=O(\|e_{n-1}\|)$ (NB/SIAMFANLCh1.ipynb cell 15), which gives order $(1+\sqrt5)/2$ (taught directly).
3. **Bounded deterioration (taught directly).** Let $E_n=B_n-F'(x^*)$. For a step small enough that $y_n\approx F'(x^*)s_n$, $y_n-B_ns_n\approx-E_ns_n$, so $E_{n+1}\approx E_n\big(I-s_ns_n^T/\|s_n\|^2\big)$. The factor is an orthogonal projector, hence $\|E_{n+1}\|_F^2\approx\|E_n\|_F^2-\|E_ns_n\|^2/\|s_n\|^2$. The error never grows (to first order), and telescoping gives $\sum_n\|E_ns_n\|^2/\|s_n\|^2<\infty$, so $\|E_ns_n\|/\|s_n\|\to0$: Dennis-Moré's condition holds along the sequence even though $E_n$ itself need not go to zero.
4. **Cheap linear algebra via Sherman-Morrison (taught directly).** Write $B_+=B(I+ws^T/s^Ts)$ with $w=B^{-1}F(x_+)$. Then $B_+^{-1}=\big(I-ws^T/(s^Ts+s^Tw)\big)B^{-1}$, and the new step is $s_+=-B_+^{-1}F(x_+)=-w\,s^Ts/(s^Ts+s^Tw)$. Eliminating $w$ gives the product form
$$B_{n+1}^{-1}=\Big(I+\frac{s_{n+1}s_n^T}{\|s_n\|^2}\Big)B_n^{-1},$$
so each iteration stores one vector $s_{n+1}$ (plus the first factorization of $B_0$) and applies the product of rank-one factors; restart when storage runs out.

**Worked example (computed here).** $F(x)=(x_1+x_2-3,\ x_1^2+x_2^2-5)$ (roots $(1,2)$, $(2,1)$), $x_0=(0,1)$, $B_0=I$. $F(x_0)=(-2,-4)$, so $s_0=(2,4)$ and $x_1=(2,5)$ with $F(x_1)=(4,24)$. Then $y_0=(6,28)$, $y_0-B_0s_0=(4,24)=F(x_1)$, $s_0^Ts_0=20$, and
$$B_1=I+\frac{1}{20}\begin{pmatrix}4\\24\end{pmatrix}\begin{pmatrix}2&4\end{pmatrix}=\begin{pmatrix}1.4&0.8\\2.4&5.8\end{pmatrix}.$$
Check: $B_1s_0=(2.8+3.2,\ 4.8+23.2)=(6,28)=y_0$ (secant equation), and for $q=(2,-1)\perp s_0$, $B_1q=(2.8-0.8,\ 4.8-5.8)=(2,-1)=B_0q$ (no change). The bad start ($B_0=I$) is the point: one rank-one correction already moves $B$ toward the Jacobian's action along the step.

## Variants and scaling up

- **Good vs bad Broyden.** The update above ("good", on $B\approx F'$) satisfies the secant equation for $B$. The "bad" update works on the inverse $G\approx F'^{-1}$ with $G_{+}=G+(\Delta x-G\Delta F)\Delta F^T/(\Delta F^T\Delta F)$. Their invariance classes differ: the good update is the affine-covariant (error-oriented) one, the bad update contravariant (residual-based) (from paper: Saad 2025, arXiv:2507.11746, §5.2 (123)-(128), checked in review: both formulas, the secant and no-change conditions, and the Frobenius least-change derivation of the inverse update; the invariance statement is Deuflhard's classification, not in Saad, taught directly, see [[affine-invariant-newton]]).
- **Multisecant generalization (from paper: Saad 2025, §6.7.1 (164)-(169), checked in review).** Anderson acceleration is $x_{j+1}=x_j-G_jf_j$ with $G_j=-\beta I+(\mathcal X_j+\beta\mathcal F_j)(\mathcal F_j^T\mathcal F_j)^{-1}\mathcal F_j^T$, the minimiser of $\|G+\beta I\|_F$ under the type-II multisecant condition $G\mathcal F_j=\mathcal X_j$: a block (rank-$m$) version of Broyden's second update (Eyert 1996; see [[anderson-acceleration]]). Broyden uses $m=1$ and a persistent matrix; Anderson uses a window and no matrix.
- **Limited-memory and dense implementations.** Store the product-form vectors (restart after $k$ steps), or keep a QR factorization of $B$ and update it by Givens rotations at $O(n^2)$ per step after one $O(n^3)$ factorization (taught directly; from Bindel's CS4220 lecture notes of 2026-04-15 as summarized in the U14 proposal, not read directly).
- **BFGS (taught directly).** For $F=\nabla f$ with $B\approx\nabla^2f$ symmetric, the symmetric rank-two update $B_+=B-\dfrac{Bss^TB}{s^TBs}+\dfrac{yy^T}{y^Ts}$ keeps $B_+\succ0$ iff $y^Ts>0$ (the curvature condition, guaranteed by the Wolfe conditions). Inverse form $H_+=(I-\rho sy^T)H(I-\rho ys^T)+\rho ss^T$, $\rho=1/y^Ts$. It is the least-change solution of the secant equation in a weighted norm, subject to symmetry (18.335 lecture 30 derives it via KKT and covers L-BFGS, sources/18.335/lec30.pdf p3-p6; checked in review). L-BFGS stores $m$ pairs $(s,y)$.
- **Where it stops being the tool.** The Broyden direction need not be a descent direction for $\|F\|$, so the line search of [[line-search-globalization]] can fail; storage grows with the iteration count; and Newton-Krylov ([[newton-krylov-jfnk]]) has largely replaced it for large PDE systems (NB/SIAMFANLCh1.ipynb cell 32).

## Recognition

- $F$ is expensive or a black box, $F'$ unavailable, and you want superlinear rather than linear convergence: a secant / quasi-Newton method.
- A scalar secant method ($x_{-1}=0.99x_0$ as initialization in Kelley's code, NB/SIAMFANLCh1.ipynb cell 13) is the $N=1$ case; its formula divides by a scalar and does not extend, which is why the vector version is stated via the secant equation.
- Minimizing a smooth $f$ with no Hessian: BFGS / L-BFGS.
- "Update a model so it fits the newest data exactly and is otherwise unchanged" (least change) shows up again in multisecant methods and in Anderson acceleration.

## Applications

- Scalar secant as the $N=1$ case, the failure hazard when two iterates are far apart, and the superlinear convergence curve versus Newton in function calls (NB/SIAMFANLCh1.ipynb cell 13; NB/SIAMFANLCh1s.ipynb cells 20-29 (the `secant` solver)) [Kelley notebooks, no official solutions].
- Secant and chord as inexact Newton with $\eta_n=O(\|e_{n-1}\|)$ and $O(\|e_0\|)$ (NB/SIAMFANLCh1.ipynb cell 15; [[inexact-newton-forcing]]).
- Line-search failure with secant-type methods whose iterates are far apart (NB/SIAMFANLCh1.ipynb cell 23; NB/SIAMFANLCh1s.ipynb cell 8).
- BFGS and the desired quasi-Newton properties (exact on convex quadratics in $n$ steps, secant condition, positive definite, least change), Wolfe-condition acceptance (sources/18.335/lec30.pdf p1-p6) [lecture].
- Anderson acceleration as multisecant Broyden (from paper: Saad 2025, arXiv:2507.11746, §6.7.1; [[anderson-acceleration]]).
- Project (Kelley): apply the secant method to the chapter-1 scalar examples and compare function-call counts with Newton and chord (NB/SIAMFANLCh1s.ipynb cell 54, cell 56) [project, no official solution].

Note (errata): Kelley's Ch1 section 1.3 says the systems generalization of the secant method is treated "in Chapter 5"; the 2022 book does not cover it (cell 32 says so). The proofs in "Why it works" are standard theory (Dennis-Moré 1974, Dennis-Schnabel) written out here, not read from a Kelley text; the home texts (Kel95 ch. 7, Kel03 ch. 4) were not accessible.

## Facets

- statement
- derivation
- recognition
- applications
- secant-equation
- least-change-frobenius
- rank-one-update
- no-change-condition
- sherman-morrison-inverse
- product-form-limited-memory
- restart
- dennis-more-characterization
- bounded-deterioration
- B-need-not-converge
- good-vs-bad-broyden
- multisecant-generalization
- not-a-descent-direction
- B0-as-preconditioner
- bfgs-symmetric-update
- curvature-condition
- lbfgs-vocab
- linear-2N-termination-stretch

## Miss notes

<!-- lg.py and Claude append short notes here about what went wrong in reviews. -->
