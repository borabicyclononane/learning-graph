---
id: vector-extrapolation
title: Sequence and vector extrapolation: Aitken, RRE, MPE
areas: [nonlinear-solvers]
prereqs: [anderson-acceleration, krylov-polynomial-argument]
confusable: [anderson-acceleration]
shares_idea: [anderson-acceleration, gmres, chebyshev-acceleration, krylov-polynomial-argument]
sources: [https://arxiv.org/abs/2507.11746 (Saad, Acceleration methods for fixed-point iterations, Acta Numerica 2025, §2.1-2.7, §6.6, §6.7.2, §8.3) (from paper; checked in review), sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh4.ipynb#cell6]
---

## Statement

Builds on: [[anderson-acceleration]] (affine combination of history minimizing a residual) and [[krylov-polynomial-argument]] (residuals as polynomials $p(M)r_0$ with $p(1)=1$). This is the same machinery applied to a sequence you can only observe, with no access to the map.

The move: **speed up a sequence $x_0,x_1,\dots$ whose limit you want, using only the iterates.** Assume an error model that the sequence would satisfy exactly (geometric decay, or a linear recurrence), solve for its limit from a few iterates, and use that as the new iterate.

- **Aitken $\Delta^2$** (scalar). If $x_{j+1}-x_*=\lambda(x_j-x_*)$, then eliminating $\lambda$ gives $\displaystyle x_*=x_j-\frac{(\Delta x_j)^2}{\Delta^2x_j}$, $\Delta x_j=x_{j+1}-x_j$, $\Delta^2x_j=\Delta x_{j+1}-\Delta x_j$. Restarted on the map's own iterates it is Steffensen's method (quadratic convergence) (from paper: Saad 2025, §2.1 (9)-(14)).
- **RRE** (reduced rank extrapolation, vectors). Take affine weights $\sum_{i=0}^m\alpha_i=1$ minimizing $\|\sum_{i=0}^m\alpha_i\Delta x_i\|_2$ and set $y=\sum_{i=0}^m\alpha_ix_i$ (from paper: Saad 2025, §2.6-2.7 (42)-(48); in Saad's form $y_m=x_0+\Delta X_0\beta$ minimising $\|\Delta x_0+\Delta^2X_0\beta\|_2$). **MPE** (minimal polynomial extrapolation) and **MMPE** impose a Galerkin condition instead of minimization: they differ only in the test matrix used in the projection (Saad's unifying projected system $W^T(\Delta x_j+\Delta^2X_j\beta)=0$, (37)-(38): RRE is $W=\Delta^2X$ (44), MPE is $W=\Delta X$, MMPE any $W$) (from paper: Saad 2025, §2.5-2.6, checked in review).

$$\boxed{\text{For a linear iteration }x_{i+1}=Mx_i+f:\quad\text{RRE}=\text{GMRES on }(I-M)x=f}$$

Read it as: extrapolation fits a polynomial in $M$ to the observed differences; on a linear problem that is exactly the optimal Krylov polynomial, and on a nonlinear problem it is the same recipe applied to a local linearization.

## Why it works

1. **Aitken on a geometric tail (taught directly).** From $x_{j+1}-x_*=\lambda(x_j-x_*)$ and $x_{j+2}-x_*=\lambda(x_{j+1}-x_*)$, subtracting gives $\Delta x_{j+1}=\lambda\Delta x_j$, so $\Delta^2x_j=(\lambda-1)\Delta x_j$. Also $\Delta x_j=(\lambda-1)(x_j-x_*)$, so $x_j-x_*=\Delta x_j/(\lambda-1)=(\Delta x_j)^2/\Delta^2x_j$, i.e. $x_*=x_j-(\Delta x_j)^2/\Delta^2x_j$. Exact for geometric sequences, so near-exact when one eigenvalue dominates the error.
2. **RRE equals GMRES on a linear problem (taught directly; the equivalence is classical, my derivation).** Define the residual $r(x)=(I-M)x-f$, an *affine* map. Then $\Delta x_i=x_{i+1}-x_i=Mx_i+f-x_i=-r(x_i)$. For $y=\sum\alpha_ix_i$ with $\sum\alpha_i=1$, affinity gives $r(y)=\sum\alpha_ir(x_i)$, so $\sum\alpha_i\Delta x_i=-r(y)$. RRE therefore minimizes $\|r(y)\|$ over $y$ in the affine hull of $x_0,\dots,x_m$, which is $x_0+\mathrm{span}\{\Delta x_0,\dots,\Delta x_{m-1}\}=x_0+\mathcal K_m(M,\Delta x_0)=x_0+\mathcal K_m(I-M,r_0)$ (shift invariance of Krylov spaces, $\Delta x_i=M^i\Delta x_0$). That is the GMRES characterization: $r_m=p_m(I-M)r_0$ with $p_m(0)=1$, equivalently $p_m(M)$ with $p_m(1)=1$ ([[krylov-polynomial-argument]], [[gmres]]).
3. **Relation to Anderson (from paper: Saad 2025, §6.7.2, checked in review).** Anderson acceleration's intermediate iterate $\bar x_j$ equals the RRE output; AA = RRE plus a mixing step with $g$ (so on a linear problem AA is GMRES followed by one Richardson step, see [[anderson-acceleration]]). The practical difference: extrapolation uses *only* the sequence; AA calls the map $g$ and builds the next iterate from it.

**Worked example (computed here).** The sequence $1,\ 1.5,\ 1.75,\dots$ ($x_j=2-2^{-j}$, ratio $\lambda=\tfrac12$, limit 2). $\Delta x_0=0.5$, $\Delta x_1=0.25$, $\Delta^2x_0=-0.25$, so $x_*=1-0.25/(-0.25)=2$, exactly, from three terms. For a vector sequence with two dominant eigenvalues, RRE with $m=2$ plays the same role: it is exact when the error lies in a two-dimensional invariant subspace.

## Variants and scaling up

- **Shanks transformation and Wynn's $\epsilon$-algorithm (vocabulary only).** Error kernel $\sum_{i=0}^ka_i(x_{j+i}-x_*)=0$, solved for $x_*$; the $\epsilon$-algorithm computes it recursively (from paper: Saad 2025, §2.2 (15)-(22)).
- **Vector variants.** Vector Aitken, MPE (test matrix $\Delta X$), MMPE (arbitrary test matrix); RRE is the minimization (least squares) member.
- **Nonlinear problems and regularization.** Applied to a nonlinear sequence, RRE assumes local linearity of the map; stabilized by Tikhonov regularization in "regularized nonlinear acceleration" (Scieur-d'Aspremont-Bach; taught directly from memory, not in the sources read).
- **Chebyshev vs RRE.** Same polynomial-acceleration template: Chebyshev fixes the polynomial coefficients from spectral bounds in advance ([[chebyshev-acceleration]]), RRE chooses them from the data.
- **On an optimizer.** Saad reports RRE applied on top of SGD on a batch with restarts and finds RRE works poorly on SGD without restarting within one batch (from paper: Saad 2025, §8.3; stretch).

## Recognition

- You can only observe the iterates of a solver (a black-box simulation, a trainer) and want a better limit estimate without modifying it: extrapolation.
- Errors look geometric on a log plot (straight line in $\log\|x_{j+1}-x_j\|$): Aitken/Steffensen; two or more interleaved rates: vector extrapolation.
- In the linear case, "RRE" = "GMRES on the fixed-point residual" is the one-line reduction that places the whole family inside the Krylov theory you already have.

## Applications

- Aitken restarted = Steffensen: quadratic convergence for a scalar fixed point (from paper: Saad 2025, §2.1).
- Bratu problem and Lennard-Jones cluster comparisons: on Bratu AA and its truncated-Gram-Schmidt variant beat the RRE variants, on Lennard-Jones RRE(3) does well (from paper: Saad 2025, §6.6.3, Fig. 6.1; Saad's restarted RRE there also takes one extra fixed-point step, (163)).
- Kelley's chapter 4 treats the fixed-point form $x=G(x)$ and Anderson acceleration as the derivative-free accelerator; extrapolation is the purely sequence-based relative (NB/SIAMFANLCh4.ipynb cell 6; [[anderson-acceleration]]).
- Exercise: on $x_{i+1}=Mx_i+f$ with $M$ diagonalizable with two distinct eigenvalues, show RRE with $m=2$ recovers the fixed point exactly [exercise].

Note (errata): Saad's review (arXiv:2507.11746v1) was read in the Opus review pass and the Saad-labelled statements above were checked against it. Saad's (34) appears to print (text extraction) $\Delta^2X_j=[\Delta^2x_j,\Delta x_{j+1},\dots]$; the second entry should be $\Delta^2x_{j+1}$. The linear-case derivation (step 2) is derived here; Saad derives the same Krylov form in (45)-(46).

## Facets

- statement
- derivation
- recognition
- applications
- iterates-only-acceleration
- geometric-kernel
- aitken-delta-squared
- steffensen-restart
- shanks-epsilon-vocab
- rre-constrained-least-squares
- mpe-galerkin
- projection-viewpoint
- linear-case-is-gmres
- rre-equals-aa-intermediate

## Miss notes

<!-- lg.py and Claude append short notes here about what went wrong in reviews. -->
