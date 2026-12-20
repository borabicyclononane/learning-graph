---
id: universal-approximation-rates
title: Approximation by neural networks: emulate a classical scheme, count parameters
areas: [sciml]
prereqs: [sobolev-weak-derivatives, fe-interpolation-error-estimates]
confusable: []
shares_idea: [fe-interpolation-error-estimates, eigenfunction-expansion, empirical-average-estimators]
sources: [sources/sciml/aise-slides/AISE25Lect2.pdf#p20, sources/sciml/aise-slides/AISE25Lect4.pdf#p4, sources/sciml/aise-slides/AISE25Lect4.pdf#p13, sources/sciml/aise-slides/AISE25Lect4.pdf#p14, sources/sciml/aise-slides/AISE25Lect4.pdf#p20, sources/sciml/aise-slides/AISE25Lect4.pdf#p21, arXiv:2402.10926, arXiv:2104.08938]
---

## Statement

Builds on: [[fe-interpolation-error-estimates]] (the same "$h^{s}$ with $N\sim h^{-d}$" counting) and [[sobolev-weak-derivatives]] (the norms the rates are measured in). This concept extends that base to networks: *build a network that emulates a classical approximation and count its parameters.*

The move: to show a network class reaches accuracy $\epsilon$, do not argue about gradient descent; **construct** a network that reproduces a classical approximation (local polynomials with a partition of unity, a truncated Fourier series, Monte Carlo averaging) and count its size.

The qualitative statement (L2 p20, "Universal Approximation Theorem"): for any $f\in C(Y)$ and tolerance $\epsilon>0$ there are parameters $\theta$ with $\|f-f^*_\theta\|_{C(Y)}\le\epsilon$ (Cybenko, Barron, Hornik et al., Mhaskar); continuity may be replaced by measurability; the open question is how to *find* $\theta$.

The quantitative statements (from paper: arXiv 2402.10926, Sec. 4.2):
$$\boxed{\|u-\textstyle\sum_i\hat\theta_i\varphi_i\|_{H^k(\mathbb T^d)}\le C(s,d)\,N^{-(s-k)/d}\|u\|_{H^s}\ \ (\text{Thm 4.3, Fourier basis}),\qquad \|f-\hat f\|_{W^{k,\infty}(\Omega)}\le C(\ln(cN))^kN^{-(s-k)/d}\ \ (\text{Thm 4.4})}$$
Thm 4.4: for $f\in W^{s,\infty}([0,1]^d)$ there is a $\tanh$ network with two hidden layers of width $N$ achieving this for $0\le k<s$; the proof emulates piecewise polynomials (Bramble-Hilbert), multiplication and a partition of unity with $\tanh$ units. The exact tanh constants and norms for Sobolev and analytic targets come from arXiv 2104.08938 (abstract only was read).

Read it as: a network is a nonlinear approximation scheme and the best generic rate is the classical one: smoothness $s$ buys $N^{-s/d}$, and $d$ in the denominator is the **curse of dimensionality**. To beat it the target must have structure that a network can emulate cheaply.

## Why it works

1. **Emulate, then count (taught directly).** Cover the domain by cells of size $h$ (about $N\sim h^{-d}$ of them); on each cell approximate $f$ by its Taylor polynomial of degree $s-1$, with error $O(h^{s})$ by Bramble-Hilbert (the same estimate as for [[fe-interpolation-error-estimates]]). Glue the cells with a partition of unity. Each ingredient (a polynomial, a product, a bump function) is itself approximable by a small $\tanh$ net, so the network has about $N$ units and error $\sim h^{s}\sim N^{-s/d}$. Measuring derivatives up to order $k$ costs $k$ powers of $1/h$: $N^{-(s-k)/d}$.
2. **Why smoothness enters through $s-k$.** A PINN residual involves derivatives, so the approximation must hold in $W^{k,p}$ with $k$ the order of $\mathcal D$; the exponent is the *remaining* smoothness. This is exactly the link used in the PINN error chain (L4 p20-21): $\|\mathcal D(u_\theta)-f\|_p=\|\mathcal D(u_\theta)-\mathcal D(u)\|_p\le C\|u-u_\theta\|_{W^{s,p}}$, and smoothness of $u$ makes the residual small ([[pinn-error-analysis]]).
3. **Structured targets escape the curse (from paper: arXiv 2402.10926, Thm 4.24).** For linear Kolmogorov PDEs (heat, Black-Scholes; affine $\mu,\sigma$; L4 p13) the solution is an expectation. A network that emulates a Monte Carlo average (Feynman-Kac in the paper, "Dynkin's formula" in the lecture, L4 p14) has width polynomial in $d$ and $\epsilon^{-1}$ under polynomial-in-$d$ assumptions on the initial condition. Monte Carlo itself has dimension-free rate $N^{-1/2}$; the network inherits it.

**Worked example (taught directly).** Width needed for error $\epsilon$ in $L^\infty$ ($k=0$), ignoring constants and the log: $N\approx\epsilon^{-d/s}$. Take $s=2$ and $\epsilon=10^{-2}$. For $d=1$: $N\approx10$. For $d=3$: $N\approx\epsilon^{-3/2}=10^3$. For $d=20$: $N\approx\epsilon^{-10}=10^{20}$. Compare the lecture's PINN heat equation in 1 to 100 dimensions, with total error $0.0035$ percent to $2.6$ percent (L4 p4, "No Curse of dimensionality"): the heat solution is a Kolmogorov expectation, so the structured-target route applies, and the generic $\epsilon^{-d/s}$ does not.

## Variants and scaling up

- **Operator level.** Generic Lipschitz operators need size $\gtrsim\epsilon^{-m(\epsilon)/2}$, worse than any algebraic power (from paper: arXiv 2102.09618, Rem. 3.4; [[operator-learning-encode-reconstruct]]); PDE solution operators with a pseudo-spectral structure are emulated efficiently ([[fourier-neural-operator]]).
- **Other routes:** Barron-space targets and $L^2$ Fourier-basis rates (Thm 4.3 is a *linear* method, not a network); Mhaskar-type shallow results for smooth targets; these are named, not developed here.
- **Not covered:** *optimisation* (whether GD finds the good network) and *generalisation*. UA says a good $\theta$ exists, nothing about finding it; the PINN story of why training is slow is [[pinn-operator-preconditioning]].

## Recognition

- A claim of the form "there exists a network with error $\epsilon$" for an operator, PDE solution or residual: the proof will emulate a known scheme; ask what the scheme is and whether it costs $\epsilon^{-d/s}$ or polynomial in $d$.
- A statement that a method "has no curse of dimensionality": check which structure (expectation, low intrinsic dimension, Barron regularity) is being exploited.
- Quick sanity check of any rate $N^{-s/d}$: it is the finite-element or Fourier-truncation rate with $N$ degrees of freedom.

## Applications

- **PINN error chain, question 3 of 3 (approximation)** (L4 p20, p21): residual bounded by Sobolev-norm approximation error (arXiv 2104.08938).
- **Dimension-free PINNs for Kolmogorov PDEs** (L4 p13, p14; ActaNum Thm 4.24).
- **Last step of operator UA proofs**: an MLP approximates the finite map on Fourier coefficients ([[fourier-neural-operator]]; KLM Thm 2.5 as recorded in the unit proposal).
- **Operator-level curse** (LMK Rem. 3.4).
- [lecture] statement of UA only (L2 p20); no problem set in the local files.

Note (errata): the lecture attributes the Kolmogorov emulation to Dynkin's formula; the Acta Numerica text read here attributes the Monte Carlo emulation to the Feynman-Kac formula. The Thm 4.24 width exponent was garbled in extraction and is not reproduced. Thm 4.3 is stated in $H^k$, Thm 4.4 in $W^{k,\infty}$; the lecture's L4 p20 uses $W^{s,p}$.

## Facets

- statement
- derivation
- recognition
- applications
- ua-statement
- sobolev-rate-curse
- emulation-construction
- structured-targets-dimension-free
- operator-level-curse

## Miss notes

<!-- lg.py and Claude append short notes here about what went wrong in reviews. -->
