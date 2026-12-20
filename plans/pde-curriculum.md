# Plan: PDE / numerics / SciML foundation (winter 2026-27 onward)

Goal: a base broad enough to think clearly about any project in numerical PDEs x iterative solvers x ML, and to read and replicate papers. Courses and books are references; learning happens through the tutor (full learning, then review). Project specifics deliberately left out.

Decided 2026-12-19 (chat). Rules: diagnostic before every new section; coverage tiers (vocab = level 2, goal = level 4, level 5 for the targets below); never half-cover.

## Two parallel streams

Streams run side by side so cross-stream bridges give spaced repetition.

**Stream A (numerics):** 18.303 -> 18.335J -> C6.4 (all but elasticity / Argyris) -> adjoints (Ghattas). Spring: 18.336 (taken for credit) + LeVeque FD book (stiffness, absolute stability).

**Stream B (optimization -> solvers -> ML):** 6.7720 (trimmed) alongside 6.7220 (full) -> 18.S995 -> Kelley + Deuflhard (+ Saad acceleration review) -> ETH AISE + selected PBDL chapters.

Sync point: Kelley's Newton-Krylov needs 18.335's Krylov block. C6.4's Newton-Kantorovich chapter sits beside Kelley/Deuflhard. AISE starts once the Newton-Krylov core is done, overlapping the back half of Deuflhard. Aryan does not remember the later parts of 6.7720 and 6.7220 well: diagnose, don't assume.

## Scope and estimates (rough; recalibrate from timing data)

Usefulness = chance an idea from the block gets used in a project decision or to understand a paper within ~a year.

- **6.7720** (~10 h, trimmed): concentration, Chernoff, sub-Gaussian, martingales, optional stopping (lec06-11) ~60%; Markov chains, MCMC, mixing, spectral gap, Poincare, conductance, isoperimetry (lec17-21) ~70%. Trimmed to an index only (not ingested): lec01-05 (moments, branching, broadcast, LLL, Shannon), lec12-16 (cliques, Janson, giant component, contiguity, graphical models), lec22-23, lec26 (geometry of polynomials, local sampling): <10%. lec24-25 not in the source zip.
- **6.7220** (~30 h, full, not trimmed by Aryan's choice): GD hierarchy, Nesterov, Newton, self-concordance ~85%; convexity, duality, KKT ~75%; proximal point, ADMM, PDHG, monotone operators ~60%; stochastic / subgradient ~40%; IPM ~30%; mirror descent / Bregman ~25%; conic / SDP / QCQP ~15% (OPF lecture higher if power systems comes in). Lecture 13 not in the source zip.
- **18.S995** (~12 h): NTK and spectral bias ~60%; GD stability, edge of stability, central flows ~50%; muP / mean field ~30%; single/multi-index feature learning ~15%. Notes posted only for some lectures; later lectures from papers.
- **18.303** (~28 h trimmed): Laplacian spectra, eigenfunction expansions, Green's functions, FD and FEM basics, stability ~90%; waveguides, PML, dispersion ~15% (vocab).
- **18.335J** (~35 h trimmed): Krylov, preconditioning, conditioning ~95%; adjoints ~80%; FFT / quadrature ~50%; eigenvalue algorithms ~30%; caches ~20% (vocab). Stationary iterations and multigrid filled in from Saad / the Fa2025 18.335 page.
- **C6.4** (~30 h): weak form, Lax-Milgram, Galerkin ~75%; Newton-Kantorovich ~50%; Cea / error estimates ~45%; mixed / inf-sup ~35%; elasticity, Argyris ~10% (skipped).
- **Nonlinear solvers**: Kelley ~30 h ~85%; Deuflhard ~25 h ~50%; Saad acceleration review ~5 h ~50%.
- **Adjoints (Ghattas)** (~20 h): adjoints and Hessians ~85%; Bayesian inversion ~25%.
- **SciML**: ETH AISE ~30 h ~95%; selected PBDL ~10 h ~80%.

Total ~260 h. Core path if time runs short: trimmed Phase 0, 18.303 + 18.335, AISE, Kelley, adjoints (~175 h).

## One home per topic (avoid re-learning)

- Newton: home 6.7220 (local analysis, self-concordance) then Kelley (inexact / Newton-Krylov / globalization); 18.335, C6.4 ch12, Deuflhard are new angles.
- Adjoints: home Ghattas; 18.335 is the first exposure.
- Krylov and multigrid: home 18.335 + Saad; 18.336 in spring is review.
- Proximal / splitting: home 6.7220 (ECE236C dropped: 6.7220 covers it).
- Markov chains / mixing: home 6.7810 concepts already in the graph; 6.7720 extends them.

## Level-5 targets (know cold)

- Spectral view of an iteration (Jacobi, GD on quadratics, Markov chain mixing, S995 stability on linear regression).
- Conditioning and the sqrt(kappa) phenomenon (heavy ball, Nesterov, Chebyshev, CG).
- Krylov polynomial view and preconditioning.
- Proximal point = resolvent = implicit Euler; monotone-operator view of ADMM / PDHG.
- Stability, unified: GD step-size limits, edge of stability, von Neumann, CFL, ODE stability regions.
- Newton: local quadratic convergence, affine invariance / self-concordance, Newton-Kantorovich.
- Duality and KKT.
- Discrete Laplacian spectrum, Poincare inequality, energy norm (incl. the Markov-chain Poincare from 6.7720).
- Weak form, Lax-Milgram, Galerkin orthogonality.
- Adjoint method.
- Spectral bias and NTK.
- FNO structure and discretization invariance.

## Cross-stream bridges (shares_idea edges to build)

- Proximal point step x+ = x - h grad f(x+) is backward Euler on gradient flow (6.7220 lec22 <-> time integration / stiffness).
- Self-concordance (6.7220 lec25) <-> affine-invariant Newton (Deuflhard).
- Dirichlet form / Poincare inequality / I-P "the Laplacian" (6.7720 lec20) <-> discrete Laplacian spectrum (18.303) <-> Poincare-Friedrichs coercivity (C6.4).
- Jacobi on a graph Laplacian is a lazy random walk: spectral gap = convergence rate (6.7720 <-> 18.335 stationary iterations).
- Glauber dynamics for a Gaussian = randomized Gauss-Seidel (6.7720 / 6.7810 Gibbs <-> 18.335).
- GD = forward Euler on gradient flow; S995 stability on linear regression <-> stability regions / CFL; edge of stability past it.
- Momentum / heavy ball (S995, 6.7220 Nesterov) <-> Chebyshev iteration <-> CG.
- Sparse direct fill-in (18.335) <-> elimination-graph-chordality (6.7810).
- Diffusion models for PDEs (AISE) <-> tweedie-denoising, time-reversal-diffusion (6.7810).

## Status

- Working plan for studying: plans/winter-break-plan.md ("teach me the winter break material properly").

- 2026-12-19: plan agreed; sources for 6.7720 and 6.7220 committed; ingest proposals drafted (see plans/ingest-pde/). Concepts written only after Aryan approves.

## Level policy (Aryan, 2026-12-19)

- A target is a minimum, not a ceiling. Good resting levels are 0, 2, 4, 5. If a diagnostic or session shows a concept at 1 or 3, push it up opportunistically when it's cheap (3 -> 4 especially): more level 4 strengthens everything connected to it. Letting something fall back is rare (Aryan's interests are broad).
- "Concise" means fewer concepts held at level 4, not cut content. Level 2 resting on strong level-4/5 prereqs and taught as an extension of them acts like ~3.5.
- 6.7720 trimmed lectures are kept as level-2 concepts (not just an index).
- ETH AISE slides (all 14 lectures) are local in sources/sciml/aise-slides/.


## Target levels (minimums; see level policy)

**Level 5** (44): adjoint-hessian-action, adjoint-method, anderson-acceleration, arnoldi-lanczos, chebyshev-acceleration, conditioning-condition-number, conjugate-gradient, convex-conjugate-duality, descent-lemma-rate-hierarchy, dirichlet-form-poincare, discrete-laplacian-spectrum, edge-of-stability-central-flows, eigenfunction-expansion, fd-stability-von-neumann, fft-dft, fourier-neural-operator, galerkin-cea-quasioptimality, gd-quadratic-stability, gmres, implicit-differentiation, inexact-newton-forcing, kkt-conditions, krylov-polynomial-argument, lagrangian-duality, min-max-rayleigh, momentum-heavy-ball, multigrid-two-grid, nesterov-acceleration, newton-kantorovich, newton-krylov-jfnk, newton-local-convergence, ntk-linearization, ode-stability-regions-stiffness, pde-operators-as-linear-algebra, pinn-operator-preconditioning, poincare-friedrichs-coercivity, preconditioning, proximal-point-resolvent, self-concordance, spectral-bias, spectral-contraction, stationary-iterations-splitting, svd-low-rank-approximation, weak-formulation-lax-milgram

**Level 4** (75): approximate-jacobian-newton, aubin-nitsche-duality, augmented-lagrangian-admm, broyden-secant, chernoff-mgf-method, conductance-cheeger, constraint-qualifications, continuation-homotopy, contraction-mapping, convex-function-characterizations, convex-separation-farkas, convexity-calculus, coupling-method, data-augmentation-chains, differentiable-physics-training, diffusion-models-pde, diffusion-posterior-guidance, eigenvalue-perturbation-nonnormality, existence-coercivity-weierstrass, extreme-points-representations, fe-construction-assembly, fe-interpolation-error-estimates, finite-difference-operators, floating-point-backward-stability, flow-matching, gauss-newton-least-squares, gibbs-sampling, graph-neural-operators, greens-functions-distributions, hermite-gaussian-expansion, inf-sup-babuska-brezzi, interior-point-barrier, kronecker-sum-separable-operators, line-search-globalization, lipschitz-concentration-isoperimetry, lu-cholesky-pivoting, markov-chain-basics, martingale-concentration, method-of-characteristics, metropolis-hastings, mirror-descent-bregman, mup-width-scaling, operator-learning-encode-reconstruct, operator-transformers-attention, optional-stopping, path-coupling-dobrushin, pde-foundation-model-finetuning, pdhg-preconditioned-ppm, pinn-error-analysis, pinn-residual-training, power-inverse-rayleigh-iteration, proximal-gradient, pseudo-transient-continuation, qr-least-squares, representation-equivalent-operators, reversibility-detailed-balance, riesz-map-dual-space, sdp-relaxation, separation-of-variables, sgd-analysis, sgd-noisy-quadratic, sobolev-weak-derivatives, solver-in-the-loop-correction, sparse-direct-fill-in, staggered-leapfrog-scheme, subdifferential-calculus, subgaussian-subexponential, subgradient-method, tangent-normal-cone-optimality, tikhonov-regularization, time-conditioned-operator-learning, trapezoid-aliasing-chebyshev, union-bound-epsilon-net, value-function-perturbation, wave-equation-energy

**Level 2** (30): affine-invariant-newton, bayesian-inversion-laplace, branching-process-exploration, cache-blocking-cache-oblivious, ccsa-conservative-approximation, contiguity-planting, dispersion-group-velocity, eigenvalue-algorithms-qr-iteration, eigenvalue-perturbation-hellmann-feynman, gaussian-quadrature-orthogonal-polynomials, index-model-overlap-dynamics, integral-equations-born-series, janson-inequality, kernel-and-query-lower-bounds, local-lemma, local-sampling, maximum-principle, mean-field-particle-limit, natural-monotonicity-damping, optimal-power-flow, pml-complex-stretching, probabilistic-method-random-construction, real-stable-polynomials-negative-dependence, scale-invariant-physics-updates, second-moment-method, spatial-mixing-tree-recursion, symmetry-simultaneous-eigenfunctions, universal-approximation-rates, vector-extrapolation, waveguide-modes-evanescent

Concepts from 6.7810 and new ids not in this list keep their existing handling (no new minimum set here).
