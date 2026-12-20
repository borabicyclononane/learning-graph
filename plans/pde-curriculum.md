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

- 2026-12-19: plan agreed; sources for 6.7720 and 6.7220 committed; ingest proposals drafted (see plans/ingest-pde/). Concepts written only after Aryan approves.

## Level policy (Aryan, 2026-12-19)

- A target is a minimum, not a ceiling. Good resting levels are 0, 2, 4, 5. If a diagnostic or session shows a concept at 1 or 3, push it up opportunistically when it's cheap (3 -> 4 especially): more level 4 strengthens everything connected to it. Letting something fall back is rare (Aryan's interests are broad).
- "Concise" means fewer concepts held at level 4, not cut content. Level 2 resting on strong level-4/5 prereqs and taught as an extension of them acts like ~3.5.
- 6.7720 trimmed lectures are kept as level-2 concepts (not just an index).
- ETH AISE slides (all 14 lectures) are local in sources/sciml/aise-slides/.
