# Plan: winter break plan (the "winter break material")

Scope id: `winter-break-plan`. When Aryan says "teach me the winter break material (properly)", this is the plan: full-learning mode over the PDE / numerics / SciML curriculum, winter 2026-27.

The design lives in `plans/pde-curriculum.md`: the two streams, the hour and usefulness estimates, one home per topic, the level-5 targets, the cross-stream bridges, the level policy, and the target level of every concept (the "Target levels" list at the end). This file is the working plan: the order, the rules for running sessions, and the levels and progress as they change. Read both at the start of every session; update this one.

## Rules for this scope

- **Diagnostic first, always.** Every new unit (a lecture block, a course, a stream switch) starts with a 3-6 question diagnostic and no teaching, even if he says "teach me". He took 6.7720, 6.7220 and 18.S995 but does not remember the later parts well, so diagnose and don't assume. If he doesn't know a term, ask about the idea without the name.
- **Targets are minimums.** Level 5 for the level-5 targets, level 4 for the core, level 2 floor for boundary material. Good resting levels are 0, 2, 4 and 5. A 1 or a 3 found along the way gets pushed up when it's cheap (3 -> 4 especially). Never half-cover: a concept is either taken to its tier or recorded as not reached.
- **Level 2 is taught as an extension** of its level-4/5 prerequisites (each level-2 concept has a "Builds on:" line). Teach it from that base; don't teach it from scratch.
- **Brand-new math goes slowly:** term by term, what each piece of an equation does and why. Intuition alone isn't enough. For half-known material, content first and then a quiz is fine.
- **Two streams.** Each session stays in one region of the graph, and consecutive sessions alternate between the two active units. Spaced review from both streams runs alongside, and the cross-stream bridges (`shares_idea` edges) are the natural cold re-test questions.
- **Errata are part of the material.** Many concepts record places where the course notes are wrong; when a question touches one, the concept file is right and the notes are not.
- Provenance labels: "(taught directly)" and "(from paper)" content is less verified. "(optional depth)" is above the target and only for when it's useful.

## Order

Each phase runs two units in parallel (A = numerics stream, B = optimization -> solvers -> ML stream). Areas are the `lg.py` area ids; list a unit's concepts with `lg.py queue --area <area> --hops 0`.

**Phase 0: review (start here).**
- B1: `6.7720` (concentration, martingales, Markov chains / mixing / Poincare; trimmed lectures at level 2) alongside
- B2: `6.7220` (whole course; GD hierarchy, Nesterov, Newton, self-concordance, duality / KKT, proximal / splitting are the heavy parts).
- Then `18.S995` (NTK, spectral bias, GD stability, edge of stability, muP / mean field).

**Phase 1.**
- A: `18.303` (Laplacian spectra, eigenfunction expansions, Green's functions, FD / FEM basics, stability; waves / PML / dispersion at level 2).
- B: `nonlinear-solvers`, local part: Newton convergence, globalization (line search, damping, continuation), Broyden, Anderson. Can start once 6.7220's Newton block is solid.

**Phase 2.**
- A: `18.335` (conditioning, LU / QR / least squares, Arnoldi / Lanczos, CG, GMRES, preconditioning, Chebyshev, stationary iterations, multigrid, FFT, adjoints first exposure).
- B: `nonlinear-solvers`, Krylov part: inexact Newton, forcing terms, Newton-Krylov / JFNK, vector extrapolation. Starts only after 18.335's Krylov block (sync point).

**Phase 3.**
- A: `C6.4` (weak form, Lax-Milgram, Galerkin / Cea, error estimates, Aubin-Nitsche, Newton-Kantorovich, mixed / inf-sup; elasticity and Argyris skipped).
- B: `sciml`, first half: PINNs and their error analysis, operator learning, FNO, DeepONet, neural-operator theory (AISE L1-L7).

**Phase 4.**
- A: `inverse-problems` (adjoint method, Hessian actions, Gauss-Newton, Bayesian inversion at level 2).
- B: `sciml`, second half: transformers / graph operators, foundation models, diffusion / flow matching for PDEs, differentiable physics, solver-in-the-loop (AISE L8-L14 + PBDL).

If time runs short, the core path is Phase 0 trimmed, 18.303 + 18.335, Kelley, AISE, adjoints. Spring: 18.336 for credit, which then works as review.

## Session start

1. Pull, read this file and `plans/pde-curriculum.md`, check due reviews (`lg.py due`).
2. Pick up from "Where it stopped". If nothing has started, begin Phase 0 with the 6.7720 diagnostic.
3. Mix due reviews from other units in as the quick questions.

## Levels

(Fill in after each diagnostic: `id: level (what's missing)`, e.g. `gmres: 3 (hint: Arnoldi relation)`.)

- chernoff-mgf-method: 3 (hints: free parameter s, cost quadratic in s for small s; unaided: tensorizing, exponential family, cosh x <= e^{x^2})
- martingale-concentration: 2 (told: the reveal-one-at-a-time prediction M_k; his: |D_k| <= 1 by moving one ball, M_0/M_n, tower + induction after a nudge; told: general statement, he said increments must be independent of the past)
- optional-stopping: 3 (hint: a.s. finite T is not enough; told: how to formalize via P(T > k); his: E M_T = 0 gives 100/101, boundedness)
- spectral-contraction: 3 (hints: error evolves linearly by P so look for shapes it only rescales; write it as p_{j+1} = 2a p_j - p_{j-1}; his: second eigenvalue, antinode ordering, transfer matrix, a = cos(2 pi k/n), n^2)
- conductance-cheeger: 2 (told: lower bound via P(X_s = v) <= pi(v)/pi(S) at every time + union bound over steps; his: m^2 by lumping to 4 states, pi_A = 2 pi, what needed showing)
- reversibility-detailed-balance: 3 (hints: weights in the inner product, pi ~ degree; his: detailed balance from self-adjointness, orthogonality, cycle-product criterion; recall: the name)
- min-max-rayleigh: 3 (unaided, awaiting pushback: why the max is at an eigenvector)
- dirichlet-form-poincare: 3 (unaided so far: energy pair form, +-1 test function; still to do: variance pair form, Poincare as a statement for all f, chi^2 contraction, pushback)
- not probed yet: markov-chain-basics, coupling-method (relearn queue), subgaussian-subexponential, union-bound-epsilon-net, lipschitz-concentration-isoperimetry, path-coupling-dobrushin, gibbs-sampling, metropolis-hastings, data-augmentation-chains, and the level-2 trimmed block

## Misconceptions / habits seen

- 2026-12-21 (Q1): expected the centred per-edge MGF factor to be < 1; stopped before comparing it with the threshold e^t; used s = 1 only. Used P[X > t] = 1/2 P[X^2 > t^2] without stating symmetry.
- 2026-12-21 (Q1): plugged in s = 1/n by guess and mis-evaluated s*n^{3/2}; didn't optimize or check the scaling.

- 2026-12-23 (Q2): Markov vs independent increments mixed up (M_k is Markov here, D_k still dependent); defaults to computing the variance when an exponential tail is wanted.
- 2026-12-23: stops at exp(cost - gain) without choosing s (Q1 and Q2); when minimizing, inverted the vertex and didn't sanity-check the result in t.
- Diagnostic overall: rebuilds from scratch well (Chebyshev, one-ball swap bound, transfer matrix, lumping); needed the opening move given (reveal one at a time, shapes P rescales, flow across the cut); uses a statement without checking it applies (s scales both, E M_T = 0). Answer times include breaks, so don't read them as fluency.
- 2026-12-24: drops normalisations (conductance vs flow across the cut, minus signs in the energy); the structure is right each time.

## Come back to

- Recall bundle, start of next session (cheat sheet with errors): reversible vs symmetric P; Phi(S) conditional on being in S vs flow; test functions bound the gap from above; energy and variance ignore constants; Cheeger's two sides.
- conductance-cheeger, cold: slow-mixing proof for a new bottleneck; why the stationary start makes the bound hold at every time.
- spectral-contraction, cold: eigenvectors of the n-cycle / path from scratch, and why laziness is needed (eigenvalue -1 for even n). Bridge to discrete-laplacian-spectrum.
- martingale-concentration, cold, later session: what replaces independence in Azuma (conditional mean zero + uniform bound), where independence of the inputs is used, on a new function (e.g. LCS or chromatic number).
- chernoff-mgf-method, cold, later session: general tail P[X >= t] by minimizing over s, and what shape it has in t vs a fixed s; why centring kills the linear cost.

## Open items (not blocking)

- Deuflhard constants in affine-invariant-newton and natural-monotonicity-damping are from memory ("taught directly"): h0 < 2, the 1 - lambda/4 test, the ">= 4 lambda" retry, the 2/(1+sqrt(1+2h)) step. Check when the Deuflhard PDF is in sources/nonlinear-solvers/.
- inf-sup-babuska-brezzi: the 1D mixed-Poisson results and one slide erratum cite C6.4 slides that aren't local.
- martingale-concentration keeps one high-probability SGD application line; drop it if Aryan says so.

## Where it stopped

2026-12-23: 6.7720 diagnostic finished (5 questions). Proposed next: teach dirichlet-form-poincare (level-5 target), starting with a cold check of reversibility / self-adjointness and the Rayleigh quotient, then conductance-cheeger. Concentration half (chernoff, martingale, optional stopping): cold re-tests in a later session. 6.7220 diagnostic is the alternating unit after that.

2026-12-24: Poincare block started. Diagnostic Q1 (reversibility / self-adjointness on the 3-vertex path) done; Q2 (Rayleigh quotient) done; energy form derived; indicator test function (gap <= 2 Phi) done; cycle example (cuts vs smooth f, Cheeger's square) done; density h_t = p_t/pi and variance decay (fast mixing) asked. Next: a Poincare inequality proved for all f (variance pair form / paths), then pushback.
