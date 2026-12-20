# Ingest decisions (defaults proposed by Claude, pending Aryan's approval)

These resolve the agents' open questions. Each default can be overridden.

## Renames / merges (edge remaps applied when writing)

- `contraction-mapping-picard` (U14) + `contraction-mapping` (U13) -> one concept `contraction-mapping` (math-foundations).
- `self-concordance-ipm` (registry) -> split: `self-concordance` (target 5) and `interior-point-barrier` (target 4). Edges from mirror-descent-bregman, affine-invariant-newton -> `self-concordance`; from kkt-conditions, constraint-qualifications, lagrangian-duality, sdp-relaxation, continuation-homotopy -> `interior-point-barrier`.
- `mup-mean-field` -> `mup-width-scaling` (+ `mean-field-particle-limit` for particle / Wasserstein edges).
- `operator-learning-deeponet` -> renamed `operator-learning-encode-reconstruct`.
- `convex-conjugate-duality` edges about value functions / Slater-as-interiority / shadow prices -> `value-function-perturbation`.
- `kkt-conditions` edges about Slater / LICQ / MFCQ -> `constraint-qualifications`.
- `fd-stability-von-neumann` edges meaning "GD = forward Euler", "prox = backward Euler", "theta-scheme" -> `ode-stability-regions-stiffness`.
- `pinn-error-analysis` edge to `ntk-linearization` -> `pinn-operator-preconditioning`.
- `eigenvalue-algorithms-qr-iteration` edges about power method / Rayleigh quotient -> `power-inverse-rayleigh-iteration`.
- `sgd-analysis`: drop area 18.S995 (S995's SGD lives in `sgd-noisy-quadratic`); link the two by shares_idea.

## Splits accepted (agents' recommendations)

constraint-qualifications / kkt-conditions; convexity-calculus / convex-function-characterizations; value-function-perturbation / convex-conjugate-duality; subdifferential-calculus as its own concept; proximal-gradient as its own concept; separation-of-variables / eigenfunction-expansion; ode-stability-regions-stiffness / fd-stability-von-neumann; three-way eigen split (power-inverse-rayleigh-iteration, eigenvalue-perturbation-nonnormality, eigenvalue-algorithms-qr-iteration); approximate-jacobian-newton / inexact-newton-forcing; affine-invariant-newton / natural-monotonicity-damping; pinn-error-analysis / pinn-operator-preconditioning; mup-width-scaling / mean-field-particle-limit; path-coupling-dobrushin and union-bound-epsilon-net and riesz-map-dual-space and aubin-nitsche-duality and svd-low-rank-approximation and kronecker-sum-separable-operators as own concepts.

## Folded as facets

Euclidean projection (in convex-separation-farkas); saddle points (in lagrangian-duality); first-order lower bounds (in nesterov-acceleration); Moreau envelope (in proximal-point-resolvent); Bregman proximal gradient at the notes' depth (in mirror-descent-bregman); CFL (in fd-stability-von-neumann); d'Alembert (in method-of-characteristics); trust region at vocab (in line-search-globalization); CNO (in representation-equivalent-operators); weak-form PINN variants (in pinn-residual-training); martingale basics (first layer of martingale-concentration); fold vs bifurcation at vocab (in continuation-homotopy); exchangeable pairs only as the theme (in lipschitz-concentration-isoperimetry).

## Targets changed from the agents' drafts (to keep level 5 for the plan's list)

- To 4: convex-separation-farkas, convex-conjugate-duality, value-function-perturbation, augmented-lagrangian-admm, pdhg-preconditioned-ppm (the monotone-operator level-5 target is carried by proximal-point-resolvent), edge-of-stability-central-flows stays 5 but RMSProp flow / multi-eigenvalue SDCP are stretch; Adam's preconditioned EoS is core (PINN project).
- To 2: mean-field-particle-limit, gaussian-quadrature-orthogonal-polynomials, maximum-principle (stays 2), eigenvalue-perturbation-hellmann-feynman (stays 2), vector-extrapolation (stays 2), optimal-power-flow (stays 2; raise if power systems comes up), cache-blocking-cache-oblivious (stays 2; rehome to a GPU unit if one is made).
- 6.7220 is untrimmed by Aryan's choice: extreme-points-representations, sdp-relaxation, constraint-qualifications stay 4.
- Kept at 4 although the agents offered 2: optional-stopping, path-coupling-dobrushin, data-augmentation-chains, staggered-leapfrog-scheme, broyden-secant, sgd-noisy-quadratic, hermite-gaussian-expansion.
- newton-krylov-jfnk raised to 5 (the PDE workhorse; inexact-newton-forcing stays 5 as its engine).

## Depth calls

- Teach beyond the notes where an engine is only stated (proofs filled from the cited textbooks, flagged in the concept file): strongly convex Nesterov + restart; ADMM = DRS on the dual, PDHG step condition, proximal-gradient rate; Riesz, nD Poincare, interpolation estimate, Kantorovich; inf-sup finite-dimensional proofs with the closed-range step as stated fact.
- conductance-cheeger level 4 = statement + use; the hard direction is a stretch facet.
- No high-probability SGD facet; no randomized-NLA concept for now (JL stays an application of subgaussian-subexponential).
- Unverified Deuflhard / Kelley-survey formulas (U15) are taught flagged "unverified" until the PDFs are in sources/nonlinear-solvers/.

## Requests to Aryan (optional, improve sources)

- Deuflhard SSCM 35 and Kelley's Acta Numerica survey via MIT Libraries -> sources/nonlinear-solvers/.
- 18.S995 notes PDFs, HW1-3, quizzes, own notes, final-project write-up -> sources/18.S995/.
- C6.4 problem sheets 1, 3, 4 (no-solutions PDFs) -> sources/C6.4/.

## Later units (U12, U16, U18)

- `transformer-graph-operators` -> split into `operator-transformers-attention` and `graph-neural-operators`; U17's FNO edge goes to both.
- chebyshev-acceleration stays its own concept (target 4); the sqrt(kappa) explanation is owned by krylov-polynomial-argument (5), with nesterov-acceleration and momentum-heavy-ball as the non-Krylov routes.
- conjugate-gradient stays 5; multigrid-two-grid at 4 = two-grid analysis (smoothing + coarse-grid correction), V-cycle cost as a facet, AMG vocab.
- ccsa-conservative-approximation at 2.
- implicit-differentiation becomes a prereq of adjoint-method (already known from the implicit-layers tutorial); stays target 4. Gauss-Newton stays its own concept (4). Discretize-then-optimize vs optimize-then-discretize stays a facet of adjoint-method.
- U16 read Ghattas's own notes only partly (host blocked); substitutes are marked in the proposal.
- U12 Saad-derived equations and some bridge citations are from summaries or memory: verify when writing the concept files.
- Randomized NLA still has no home (U01 and U12 both flagged it): left out for now.

## Compressed plan (approved 2026-12-19: "ingest everything")

Courses: 6.7720 (trimmed) + 6.7220 (full) + 18.S995 (review); 18.303; 18.335J (incl. its Fall 2025 version for stationary iterations); Oxford C6.4 (Farrell notes); Kelley 2022 (companion notebooks on GitHub); ETH AISE (taught from primary papers on arXiv); spring 18.336. Papers are valid sources; some topics are taught directly (no course), marked "taught directly" with the papers/notes used.

- Dropped concepts: natural-monotonicity-damping, vector-extrapolation (U15).
- affine-invariant-newton: NOT a separate concept. Its material becomes facets: the affine-covariant Lipschitz condition / Kantorovich quantities in the problem's own norm -> newton-kantorovich (C6.4); the self-concordance link -> self-concordance (6.7220). Edges pointing at affine-invariant-newton remap to newton-kantorovich (theory) or self-concordance (geometry).
- continuation-homotopy: kept (target 4), area nonlinear-solvers, sourced from Kelley's notebooks (pseudo-arclength continuation for the H-equation) and the U15 proposal; fold vs bifurcation at vocab.
- Deuflhard, Saad's acceleration review, Kelley's Acta Numerica survey: not sources. U15 content that survives is taught directly, flagged.
- Ghattas course: kept only as its local files (regularization notes ch.1, calculus of variations ch.3, numopt, assignments). Adjoint theory home = Johnson's 18.335 notes (lec26-27); Hessian actions, Newton-CG and Bayesian inversion from Ghattas-Willcox Acta Numerica 2021 (local). bayesian-inversion-laplace kept at target 2.
- Area for the adjoint concepts stays inverse-problems (also tag 18.335 where Johnson is the source).
- Multigrid stays in 18.335 area (Fall 2025 notes if present, else taught directly) and is revisited in 18.336.
- Remaining textbook-only items (Trefethen & Bau proofs, Saad, Strang, LeVeque, Photonic Crystals): taught from the course notes; the textbook proof is marked "optional depth" or deferred to 18.336; never stated as verified.
- Targets live in plans/pde-curriculum.md (tier list), not in concept frontmatter.

## Correction (Aryan, 2026-12-19): compression = depth, not cuts

Compressing means more of the core goes to level 5 and boundary material is kept at level 2, taught as an extension of a strong level-4/5 base (which in practice behaves like level ~3.5). Nothing is dropped.

- Restored at target 2 (supersedes the "Dropped concepts" line above): natural-monotonicity-damping, vector-extrapolation, affine-invariant-newton (a short concept built on self-concordance and newton-kantorovich; the facets added there stay). Sources: the U15 proposal, labelled "(taught directly)" where Deuflhard/Saad are not local; Saad's acceleration review is a paper and may be cited "(from paper)".
- Promoted to level 5 (core the boundary rests on): arnoldi-lanczos, gmres, chebyshev-acceleration, multigrid-two-grid, fft-dft, svd-low-rank-approximation, eigenfunction-expansion, convex-conjugate-duality, anderson-acceleration, adjoint-hessian-action, implicit-differentiation.
- Target-2 concepts are still written correctly and completely at statement level, with explicit prereq edges to their level-4/5 base and a "Builds on:" line saying which base move it extends.
- U14 writer: add prereq newton-local-convergence to inexact-newton-forcing (requested by U07).
