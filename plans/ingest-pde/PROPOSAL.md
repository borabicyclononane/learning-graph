# Consolidated ingest proposal (PDE curriculum)

134 new concepts + 6 existing 6.7810 concepts extended (area 6.7720 added). Targets after DECISIONS.md: 34 at level 5.

Full entries (move, engine, edges, sources) are in the U01-U18 files; DECISIONS.md lists merges, splits and target changes. Format: id (target) - title.

## 6.7720

- chernoff-mgf-method (4) - Chernoff's method: exponentiate, Markov, tensorize, optimize
- subgaussian-subexponential (4) - Sub-Gaussian and sub-exponential tails: the $\psi_2/\psi_1$ calculus and Bernstein
- union-bound-epsilon-net (4) - Union bound over a finite class or an $\varepsilon$-net (exponent vs log-count)
- martingale-concentration (4) - Doob martingale + Azuma-Hoeffding (bounded differences, McDiarmid)
- optional-stopping (4) - Optional stopping: find a zero-drift function, stop it, solve
- dirichlet-form-poincare (5) - Dirichlet form and Poincare inequality (spectral gap as a variance-vs-energy constant)
- conductance-cheeger (4) - Conductance and Cheeger's inequality (bottlenecks)
- lipschitz-concentration-isoperimetry (4) - Concentration of Lipschitz functions via isoperimetry (and via mixing)
- path-coupling-dobrushin (4) - Path coupling and Dobrushin's condition (Hamming contraction)
- data-augmentation-chains (4) - Chains from noise plus Bayesian recovery (Glauber, Swendsen-Wang, restricted Gaussian dynamics)
- markov-chain-basics (4) [extend existing] - Finite Markov chains: stationarity and ergodicity
- reversibility-detailed-balance (4) [extend existing] - Designing chains by detailed balance
- coupling-method (4) [extend existing] - The coupling method: TV, mixing time, coupling bounds
- spectral-contraction (5) [extend existing] - Spectral contraction bound on mixing
- gibbs-sampling (4) [extend existing] - Gibbs sampling (Glauber dynamics)
- metropolis-hastings (4) [extend existing] - Metropolis-Hastings (incl. MALA)

## 6.7220

- existence-coercivity-weierstrass (4) - Existence of minimizers: cut down to a compact set (Weierstrass)
- convexity-calculus (4) - Certifying convexity by construction: epigraphs and convexity-preserving operations
- convex-function-characterizations (4) - First- and second-order tests of convexity (restrict to a line)
- extreme-points-representations (4) - Inner vs outer descriptions: extreme points, Krein-Milman, exposed faces
- convex-separation-farkas (4) - Projection, separation and Farkas: certificates of non-membership
- tangent-normal-cone-optimality (4) - Geometric first-order optimality: tangent and normal cones
- constraint-qualifications (4) - Constraint qualifications: when the linearization captures the tangent cone
- kkt-conditions (5) - KKT conditions: from $-\nabla f\in N_\Omega$ to multipliers, solved by active-set cases
- lagrangian-duality (5) - Lagrangian duality: dual function, weak/strong duality, saddle points
- value-function-perturbation (4) - Perturbation and the value function: levels of strong duality, Slater, shadow prices
- convex-conjugate-duality (4) - Convex conjugates: biconjugate, Fenchel-Young, Fenchel-Rockafellar, polar and dual cones
- sdp-relaxation (4) - SDP relaxation of QCQPs and conic duality
- optimal-power-flow (2) - Optimal power flow: DCOPF pricing and ACOPF as a QCQP
- descent-lemma-rate-hierarchy (5) - Gradient descent analysis: upper model for progress, lower model for rate (geometric hierarchy, projected GD)
- nesterov-acceleration (5) - Nesterov acceleration via estimate sequences
- subdifferential-calculus (4) - Computing subdifferentials of nonsmooth convex functions
- subgradient-method (4) - The subgradient method: track distance, not function value
- sgd-analysis (4) - Stochastic (sub)gradient methods: the distance recursion in expectation
- mirror-descent-bregman (4) - Mirror descent and Bregman proximal methods: match the geometry
- proximal-point-resolvent (5) - Proximal point = resolvent = backward (implicit) step
- proximal-gradient (4) - Proximal gradient (forward-backward): gradient step on the smooth part, prox on the rest
- augmented-lagrangian-admm (4) - Augmented Lagrangian = proximal point on the dual; ADMM = one Gauss-Seidel sweep of it
- pdhg-preconditioned-ppm (4) - PDHG as preconditioned proximal point on the saddle operator
- newton-local-convergence (5) - Newton's method: error recursion and local quadratic convergence
- self-concordance (5) - Self-concordance: analyse Newton in the function's own local norm
- interior-point-barrier (4) - Barrier / path-following interior-point method

## 18.S995

- ntk-linearization (5) - Neural tangent kernel: linearize the network, train a kernel
- spectral-bias (5) - Spectral bias: kernel gradient descent fits top eigenfunctions first
- gd-quadratic-stability (5) - Spectral stability of GD: one scalar factor per eigenmode
- edge-of-stability-central-flows (5) - Edge of stability: self-stabilization and the central flow
- momentum-heavy-ball (5) - Heavy-ball momentum on quadratics: the companion matrix and √κ
- mup-width-scaling (4) - Width scaling by update-size bookkeeping (SP, NTK, μP)
- mean-field-particle-limit (2) - Mean-field limit: neurons as interacting particles
- sgd-noisy-quadratic (4) - SGD on a noisy quadratic: noise floor, schedules, averaging, critical batch size
- hermite-gaussian-expansion (4) - Hermite expansions: Gaussian correlations become power series
- index-model-overlap-dynamics (2) - Learning hidden directions: information exponent and staircases
- kernel-and-query-lower-bounds (2) - Lower bounds by counting effective dimensions (kernels, SQ, CSQ)

## 18.303

- pde-operators-as-linear-algebra (5) - Transposing differential operators: adjoints, self-adjointness and definiteness by integration by parts
- eigenfunction-expansion (4) - Diagonalize, then treat the operator as a number (Poisson, heat, wave)
- separation-of-variables (4) - Separation of variables: product ansatz for eigenfunctions in symmetric domains
- min-max-rayleigh (5) - Rayleigh quotient and the min-max (variational) principle
- discrete-laplacian-spectrum (5) - Exact spectrum of the finite-difference Laplacian and what it controls
- greens-functions-distributions (4) - Green's functions as operator inverses (with delta functions and distributions)
- finite-difference-operators (4) - Building finite-difference matrices: Taylor accuracy, staggered differences, boundary rows
- kronecker-sum-separable-operators (4) - Multi-D grids by Kronecker products: assembly, vec trick, Kronecker-sum spectra, fast solvers
- maximum-principle (2) - Maximum principle and positivity (mean value, comparison, M-matrices)
- method-of-characteristics (4) - Method of characteristics for first-order linear PDEs
- integral-equations-born-series (2) - Integral equations from Green's functions: images, boundary sources, Born series
- ode-stability-regions-stiffness (5) - Absolute stability of time-steppers: amplification factor, stability region, stiffness
- fd-stability-von-neumann (5) - Consistency + stability = convergence: Lax equivalence, von Neumann analysis, CFL
- wave-equation-energy (4) - Wave equations as anti-Hermitian first-order systems: unitary evolution and conserved energy
- staggered-leapfrog-scheme (4) - Staggered grids and leapfrog time-stepping for wave systems
- dispersion-group-velocity (2) - Dispersion relations, phase velocity and group velocity
- waveguide-modes-evanescent (2) - Waveguides: separable modes, reduced eigenproblems, evanescent waves, total internal reflection
- pml-complex-stretching (2) - Perfectly matched layers: absorbing layers by complex coordinate stretching
- eigenvalue-perturbation-hellmann-feynman (2) - First-order eigenvalue perturbation and Hellmann-Feynman
- symmetry-simultaneous-eigenfunctions (2) - Symmetry: commuting symmetry operators and simultaneous eigenfunctions

## 18.335

- conditioning-condition-number (5) - Conditioning: condition numbers, norms and perturbation bounds
- floating-point-backward-stability (4) - Floating-point error analysis and backward stability
- svd-low-rank-approximation (4) - The SVD: reading norms, rank, conditioning and best low-rank approximations off singular values
- qr-least-squares (4) - Orthogonal triangularization: QR (Householder, Givens, Gram-Schmidt) for least squares
- lu-cholesky-pivoting (4) - Gaussian elimination as PA = LU: pivoting, growth, Cholesky and structured solvers
- power-inverse-rayleigh-iteration (4) - Power, inverse and Rayleigh-quotient iteration
- eigenvalue-perturbation-nonnormality (4) - Eigenvalue sensitivity: Schur form, normality, Bauer-Fike, Gershgorin, pseudospectra
- eigenvalue-algorithms-qr-iteration (2) - The shifted QR algorithm (Hessenberg reduction, shifts, deflation)
- cache-blocking-cache-oblivious (2) - Cache complexity: blocking and cache-oblivious divide-and-conquer
- trapezoid-aliasing-chebyshev (4) - Spectral quadrature: the trapezoidal rule by aliasing, Clenshaw-Curtis and Chebyshev approximation
- gaussian-quadrature-orthogonal-polynomials (2) - Gaussian quadrature from orthogonal polynomials (Golub-Welsch)
- fft-dft (4) - The discrete Fourier transform and the FFT (Cooley-Tukey)
- stationary-iterations-splitting (5) - Splitting iterations: write $A=M-N$, iterate $Mx_{k+1}=Nx_k+b$, read the rate off $\rho(M^{-1}N)$
- multigrid-two-grid (4) - Multigrid: smooth the oscillatory error, correct the smooth error on a coarse grid
- arnoldi-lanczos (4) - Arnoldi and Lanczos: orthonormalise the Krylov sequence, project, read off Ritz values
- krylov-polynomial-argument (5) - The Krylov polynomial argument: an $n$-step Krylov method is the best degree-$n$ polynomial, so bound it by one you can write down
- conjugate-gradient (5) - Conjugate gradient: minimise the energy over the whole Krylov space, with a three-term recurrence
- gmres (4) - GMRES: Arnoldi basis plus a small Hessenberg least-squares problem
- chebyshev-acceleration (4) - Chebyshev acceleration: run the optimal polynomial as a three-term recurrence when you know the spectral interval
- preconditioning (5) - Preconditioning: change the problem so its spectrum is clustered, using a cheap approximate inverse
- sparse-direct-fill-in (4) - Sparse direct solvers: elimination on the matrix graph, ordering to limit fill
- ccsa-conservative-approximation (2) - Conservative convex separable approximations (CCSA/MMA): trust a convex model, solve it through its dual

## C6.4

- sobolev-weak-derivatives (4) - Weak derivatives and Sobolev spaces: choosing the space
- weak-formulation-lax-milgram (5) - Weak formulation and the Lax-Milgram theorem
- poincare-friedrichs-coercivity (5) - Proving coercivity: Poincaré-Friedrichs and friends
- galerkin-cea-quasioptimality (5) - Galerkin orthogonality and Céa's lemma
- fe-construction-assembly (4) - Building finite element spaces and assembling the system
- fe-interpolation-error-estimates (4) - Interpolation error, regularity and convergence rates
- aubin-nitsche-duality (4) - Duality arguments: Aubin-Nitsche and error in a weaker norm
- newton-kantorovich (5) - Newton in function space and the Kantorovich theorem
- inf-sup-babuska-brezzi (4) - Inf-sup stability: noncoercive and saddle-point problems
- riesz-map-dual-space (4) - Primal vs dual: the Riesz map, dual norms and mesh-independent iterations
- contraction-mapping (4) - Banach contraction mapping principle

## nonlinear-solvers

- inexact-newton-forcing (5) - Inexact Newton: the forcing term and how accurately to solve for the step
- approximate-jacobian-newton (4) - Perturbed Newton: Jacobian and function errors (chord, Shamanskii, finite differences, mixed precision)
- newton-krylov-jfnk (5) - Newton-Krylov (Jacobian-free Newton-Krylov)
- line-search-globalization (4) - Globalizing Newton: Armijo line search on the residual norm (trust region as variant)
- pseudo-transient-continuation (4) - Pseudo-transient continuation (Ψtc): follow pseudo-time to the stable steady state
- anderson-acceleration (4) - Anderson acceleration (Anderson(m), DIIS, Pulay mixing)
- broyden-secant (4) - Broyden's method: secant updates and least change (BFGS as the optimization relative)
- affine-invariant-newton (5) - Affine-invariant Newton analysis: Lipschitz constants and Kantorovich quantities in the problem's own norm
- natural-monotonicity-damping (4) - Error-oriented global Newton: natural level function, natural monotonicity test, adaptive damping
- continuation-homotopy (4) - Continuation: predictor-corrector path following, pseudo-arclength through folds
- vector-extrapolation (2) - Sequence and vector extrapolation: Aitken, Shanks, RRE/MPE

## inverse-problems

- adjoint-method (5) - The adjoint method: gradients of a constrained objective at the cost of one extra (transposed) solve
- adjoint-hessian-action (4) - Hessian-vector products by second-order adjoints (incremental forward + incremental adjoint), fed to CG
- gauss-newton-least-squares (4) - Gauss-Newton and Levenberg-Marquardt: drop the residual-curvature term
- tikhonov-regularization (4) - Regularizing an ill-posed problem: spectral filtering (TSVD, Tikhonov) and choosing the parameter
- bayesian-inversion-laplace (2) - Bayesian inversion: MAP = Tikhonov, and the Laplace (Gaussian) posterior from the Hessian
- implicit-differentiation (4) - Implicit differentiation: differentiate the equation, not the solver (IFT, DEQs, argmin layers)

## sciml

- pinn-residual-training (4) - PINNs: train a network by squaring the PDE residual
- pinn-error-analysis (4) - Residual-based error bounds for PINNs (stability + quadrature)
- pinn-operator-preconditioning (5) - Operator preconditioning view of PINN training (conditioning of $\mathcal D^*\mathcal D$)
- operator-learning-encode-reconstruct (4) - Operator learning by encode-approximate-reconstruct (DeepONet)
- fourier-neural-operator (5) - Fourier neural operator (kernel-integral layers parametrised in Fourier space)
- representation-equivalent-operators (4) - Continuous-discrete equivalence and ReNOs (aliasing in operator learning)
- universal-approximation-rates (2) - Approximation by neural networks: emulate a classical scheme, count parameters
- operator-transformers-attention (4) - Attention as a nonlinear kernel-integral operator (operator transformers, ViT/Swin patching, scOT)
- graph-neural-operators (4) - Message passing on graphs as a discretised kernel integral (GNO, RIGNO, GAOT/MAGNO, GINO)
- time-conditioned-operator-learning (4) - Time-dependent operator learning: lead-time conditioning and all2all training via the semigroup property
- pde-foundation-model-finetuning (4) - Pretrain on a few diverse PDE operators, fine-tune on new physics (Poseidon); sample complexity and EG/AG
- diffusion-models-pde (4) - Generative (diffusion) surrogates for chaotic multiscale PDEs: learn the conditional law, not the mean
- flow-matching (4) - Flow matching: regress the velocity of a chosen interpolation path, then integrate the ODE
- diffusion-posterior-guidance (4) - Solving inverse problems by steering a pretrained diffusion / flow model with a differentiable simulator
- differentiable-physics-training (4) - Differentiable physics: backpropagate through a numerical solver to train (or optimise) through it
- solver-in-the-loop-correction (4) - Solver-in-the-loop: train a learned correction by unrolling it with the coarse differentiable solver
- scale-invariant-physics-updates (2) - Improved gradients for physics: inversion for scale invariance (inverse-simulator SIP updates, half-inverse gradients)
