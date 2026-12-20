---
id: adjoint-hessian-action
title: Hessian actions by second-order adjoints (incremental forward + incremental adjoint), fed to CG
areas: [inverse-problems, nonlinear-solvers]
prereqs: [adjoint-method, conjugate-gradient, newton-local-convergence, inexact-newton-forcing]
confusable: [gauss-newton-least-squares, adjoint-method]
shares_idea: [newton-krylov-jfnk, inexact-newton-forcing, preconditioning, krylov-polynomial-argument, svd-low-rank-approximation, gaussian-elimination-schur, edge-of-stability-central-flows, riesz-map-dual-space, conjugate-gradient]
sources: [sources/inverse-problems/ghattas-willcox-acta-2021.pdf#p17-p25, sources/inverse-problems/ghattas-willcox-acta-2021.pdf#p31-p33, sources/inverse-problems/ghattas-willcox-acta-2021.pdf#p35, sources/inverse-problems/ghattas-willcox-acta-2021.pdf#p43-p53, sources/inverse-problems/ghattas-willcox-acta-2021.pdf#p56-p59, sources/inverse-problems/assignment2.pdf#p2, sources/inverse-problems/assignment3.pdf#p3, sources/inverse-problems/assignment4.pdf#p1-p2, sources/inverse-problems/assignment5.pdf#p2, sources/inverse-problems/spectrum_hessian.pdf#p5-p8, sources/inverse-problems/notes_ch3.pdf#p4, https://github.com/hippylib/hippylib/blob/0a3a7e3/tutorial/2_PoissonDeterministic.ipynb#cell0, https://github.com/hippylib/hippylib/blob/0a3a7e3/tutorial/2_PoissonDeterministic.ipynb#cell14, https://github.com/hippylib/hippylib/blob/0a3a7e3/hippylib/algorithms/NewtonCG.py#L30-L58, https://github.com/hippylib/hippylib/blob/0a3a7e3/hippylib/algorithms/NewtonCG.py#L190-L216, https://courant.nyu.edu/~stadler/papers/PetraStadler11.pdf#sec2.3-2.6, https://wp.math.ncsu.edu/rna/wp-content/uploads/sites/7/2019/06/adjoint_based_gradient_and_hessian.pdf#sec2-3]
---

## Statement

The move: for Newton on a PDE-constrained objective, **never form the reduced Hessian**. It is dense, and each column costs a pair of linearized PDE solves. GW's ice-sheet example: one linearized solve takes about a minute on 1024 cores, so a $10^6$-parameter Hessian would take about two years. Instead compute its **action** $H\tilde m$ by differentiating the gradient once more in the direction $\tilde m$. Take a Lagrangian whose "objective" is the gradient expression and whose constraints are the forward and adjoint equations. Its multipliers are the **incremental state** $\tilde u$ and the **incremental adjoint** $\tilde p$. One Hessian action costs **two linearized solves** (steady case), and CG needs only actions.

Discrete form (hIPPYlib tut2 cell 14; Petra-Stadler eqs 2.11-2.12b). Notation: $A=\partial_u(\text{state residual})$, $C=\partial_m(\text{state residual})$, $W_{\cdot\cdot}$ = second-derivative blocks of the Lagrangian $\mathcal L=J+p^T(\text{residual})$, $R$ = regularization Hessian:
$$\hat u=-A^{-1}C\hat m,\qquad \hat p=-A^{-T}(W_{uu}\hat u+W_{um}\hat m),\qquad \boxed{H\hat m=(R+W_{mm})\hat m+C^T\hat p+W_{mu}\hat u}$$
Equivalently $H=R+C^TA^{-T}(W_{uu}A^{-1}C-W_{um})-W_{mu}A^{-1}C$ (Petra-Stadler 2.12b, writing $a$ for $m$).

Read it as: the Hessian action is the gradient formula linearized. The forward solve sees the perturbation $\hat m$ through $\hat u$. The adjoint solve sees it through $\hat p$. Both reuse the operators (and factorizations) of the forward and adjoint problems.

**Newton-CG** (GW §3.2, PDF p21-22). Solve $H_kp_k=-g_k$ by preconditioned CG with one Hessian action per CG step:
- stop at negative curvature $d_i^TH_kd_i\le0$ (use the current iterate, or $-g$ at the first step);
- stop when $\|H_kp^i_k+g_k\|\le\eta_k\|g_k\|$, where $\eta_k=0.5$ gives linear, $\min(0.5,\sqrt{\|g_k\|})$ superlinear, and $\min(0.5,\|g_k\|)$ quadratic convergence;
- precondition with $H_{reg}$; then Armijo backtracking.

The cost of the whole inversion is read off the spectrum of the **regularization-preconditioned misfit Hessian**: CG needs $O(r)$ iterations, where $r$ = number of eigenvalues above $\beta$, and $r$ is mesh-independent.

## Why it works

1. **Second-order adjoint, discrete** (taught directly; checked against hIPPYlib tut2 cell 14). Reduced objective $J(m)=f(u(m),m)$ with $r(u,m)=0$. Gradient (from [[adjoint-method]], Lagrangian sign): $g(m)=f_m^T+C^Tp$ with $A^Tp=-f_u^T$. Differentiate along $\hat m$:
   - the state: $A\hat u+C\hat m=0$, so $\hat u=-A^{-1}C\hat m$;
   - the adjoint equation $A^Tp+f_u^T=0$, all of whose $u,m$-dependence is collected in $W_{uu}=f_{uu}+p\cdot r_{uu}$ and $W_{um}=f_{um}+p\cdot r_{um}$: $A^T\hat p+W_{uu}\hat u+W_{um}\hat m=0$;
   - the gradient itself: $dg=W_{mm}\hat m+W_{mu}\hat u+C^T\hat p$ ($W_{mm}$ includes the regularization $R$).

   Eliminating $\hat u,\hat p$ gives 2.12b. That is a Schur complement of the full-space KKT matrix $\begin{bmatrix}W_{uu}&W_{um}&A^T\\W_{mu}&R+W_{mm}&C^T\\A&C&0\end{bmatrix}$ ([[gaussian-elimination-schur]]).
2. **Second-order adjoint, continuous** (GW §5.3, PDF pp. 43-48). For the ADR problem of [[adjoint-method]], the Hessian Lagrangian $\mathcal L^h$ (5.18) has four parts:
   - the two Fréchet derivatives (5.13), (5.15) in direction $(\tilde m_\kappa,\tilde m_0)$;
   - the weak forward equation with multiplier $\tilde p$;
   - the weak adjoint equation with multiplier $\tilde u$;
   - the initial-condition terms, with $q$ replaced by $p(0,x)$ and $p\in U$ now known to vanish on $\partial\Omega$.

   Its variations give:
   - $\delta_p$: **incremental forward** (5.20), $\tilde u_t+v\cdot\nabla\tilde u-\nabla\cdot(m_\kappa\nabla\tilde u)+3cu^2\tilde u=\nabla\cdot(\tilde m_\kappa\nabla u)$, $\tilde u=0$ on $\partial\Omega$, $\tilde u|_{t=0}=-\tilde m_0$ as printed ($+\tilde m_0$ once the (5.15) sign slip is fixed, see errata). This is the linearized forward operator, with source = $-$(variation of the forward residual in direction $\tilde m$).
   - $\delta_u$: **incremental adjoint** (5.22), $-\tilde p_t-\nabla\cdot(\tilde pv)-\nabla\cdot(m_\kappa\nabla\tilde p)+3cu^2\tilde p=-B^*B\tilde u-6cpu\tilde u+\nabla\cdot(\tilde m_\kappa\nabla p)$, $\tilde p=0$ on $\partial\Omega$, $\tilde p|_{t=T}=0$. The operator is identical to the adjoint operator (already linear in $p$). The source is $-$(linearization of the adjoint residual in $u$ and $m$). If observations were at $t=T$ or on $\partial\Omega$, $B$ would move into the terminal condition or BC.
   - $\delta_{m}$: the **Hessian action**, block row by row: $(\hat m_\kappa,H_{\kappa\kappa}\tilde m_\kappa+H_{\kappa0}\tilde m_0)=\beta_\kappa\int\nabla\hat m_\kappa\cdot\nabla\tilde m_\kappa+\int_0^T\!\!\int\hat m_\kappa[\nabla u\cdot\nabla\tilde p+\nabla\tilde u\cdot\nabla p]$ (5.23) and $(\hat m_0,H_{0\kappa}\tilde m_\kappa+H_{00}\tilde m_0)=\beta_0\int\nabla\hat m_0\cdot\nabla\tilde m_0-\int\hat m_0\tilde p(0,x)$ (5.24). Strong forms (5.25-5.26).

   Recipe (GW p48): (1) forward $u$; (2) adjoint $p$; (3) incremental forward $\tilde u$; (4) incremental adjoint $\tilde p$; (5) evaluate. Steps 1-2 are shared with the gradient. Steps 3-4 are repeated per CG iteration.
3. **Signs.** With the Lagrangian sign ($\mathcal L=J+\langle p,r\rangle$), the incremental variables are the true linearizations: $\tilde u=\delta u$ (the source $+\nabla\cdot(\tilde m_\kappa\nabla u)$ in (5.20) is exactly the linearized forward equation) and $\tilde p=\delta p$ (the source of (5.22) is exactly the linearized adjoint equation). Then (5.23) is the linearization of (5.13). hIPPYlib's discrete $\hat u=-A^{-1}C\hat m$ is the same thing. The one exception in GW is the initial-condition block, where a sign slip in (5.15) propagates to $\tilde u|_{t=0}=-\tilde m_0$ (see the erratum note). Check it on the toy case $u_t=0$, $Bu=u$: then $\phi'(m_0)=\int_0^T(m_0-d)dt$ while the adjoint gives $p(0)=-\int_0^T(u-d)dt$, so the misfit gradient is $-p(0)$. That matches $\lambda=-p$ and the neural-ODE adjoint's $\lambda_v=\lambda(0)$. Track signs per source, never across sources (find-the-flaw item).
4. **Why CG converges fast and mesh-independently** (GW §3.2, PDF p23-25). CG minimizes $\|e_i\|_H^2=\sum_j\lambda_j[P_i(\lambda_j)]^2\xi_j^2$ over degree-$i$ polynomials with $P_i(0)=1$ (3.5-3.6), so it kills large, clustered, well-represented eigenvalues first ([[krylov-polynomial-argument]]). $H=H_{data}+\beta H_{reg}$. $H_{data}$ is (discretized) compact; $H_{reg}$ is an elliptic operator, so $H_{reg}^{-1}$ is compact too. Preconditioned system (3.7): $(H_{reg}^{-1}H_{data}+\beta I)p_k=-H_{reg}^{-1}g_k$, a second-kind Fredholm form (identity + compact). For such operators CG is superlinear and its iteration count is independent of $n_m$: $O(r)$ iterations for the $r$ eigenvalues above $\beta$, then the cluster at $\beta$ goes quickly. Mesh-independent Newton iterations + mesh-independent CG iterations + inexactness gives a parameter-dimension-independent number of PDE solves.
5. **Spectral decay arithmetic** (GW p24-25). Poisson source inversion: $F$ eigenvalues $\sim j^{-2}$; data-misfit Hessian $F^*F\sim j^{-4}$; $H^1$ preconditioning by $-\Delta^{-1}$ (same eigenfunctions, $\sim j^{-2}$) gives $j^{-6}$. Parabolic problems decay exponentially, so $r$ is tiny. Hyperbolic or advection-dominated problems, high frequency or many sources, and low noise (smaller $\beta$) give large $r$. Better Hessian preconditioners for that case are an open research area.

## Variants and scaling up

- **PDE-solve counts per Hessian action** (GW p49-51, basic checkpointing):
   - full Hessian, nonlinear time-dependent: 2 nonlinear + 4 linear solves (2 forward, 2 incremental forward, 1 adjoint, 1 incremental adjoint);
   - full Hessian, linear time-dependent: 6 linear solves;
   - Gauss-Newton, nonlinear: 2 nonlinear + 3 linear (no adjoint);
   - Gauss-Newton, linear: 4 linear (1 forward, 2 incremental forward, 1 incremental adjoint);
   - time-independent: just the 2 incremental solves, all fields stored.

  Compute-bound case: store all four fields. Memory-bound case: solve forward and incremental forward together with checkpoints, then adjoint and incremental adjoint backward, recomputing $u,\tilde u$ per interval. Cost: about 2× a gradient for highly nonlinear forward problems, about 3× for linear ones.
- **Gauss-Newton** = set $p=0$ in the incremental adjoint and in the Hessian action (GW p49-50). PD everywhere (with regularization). Quadratic convergence only at zero residual, fast linear convergence for small misfit. Saves the adjoint inside the action. Exact when the inverse problem is linear (e.g. $c=0$, invert for $m_0$ only). hIPPYlib: GN for the first `GN_iter = 5` iterations, then Newton. See [[gauss-newton-least-squares]].
- **Amortize** (GW p51-52). All incremental solves for one Newton step share the same operator (or its adjoint) at the same point, independent of $\tilde m$. So factor once (direct solver) or reuse the preconditioner setup (domain decomposition factorizations, multigrid hierarchy) across all $r$ actions. Possible for time-independent problems and linear implicit time stepping. Explicit time stepping can only batch right-hand sides.
- **Randomized eigensolvers** use the same matvec. $O(r)$ Hessian actions (plus oversampling) reveal the dominant spectrum of $H_{data}v=\lambda\Gamma_{pr}^{-1}v$ for the low-rank posterior ([[bayesian-inversion-laplace]], [[svd-low-rank-approximation]]).
- **Indefiniteness.** The full Hessian may be indefinite far from a minimizer (nonconvex $\Phi$). Newton-CG keeps descent by the negative-curvature exit: every CG iterate is a combination of $-g$ and earlier iterates (GW p22). Steihaug CG in hIPPYlib, trust-region acceptance $\eta=0.05$ (NewtonCG.py l.41). FEniCS's CG in A3 has no negative-curvature exit, which is fine there because the TN and TV Hessians are PD.
- **Infinite-dimensional Newton** for an energy (notes_ch3 eqs 52-55). $\delta^2_u\Pi(u,\hat u,\tilde u)=-\delta_u\Pi(u,\hat u)$ for all $\hat u$: the same "differentiate the first variation" mechanics without a PDE constraint.
- **ML bridge** (taught directly). Pearlmutter's forward-over-reverse HVP is this move done by AD: one JVP of the gradient computation, at a small constant multiple of a gradient's cost. Sharpness (top Hessian eigenvalue) computations by power iteration or Lanczos on HVPs, as in [[edge-of-stability-central-flows]], are the randomized-eigensolver idea on a neural net. JFNK's finite-difference Jacobian-vector product is the first-order analogue ([[newton-krylov-jfnk]]).

## Recognition

- Newton (or any second-order or curvature-aware step) for a PDE-constrained or otherwise implicitly-defined objective with many parameters: Hessian-vector products by incremental forward and adjoint solves, inside CG.
- "Posterior covariance / uncertainty / data-informed directions / effective rank": a low-rank eigendecomposition driven by Hessian actions.
- Count PDE solves per Newton step: (CG iterations) × (solves per action) + gradient solves.
- CG iterations that stay flat under mesh refinement: regularization preconditioning of a compact misfit Hessian.

## Applications

- **Poisson log-coefficient Hessian action** (hIPPYlib tut2 cell 0). $(\tilde m,H\hat m)=(\tilde me^m\nabla\hat u,\nabla p)+\gamma(\nabla\hat m,\nabla\tilde m)+(\tilde m\hat me^m\nabla u,\nabla p)+(\tilde me^m\nabla u,\nabla\hat p)$. Strong form $e^m\nabla u\cdot\nabla\hat p+e^m\nabla\hat u\cdot\nabla p+\hat me^m\nabla u\cdot\nabla p-\gamma\Delta\hat m$ (from paper: Alexanderian-Sunseri 2019 §2, via WebFetch).
- **Heat-equation source $f(x)m(t)$** (from paper: Alexanderian-Sunseri §3, via WebFetch). $\hat u_t-\kappa\Delta\hat u=f\hat m$, $\hat u(0)=0$; $-\hat p_t-\kappa\Delta\hat p=0$, $\hat p(T)=-\hat u(T)$; $H\hat m=\alpha\hat m-\int_\Omega f\hat p\,dx$.
- **Pine Island Glacier scalability** (GW Table 6.1, PDF p56). Parameter dimension 10,371 → 1,456,225, with forcing $\eta_k=\|g_k\|^{0.5}$ and stopping at a $10^5$ gradient reduction. Newton iterations 42, 39, 39, 39, 40; average CG per Newton 65, 60, 66, 57, 48; total linear(ized) Stokes solves 7031 → 5376. Dimension-independent.
- **Full Antarctic MAP** (GW p58). 409,545 parameters, real InSAR data, 1000-fold gradient reduction: 213 Newton iterations (strong nonlinearity), average 239 CG iterations, 107,578 Stokes solves, about $10^4$× a forward solve. About 5000 data-informed modes, so 239 CG iterations is close to optimal for regularization preconditioning.
- **Hessian spectra** (spectrum_hessian.pdf#p5-p8, Flath 2013; GW §2.4). 1D log-coefficient problem: misfit-Hessian eigenvalues at the truth $\frac{(u_L-u_0)^2}{\pi^2i^2}$ (full observations) and $\frac{(u_L-u_0)^2}{4n^2\sin^2(i\pi/2n)}$ ($n$ point observations), eigenfunctions $\cos(i\pi x/L)$ and their piecewise-constant interpolants. Antarctic prior-preconditioned spectrum decays like $i^{-3}$ and is the same for 410K and 1.19M parameters.
- **Petra-Stadler linear and nonlinear examples** (from paper: Petra-Stadler 2011, via WebFetch). Initial-condition inversion, CG to relative residual $10^{-4}$: 32 iterations (identity regularization, oscillatory), 43 (mass matrix), 157 ($H^1$, smooth). Nonlinear source problem: 11 GN iterations, 177 total CG, preconditioned by the inverse regularization operator.
- **[assignment, no official solution] A2 P3** (sources/inverse-problems/assignment2.pdf#p2). Inexact Newton-CG on $f=\frac12x^T(I+\mu A)x+\frac\sigma4(x^TAx)^2$ in $\mathbb R^4$ with the three forcing terms, negative-curvature exit and Armijo backtracking. Compare with steepest descent for $\sigma=1$, $\mu=0$ and $\mu=10$ from $x_0=(\cos70^\circ,\sin70^\circ,\cos70^\circ,\sin70^\circ)$, and verify the three rates.
- **[assignment, no official solution] A4 P1.2** (assignment4.pdf#p1). Helmholtz Hessian action. Expected answer, derived here with GW's meta-Lagrangian (not official): incremental forward $-\Delta\tilde u-\omega^2m\tilde u=\omega^2\tilde mu$; incremental adjoint $-\Delta\tilde p-\omega^2m\tilde p=\omega^2\tilde mp-\sum_k\tilde u(x_k)\delta(x-x_k)$, both zero on $\partial\Omega$; $H\tilde m=-\beta\Delta\tilde m-\omega^2(u\tilde p+p\tilde u)$.
- **[assignment, no official solution] A5 II** (assignment5.pdf#p2). Gradient and Hessian action for $-\nabla\cdot(e^m\nabla u)+\mathbf v\cdot\nabla u=f$. Then the mesh-independence experiment (GN and total CG counts on 10×10 to 80×80, quadratic elements for $u,p,\tilde u,\tilde p$, linear for $m$), Newton vs GN at noise 0.01 vs 0.1 on 40×40, and optional TV.
- **[assignment, no official solution] A3 P3(b)** (assignment3.pdf#p3). TV denoising by InexactNewtonCG (Eisenstat-Walker, Armijo); how the Newton count grows as $\varepsilon$ goes from 10 to $10^{-4}$ (primal-dual Newton is the cure, Chan-Golub-Mulet).
- **hIPPYlib driver** (NewtonCG.py l.30-58, 190-216). `c_armijo = 1e-4`, `GN_iter = 5`, `cg_coarse_tolerance = 0.5`, `tolcg = min(0.5, sqrt(|g|/|g0|))` (relative version of the superlinear forcing term), Steihaug CG preconditioned by the regularization solver.
- **Iterative regularization**: early-stopped CG resolves the data-informed (large-eigenvalue) modes first (GW p23; assignment4.pdf#p2 footnote 4). See [[tikhonov-regularization]].
- Contributions: [[inexact-newton-forcing]] (A2 P3 forcing terms), [[conjugate-gradient]] (Steihaug exit, regularization preconditioning, mesh-independent counts).

Note (errata):
- GW (5.15) gives $D_{m_0}\phi=\beta_0\int\nabla\hat m_0\cdot\nabla m_0+\int\hat m_0\,p(0,x)$. Varying $\int q[u(0)-m_0]$ in $m_0$ with $q=p(0,x)$ gives $-\int\hat m_0\,p(0,x)$; the toy check in step 3 confirms the minus sign. The slip is copied into $\mathcal L^h$ (5.18), which is why (5.19)-(5.20) get $\tilde u|_{t=0}=-\tilde m_0$ instead of $+\tilde m_0$. (5.24) and (5.26), with $-\tilde p(0,x)$, are correct for the corrected gradient.
- GW (5.16) also writes $\beta_\kappa,m_\kappa$ for $\beta_0,m_0$.
- GW §5 intro calls the parameter dimension $n_d$ (it is $n_m$).
- The Antarctic mode count is "4000 dominant modes" on spectrum_hessian.pdf#p8 and "∼5000" in GW §6.3. Same figure, different truncation reading.

## Facets

- statement
- derivation
- recognition
- applications
- never-form-H
- meta-lagrangian
- incremental-forward
- incremental-adjoint
- two-solves-per-hvp
- reduced-hessian-formula
- kkt-block-system-schur
- incremental-sign-conventions
- hessian-indefinite-far-from-solution
- negative-curvature-exit
- forcing-term-rates
- regularization-preconditioning
- cg-polynomial-favours-large-eigenvalues
- compact-plus-identity-mesh-independence
- data-informed-low-rank
- spectral-decay-arithmetic
- solves-per-hessian-action-table
- checkpointing-four-fields
- gauss-newton-p-equals-zero
- amortize-factorization-across-actions
- newton-cg-driver
- pearlmutter-hvp-bridge

## Miss notes

<!-- lg.py and Claude append short notes here about what went wrong in reviews. -->
