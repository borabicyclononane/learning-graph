---
id: adjoint-method
title: The adjoint method: gradients through a state equation at the cost of one transposed solve
areas: [inverse-problems, 18.335, sciml]
prereqs: [implicit-differentiation, lagrangian-derivation, kkt-conditions, pde-operators-as-linear-algebra, lu-cholesky-pivoting]
confusable: [adjoint-hessian-action]
shares_idea: [differentiable-physics-training, implicit-differentiation, lagrangian-derivation, lagrangian-duality, value-function-perturbation, riesz-map-dual-space, greens-functions-distributions, aubin-nitsche-duality, eigenvalue-perturbation-hellmann-feynman, newton-krylov-jfnk, pinn-residual-training, representation-equivalent-operators, ntk-linearization, diffusion-posterior-guidance]
sources: [sources/18.335/lec26.pdf#p1, sources/18.335/lec26.pdf#p2, sources/18.335/lec26.pdf#p3, sources/18.335/lec26.pdf#p4, sources/18.335/lec26.pdf#p5, sources/18.335/lec26.pdf#p6, sources/18.335/lec27.pdf#p1, sources/18.335/lec27.pdf#p2, sources/18.335/lec27.pdf#p3, sources/18.335/lec27.pdf#p4, sources/18.335/github-spring19/notes/adjoint/Adjoint-method.ipynb#cell0-13, sources/18.335/github-spring19/notes/adjoint/eigenvalue-adjoint.pdf#p1-p2, sources/inverse-problems/ghattas-willcox-acta-2021.pdf#p6, sources/inverse-problems/ghattas-willcox-acta-2021.pdf#p20, sources/inverse-problems/ghattas-willcox-acta-2021.pdf#p35-p43, sources/inverse-problems/ghattas-willcox-acta-2021.pdf#p52-p53, sources/inverse-problems/notes_ch3.pdf#p1-p5, sources/inverse-problems/assignment4.pdf#p1-p3, sources/inverse-problems/assignment5.pdf#p1-p2, sources/inverse-problems/syllabus-f15.pdf#p2, sources/inverse-problems/intro_to_FEniCS/UnconstrainedMinimization.ipynb#cell7-11, https://github.com/hippylib/hippylib/blob/0a3a7e3/tutorial/2_PoissonDeterministic.ipynb#cell0, https://implicit-layers-tutorial.org/implicit_functions, https://courant.nyu.edu/~stadler/papers/PetraStadler11.pdf#sec3.1, https://wp.math.ncsu.edu/rna/wp-content/uploads/sites/7/2019/06/adjoint_based_gradient_and_hessian.pdf#sec3]
---

## Statement

The move: you want $dg/dp$ for a scalar output $g(x,p)$, where the state $x$ is defined implicitly by $M$ equations $f(x,p)=0$ (a discretized PDE, a linear system, an eigenproblem, a time-stepping recurrence) and $p$ has $P$ components. **Never form $x_p=dx/dp$** ($M\times P$, i.e. $P$ linearized solves). The chain rule gives $g_x x_p=-g_x f_x^{-1}f_p$; **parenthesize from the left**: one transposed solve for the row vector $g_xf_x^{-1}$, then a cheap product with $f_p$. Cost: one extra (adjoint) solve, independent of $P$.

Johnson's statements (18.335 lec26; subscripts are partial derivatives, $g_x$ a row vector):
- **Linear, $Ax=b$** (eq 1): $x_{p_i}=A^{-1}(b_{p_i}-A_{p_i}x)$, so $g_xx_p=[g_xA^{-1}](b_p-A_px)$. Solve
$$A^T\lambda=g_x^T,\qquad \frac{dg}{dp}=g_p-\lambda^T(A_px-b_p).$$
- **Nonlinear, $f(x,p)=0$** (eqs 2-3): differentiating, $f_xx_p+f_p=0$, so
$$\boxed{f_x^T\lambda=g_x^T,\qquad \frac{dg}{dp}\Big|_{f=0}=g_p-\lambda^Tf_p}$$
- **Recurrence $x^n=f(x^{n-1},p,n)$, $x^0=b(p)$** (lec27 eq 2): adjoint recurrence backward from $n=N$,
$$\lambda^{n-1}=(f^n_x)^T\lambda^n,\quad \lambda^N=(g^N_x)^T,\qquad \frac{dg^N}{dp}=g^N_p+\sum_{n=1}^N(\lambda^n)^Tf^n_p+(\lambda^0)^Tb_p.$$

The same thing as a Lagrangian (Ghattas; GW §5.2): form $\mathcal L=\text{objective}+\langle p,\text{state residual}\rangle$ and make it stationary. Variation in the multiplier $p$: the state equation. Variation in the state $u$: the **adjoint equation**. Variation in the parameter $m$: the derivative of the objective, $\delta_m\mathcal L=D_m\phi$, valid once $u$ and $p$ solve their equations. Johnson's footnote 4 is the same idea: $\tilde g=g-\lambda^Tf$, choose $\lambda$ to cancel the $x_p$ term.

**Sign convention (find-the-flaw).** Johnson subtracts ($\tilde g=g-\lambda^Tf$): $f_x^T\lambda=+g_x^T$, gradient $g_p-\lambda^Tf_p$. Ghattas/hIPPYlib add ($\mathcal L=g+p^Tf$): $f_x^Tp=-g_x^T$ (source $=-$misfit derivative), gradient $g_p+p^Tf_p$ (hIPPYlib: $+C^Tp$). Hence $\boxed{\lambda_{\text{Johnson}}=-p_{\text{Ghattas}}}$. Both give the same gradient.

Read it as: the adjoint $\lambda$ is the sensitivity of the output to a perturbation of the residual. It is the row of $f_x^{-1}$ that $g$ "sees", computed once and reused for every parameter.

## Why it works

1. **Chain rule** (lec26 §2-3). $\frac{dg}{dp}=g_p+g_xx_p$. Differentiate $f(x(p),p)=0$: $f_xx_p+f_p=0$, so $x_p=-f_x^{-1}f_p$ (needs $f_x$ nonsingular: the implicit function theorem, [[implicit-differentiation]]).
2. **Regroup.** $g_x\,x_p=-g_x\,(f_x^{-1}f_p)=-(g_xf_x^{-1})\,f_p$. Right grouping: an $M\times M$ inverse times an $M\times P$ matrix ($P$ solves, $O(M^2P)$ dense). Left grouping: define $\lambda^T=g_xf_x^{-1}$, i.e. $f_x^T\lambda=g_x^T$ (one solve), then $\lambda^Tf_p$ costs $\Theta(MP)$.
3. **The adjoint solve is no harder than the forward one** (lec26 p2). Same size; $A=LU$ gives $A^T=U^TL^T$ (reuse the factorization); $A$ and $A^T$ have the same eigenvalues and condition number, so the same iterative method and preconditioner work. For complex $A$ and real $g$ one gets $A^\dagger$ (footnote 5).
4. **Lagrangian version.** $\tilde g(x,p)=g-\lambda^Tf$ equals $g$ on $f=0$ for every $\lambda$. So $\frac{dg}{dp}=\tilde g_p+\tilde g_xx_p=(g_p-\lambda^Tf_p)+(g_x-\lambda^Tf_x)x_p$. Choosing $\lambda$ with $g_x-\lambda^Tf_x=0$ kills the unknown $x_p$. This is the KKT stationarity of $\min g$ s.t. $f=0$ in the state variable ([[kkt-conditions]], [[lagrangian-derivation]]): the adjoint is the multiplier of the state equation.
5. **Recurrences** (lec27 §2-3). $\frac{dg^N}{dp}=g^N_p+g^N_x\big(f^N_p+f^N_x(f^{N-1}_p+f^{N-1}_x(f^{N-2}_p+\cdots))\big)$ (eq 1). Inside-out evaluation multiplies $M\times M$ by $M\times P$ matrices $N$ times: $O(NM^2P)$, as bad as $P$ function evaluations (like finite differences). Outside-in, $(g^N_xf^N_x)f^{N-1}_p$, $[(g^N_xf^N_x)f^{N-1}_x]f^{N-2}_p,\dots$ only multiplies row vectors by matrices. Naming the row vectors $(\lambda^n)^T$ gives the backward recurrence and eq 2. Cost $O(NM^2+NMP)$ (often $O(NM^2)$ when $f^n_p$ is sparse, i.e. about twice the cost of $g$). Storage: all $x^n$ must be kept for the backward pass, $O(NM)$, versus $O(PM)$ for the forward method. Which is smaller depends on $N$ vs $P$.
6. **Continuous version: integration by parts moves derivatives onto $p$** (GW §5.2; notes_ch3). Take the space-time weak form with test function $p$, vary in $u$, then integrate every derivative of $\hat u$ by parts (in time and space). The interior factor of $\hat u$ is the adjoint PDE. The boundary factors give the adjoint BCs. The factor at $t=T$ gives the terminal condition. "$\hat u$ arbitrary in each region" kills each factor separately, the same argument that turns a weak form into a strong form with natural BCs (notes_ch3 eqs 45-48).

**The model problem in full** (GW §5.1-5.2, PDF pp. 35-43). ADR inverse problem: $\min\ \phi=\frac12\int_0^T\!\!\int_\Omega(Bu-d)^2+\frac{\beta_\kappa}2\int\nabla m_\kappa\cdot\nabla m_\kappa+\frac{\beta_0}2\int\nabla m_0\cdot\nabla m_0$, subject to $u_t+v\cdot\nabla u-\nabla\cdot(m_\kappa\nabla u)+cu^3=f$, $u=0$ on $\partial\Omega$, $u|_{t=0}=m_0$ (5.1-5.4). The initial condition is imposed weakly with its own multiplier $q$, to "expose" $m_0$ to the Lagrangian (5.5-5.6). Stationarity gives:
- $\delta_p,\delta_q$: the weak forward problem (5.7).
- $\delta_u$: the adjoint (5.8). By parts, it becomes the terminal-boundary value problem
$$-p_t-\nabla\cdot(pv)-\nabla\cdot(m_\kappa\nabla p)+3cu^2p=-B^*(Bu-d),\quad p=0\text{ on }\partial\Omega,\quad p|_{t=T}=0\qquad(5.10\text{-}5.12)$$
and the arbitrariness of $\hat u(0,\cdot)$ gives $q=p(0,x)$.
- $\delta_{m}$: the Fréchet derivatives $D_{m_\kappa}\phi(\hat m_\kappa)=\beta_\kappa\int\nabla\hat m_\kappa\cdot\nabla m_\kappa+\int_0^T\!\!\int\hat m_\kappa\nabla u\cdot\nabla p$ (5.13) and $D_{m_0}\phi(\hat m_0)=\beta_0\int\nabla\hat m_0\cdot\nabla m_0-\int\hat m_0\,p(0,x)$ ((5.15) with its sign corrected; see errata). The gradient is the **Riesz representer** for a chosen inner product. In $L^2$: $G_\kappa=-\beta_\kappa\Delta m_\kappa+\int_0^T\nabla u\cdot\nabla p\,dt$ in $\Omega$, with $\beta_\kappa\nabla m_\kappa\cdot n$ on $\partial\Omega$ (5.14).

Properties GW lists, which hold well beyond this example:
- Terminal condition, so solve **backward in time**.
- Time derivative and advection velocity **reversed**, so the adjoint is still stable.
- **Linear in $p$** even though the forward problem is nonlinear; it depends on the stored forward $u$.
- Inherits the **homogeneous** version of the forward Dirichlet BC.
- Its **only source is the misfit** $B^*(Bu-d)$, so $p\equiv0$ when the data are fit exactly.

## Variants and scaling up

- **Eigenproblems** (lec26 §4, eqs 4-7). Real-symmetric $Ax=\alpha x$, simple $\alpha$, normalization $x^Tx=1$. Unknowns $\tilde x=(x,\alpha)$, residual $\tilde f=(Ax-\alpha x,\ x^Tx-1)$, adjoint $\tilde\lambda=(\lambda,\beta)$. Equation (2) gives $(A-\alpha)\lambda=g_x^T-2\beta x$ (4) and $-x^T\lambda=g_\alpha$ (5). $A-\alpha$ is singular with null vector $x$, so solvability forces $\beta=x^Tg_x^T/2$, giving $(A-\alpha)\lambda_0=Pg_x^T$, $P=1-xx^T$ (6), and $\lambda=\lambda_0+\gamma x$ with $\gamma=-g_\alpha$. Gradient (7): $\frac{dg}{dp}=g_p-\lambda_0^TA_px+g_\alpha x^TA_px$. Comparing with $g_p+g_xx_p+g_\alpha\alpha_p$ gives the Hellmann-Feynman theorem $\alpha_p=x^TA_px$ for free ([[eigenvalue-perturbation-hellmann-feynman]]: the self-adjoint case needs no adjoint solve). Since $P$ commutes with $A-\alpha$, CG started orthogonal to $x$ stays orthogonal (footnote 7). Degenerate eigenvalues: the gradient is undefined. Directional sensitivities are the eigenvalues of a $K\times K$ Hermitian matrix of "generalized gradients" (eigenvalue-adjoint.pdf p1-2).
- **Linear ODE initial-value problem** (lec26 §6). $\dot x=Bx$, $x(0)=b$, so $x(t)=e^{Bt}b$ is $Ax=b$ with $A=e^{-Bt}$. Then $e^{-B^Tt}\lambda=g_x^T$, i.e. $\lambda$ is the time-$t$ solution of $\dot\lambda=B^T\lambda$, $\lambda(0)=g_x^T$, "interpreted as being integrated backwards in time from $t$ to 0". The gradient needs $A_p=-\int_0^te^{-Bt'}B_pe^{-B(t-t')}dt'$ (not $-B_ptA$ unless $B_p$ commutes with $B$), so $\frac{dg}{dp}=g_p+\int_0^t\lambda^T(t-t')B_px(t')dt'+\lambda^Tb_p$ needs $x(t')$ for all $t'$: "adjoint methods are storage-intensive for time-dependent problems!"
- **Neural ODE / continuous adjoint** (implicit-layers tutorial, implicit_functions, closing section). $\partial_t\lambda=-A(t)^T\lambda$, $\lambda(T)=w$. Parameter gradients: $\lambda_u=\int_0^TB(t)^T\lambda\,dt$, $\lambda_v=\lambda(0)$ (initial-condition gradient, cf. GW's $p(0,x)$). Same as Johnson's IVP adjoint written in backward time.
- **Backprop is the discrete adjoint** of the layer recurrence (lec27 with $x^n$ = activations, $p$ = weights). Its $O(NM)$ activation storage is the recurrence storage trade-off.
- **Checkpointing** (GW p39-40). Store the state at checkpoints and recompute each interval forward during the backward adjoint sweep: one extra forward solve buys $O(\text{checkpoints})$ memory (Griewank). The alternative is the neural-ODE trick of solving the forward ODE backward alongside $\lambda$.
- **Initial-condition gradient is just the adjoint at $t=0$** (GW p42): $-p(0,x)$ in the Lagrangian sign. GW prints $+p(0,x)$; see the errata and the toy check in [[adjoint-hessian-action]]. It equals $+\lambda(0)$ in Johnson's / the neural-ODE sign. With a linear forward problem ($c=0$) only the states at observation points need storing. The coefficient gradient accumulates $\nabla u\cdot\nabla p$ over time, so it needs both fields at every instant.
- **Cost accounting** (GW p42). The gradient costs one adjoint solve beyond the forward solve: nearly free for a highly nonlinear forward problem (the adjoint is linear), at most about twice the forward cost for a linear explicit one. Factorization or preconditioner setup is reused. Compare: direct (sensitivity) method $n_m$ linearized solves; finite differences at least $n_m$ nonlinear solves and unreliable.
- **Direct vs adjoint.** Forward sensitivities win when there are few parameters and many outputs. The adjoint wins for many parameters and one output (or few). Each output needs its own adjoint. Many sources: one adjoint per state ($N_sN_f$ each, A4 P1.3).
- **Discretize-then-optimize vs optimize-then-discretize** (notes_ch3 p4-5; GW p52-53). DTO differentiates the discrete problem: a consistent gradient (the true gradient of the discrete objective), but tedious (shape functions, quadrature, BC imposition, assembly). OTD discretizes the continuous adjoint and gradient: clean, automatable (FEniCS / hIPPYlib), but possibly inconsistent pre-asymptotically, so the "gradient" may not even be a descent direction. They commute for Galerkin or least squares in space with Crank-Nicolson or RK4 in time. They may not commute for DG, SUPG, backward Euler, or some RK methods. Notes_ch3 p4: with OTD, "it is unclear if the resulting discrete necessary condition still corresponds to an underlying discrete energy functional"; for Galerkin discretizations of the model problems the two routes are equivalent (Fig 1). Petra-Stadler §3.1: in the discrete adjoint of a time-stepped problem the terminal condition must be the consistent one ($\mathcal L_{p_N}=-\Delta t\,Q(u_N-u^d_N)$, eq 3.10). Using $p_N=0$ breaks the symmetry of the reduced Hessian and CG "will likely not converge" (from paper: Petra-Stadler 2011, via WebFetch). Same commuting-diagram question as discretize-then-learn ([[representation-equivalent-operators]]).
- **Automatic differentiation** (GW p53) is DTO on the code. It also differentiates through solver and preconditioner iterations, which is unnecessary because the adjoint and incremental solves are linear with the same (transposed) matrix. Exact but costly, and hard in distributed memory. Sometimes the only option (legacy codes, look-up tables).
- **Gradient = Riesz representer.** The same Fréchet derivative gives different gradients in $L^2$, the mass-matrix inner product or $H^1$, hence different steepest-descent behaviour under mesh refinement ([[riesz-map-dual-space]]).
- **Second order:** differentiate the gradient expression once more with its own Lagrangian to get Hessian-vector products at two more linearized solves ([[adjoint-hessian-action]]).

## Recognition

- Many parameters ($P\gg1$: a field, a shape, a potential, weights), one or few scalar outputs, and an expensive solve in between: adjoint.
- "Gradient of a functional constrained by a PDE / ODE / linear system / eigenproblem" or "sensitivity of $g$ to all of $p$": write $\mathcal L=J+\langle p,r\rangle$ and vary.
- A time-dependent forward problem: expect a terminal condition, a backward solve, and a storage or checkpointing question.
- A derivation produces $dx/dp$ with $P$ right-hand sides: re-parenthesize.
- Hand-derived gradient: always check it against center differences (and know when the check itself is roundoff-limited).

## Applications

- **Worked example (computed here, (taught directly) on Johnson's formula).** $A(p)=\begin{pmatrix}2+p&1\\1&3\end{pmatrix}$, $b=(1,0)^T$, $g=x_1$, at $p=0$. $x=A^{-1}b=(3/5,-1/5)$. Adjoint: $A^T\lambda=g_x^T=(1,0)^T$, so $\lambda=(3/5,-1/5)$. $A_p=\begin{pmatrix}1&0\\0&0\end{pmatrix}$, $A_px=(3/5,0)$, $b_p=0$. Then $\frac{dg}{dp}=-\lambda^TA_px=-9/25$. Check: $x_1=3/(5+3p)$, $x_1'(0)=-9/25$. In the Ghattas sign, $p_{adj}=-\lambda=(-3/5,1/5)$ and the gradient is $p_{adj}^T(A_px-b_p)=-9/25$.
- **Recurrence example = backprop** (lec27 §4; Adjoint-method.ipynb cells 0-13). $x^n=Ax^{n-1}+(0,p_n)^T$, rotation $A$ with $\theta=0.1$, $x^0=(1,0)^T$, $g=(x^N_2)^2$. Then $\lambda^N=(0,2x^N_2)^T$, $\lambda^{n-1}=A^T\lambda^n$, $dg^N/dp_k=\lambda^k_2$: the whole gradient in $O(N)$. The notebook checks it against center differences. The error grows as $\delta\to0$, because $g$ is quadratic in $p$, so center differences are exact and all the error is cancellation (cells 11-13).
- **Inverse design of a 1D Schrödinger potential** (lec26 §5, eq 8, Figs 1-3). Choose $V$ so the ground state $\psi\approx\psi_0$, $g=(\psi-\psi_0)^T(\psi-\psi_0)\Delta x$. Adjoint $(A-E)\lambda=2P(\psi-\psi_0)\Delta x$ (by CG), and $dg/dV_n=-\lambda_n\psi_n$. Nonlinear CG in $M=100$ dimensions from $V=0$ matches a smooth target in 500 iterations. The discontinuous "house" target converges slowly (5000 iterations).
- **Hellmann-Feynman as a by-product** of the eigen-adjoint (lec26 eq 7).
- **ADR joint coefficient + initial-condition inversion** (GW §5.1-5.2): adjoint (5.10-5.12), gradients (5.13-5.16), the three-step recipe "forward, adjoint, evaluate" (GW p41).
- **Poisson log-coefficient** (hIPPYlib tut2 cell 0). $\mathscr L=\frac12(u-u_d,u-u_d)+\frac\gamma2(\nabla m,\nabla m)+(e^m\nabla u,\nabla p)-(f,p)$; adjoint $(e^m\nabla p,\nabla\tilde u)+(u-u_d,\tilde u)=0$; gradient $\gamma(\nabla m,\nabla\tilde m)+(\tilde me^m\nabla u,\nabla p)$.
- **Heat-equation source $f(x)m(t)$ with final-time misfit** (from paper: Alexanderian-Sunseri 2019 §3, via WebFetch). Adjoint $-p_t-\kappa\Delta p=0$ with terminal condition $p(T)=-(u(T)-u_d)$: the final-time misfit moves from the source into the terminal condition. Gradient $\alpha m-\int_\Omega f\,p\,dx$.
- **[assignment, no official solution] A4 P1.1** (sources/inverse-problems/assignment4.pdf#p1). Helmholtz $-\Delta u-\omega^2mu=f$, $u=0$ on $\partial\Omega$, $m=1/c^2$, point data, $H^1$ regularization: gradient by the Lagrangian, weak and strong. Expected answer, derived here (not official): adjoint $-\Delta p-\omega^2mp=-\sum_k(u(x_k)-u^{obs}_k)\delta(x-x_k)$, $p=0$ on $\partial\Omega$ (same operator, since real Helmholtz is self-adjoint; a point-source adjoint is a Green's function, [[greens-functions-distributions]]); gradient $-\beta\Delta m-\omega^2up$ with $\beta\nabla m\cdot n=0$.
- **[assignment, no official solution] A4 P1.3** (assignment4.pdf#p2). $N_s$ sources × $N_f$ frequencies: the Lagrangian sums over all state equations, one adjoint $p_{ij}$ per state, so $N_sN_f$ state and $N_sN_f$ adjoint solves per gradient.
- **[assignment, no official solution] A4 P2** (assignment4.pdf#p2-p3). Advection-diffusion coefficient inversion with hIPPYlib steepest descent (≥500 iterations): 1% noise with $\beta=5\times10^{-10}$ vs $\beta=0$; noise-free $\beta=0$ from $m\equiv4$ vs $m\equiv8$ (non-uniqueness); add $\mathbf v=(30,0)$; TV with $\varepsilon=0.1$.
- **[assignment, no official solution] A5 I** (assignment5.pdf#p1). Burgers viscosity inversion $u_t+uu_x-(mu_x)_x=f$, data on $[T_1,T]$, initial condition built into the trial space. Expected answer, derived here (not official): $-p_t-up_x-(mp_x)_x=-(u-u^{obs})\chi_{[T_1,T]}$, $p=0$ at $x=0,L$, $p(\cdot,T)=0$, backward in time with the stored nonlinear $u$. Gradient weak form $\beta(m',\hat m')+\int_0^T\!\int_0^L\hat m\,u_xp_x$; strong form $-\beta m''+\int_0^Tu_xp_x\,dt$, $m'=0$ at the ends.
- **[assignment, no official solution] A5 II.1** (assignment5.pdf#p2). $-\nabla\cdot(e^m\nabla u)+\mathbf v\cdot\nabla u=f$, $f=10$. Expected answer, derived here (not official): adjoint $-\nabla\cdot(e^m\nabla p)-\nabla\cdot(\mathbf vp)=-(u-u^{obs})$, $p=0$ on $\partial\Omega$; gradient $-\beta\Delta m+e^m\nabla u\cdot\nabla p$, $\nabla m\cdot n=0$.
- **Variational mechanics underneath** (notes_ch3 p1-4). First variation → weak form (45-46); Green's identity (47) and "$\hat u$ arbitrary" → strong form + natural BC (48); variations vanish on $\Gamma_D$ even for inhomogeneous Dirichlet data; second variation and infinite-dimensional Newton (52-55). The FEniCS notebook checks first and second variations by finite differences (UnconstrainedMinimization.ipynb cells 7-11).
- **Course coverage**: syllabus "computing derivatives via adjoints: steady/unsteady, discrete vs continuous, linear/nonlinear PDEs, distributed/boundary/finite-dimensional parameters and measurements" (syllabus-f15.pdf#p2).
- From other units: Aubin-Nitsche's dual problem and DWR a posteriori bounds are the adjoint PDE with output data ([[aubin-nitsche-duality]], U13). Airfoil shape optimization with forward + adjoint solves, 228 h (AISE L1#s36, U17). Differentiable physics is the discrete adjoint of the solver code, and adjoint solvers and multigrid can be reused in the backward pass ([[differentiable-physics-training]], PBDL, U18). Reduced-space adjoint vs all-at-once PINN penalty ([[pinn-residual-training]], U17). AD as a Jacobian source and reverse mode for transpose products (Kelley NB ch2-3, U14). Complex-step and dual-number forward AD as vocabulary (sources/18.335/lec6.pdf#p34-p36, U11). Multiplier = derivative of the optimal value ([[value-function-perturbation]], U04).

Note (errata): lec26 p6 says the eigenvalues of $B$ and $B^T$ "are complex-conjugates" and stability means "absolute values $\le1$". For real $B$ they are equal, and $|\cdot|\le1$ is the criterion for a discrete map; for $\dot x=Bx$ it is $\mathrm{Re}\le0$. GW (5.15) has $+\int\hat m_0p(0,x)$. Varying $\int q[u(0)-m_0]$ with $q=p(0,x)$ gives $-\int\hat m_0p(0,x)$; a constant-in-time toy problem confirms this. GW (5.16) writes $G_0=-\beta_\kappa\Delta m_\kappa+p(0,x)$ (and $\beta_\kappa\nabla m_\kappa\cdot n$); it should be $-\beta_0\Delta m_0-p(0,x)$ and $\beta_0\nabla m_0\cdot n$. hIPPYlib tut2 cell 16 writes the gradient as $\gamma(\nabla m,\nabla\tilde m)+(\tilde m\nabla u,\nabla p)$, dropping the $e^m$ of cell 0. The implicit-layers fixed-point formula writes $\partial_1f$ in the last factor where $\partial_0f$ is meant (see [[implicit-differentiation]]).

## Facets

- statement
- derivation
- recognition
- applications
- reduced-gradient-formula
- parenthesize-from-the-left
- direct-vs-adjoint-cost
- lagrangian-recipe
- adjoint-is-multiplier
- multiplier-is-sensitivity
- adjoint-source-is-misfit-derivative
- adjoint-linear-even-if-forward-nonlinear
- adjoint-operator-and-bcs-by-parts
- gateaux-derivative-mechanics
- weak-to-strong-form
- weak-initial-condition-exposes-m0
- backward-in-time-terminal-condition
- reversed-advection
- checkpointing-vs-reverse-solve
- initial-condition-gradient-is-p0
- discretize-then-optimize-vs-optimize-then-discretize
- consistent-discrete-adjoint
- ad-differentiates-the-code
- gradient-riesz-representation
- backprop-is-adjoint
- adjoint-recurrence-storage-tradeoff
- linear-ivp-adjoint
- finite-difference-gradient-check
- adjoint-reuses-factorization
- eigenproblem-adjoint-projection
- hellmann-feynman-by-product
- sign-convention-lambda-vs-p
- multi-source-adjoint-count

## Miss notes

<!-- lg.py and Claude append short notes here about what went wrong in reviews. -->
