---
id: pinn-residual-training
title: PINNs: train a network by squaring the PDE residual
areas: [sciml]
prereqs: [pde-operators-as-linear-algebra, universal-approximation-rates]
confusable: [operator-learning-encode-reconstruct, differentiable-physics-training]
shares_idea: [weak-formulation-lax-milgram, integration-by-parts-trick, tikhonov-regularization, augmented-lagrangian-admm, adjoint-method, ntk-linearization, spectral-bias, empirical-average-estimators]
sources: [https://camlab-ethz.github.io/ai4s-course/fall2025/schedule/AISE25Lect3.pdf#s7, https://camlab-ethz.github.io/ai4s-course/fall2025/schedule/AISE25Lect3.pdf#s8, https://camlab-ethz.github.io/ai4s-course/fall2025/schedule/AISE25Lect3.pdf#s10, https://camlab-ethz.github.io/ai4s-course/fall2025/schedule/AISE25Lect3.pdf#s12, https://camlab-ethz.github.io/ai4s-course/fall2025/schedule/AISE25Lect3.pdf#s13, https://camlab-ethz.github.io/ai4s-course/fall2025/schedule/AISE25Lect3.pdf#s14, https://camlab-ethz.github.io/ai4s-course/fall2025/schedule/AISE25Lect3.pdf#s16, https://camlab-ethz.github.io/ai4s-course/fall2025/schedule/AISE25Lect3.pdf#s20, https://camlab-ethz.github.io/ai4s-course/fall2025/schedule/AISE25Lect3.pdf#s22, https://camlab-ethz.github.io/ai4s-course/fall2025/schedule/AISE25Lect3.pdf#s23, https://camlab-ethz.github.io/ai4s-course/fall2025/schedule/AISE25Lect3.pdf#s24, https://camlab-ethz.github.io/ai4s-course/fall2025/schedule/AISE25Lect3.pdf#s25, https://camlab-ethz.github.io/ai4s-course/fall2025/schedule/AISE25Lect3.pdf#s32, https://camlab-ethz.github.io/ai4s-course/fall2025/schedule/AISE25Lect3.pdf#s33, https://camlab-ethz.github.io/ai4s-course/fall2025/schedule/AISE25Lect3.pdf#s34, https://camlab-ethz.github.io/ai4s-course/fall2025/schedule/AISE25Lect3.pdf#s35, https://camlab-ethz.github.io/ai4s-course/fall2025/schedule/AISE25Lect4.pdf#s3, https://camlab-ethz.github.io/ai4s-course/fall2025/schedule/AISE25Lect4.pdf#s31, https://camlab-ethz.github.io/ai4s-course/fall2025/schedule/AISE25Lect4.pdf#s33, https://camlab-ethz.github.io/ai4s-course/fall2025/schedule/AISE25Lect4.pdf#s34, https://camlab-ethz.github.io/ai4s-course/fall2025/schedule/AISE25Lect4.pdf#s35, "https://github.com/camlab-ethz/AI_Science_Engineering/blob/main/Tutorial 03 - PINN Training.ipynb", "https://github.com/camlab-ethz/AI_Science_Engineering/blob/main/Tutorial 04 - PINNs for Inverse Problems .ipynb", https://camlab-ethz.github.io/ai4s-course/AISE2025_Project.pdf#P1, arXiv:1711.10561, arXiv:2402.10926, arXiv:2102.04626]
---

## Statement

The move: turn a PDE problem into **unconstrained least squares over network weights**. Represent $u$ by a network $u_\theta$, get its input derivatives by automatic differentiation, square the strong-form residuals (interior, boundary, initial, plus a data-misfit term for inverse or assimilation problems), replace the integrals by a sum over collocation points, and minimise (Adam, then L-BFGS). Unknown coefficients become extra trainable fields. No mesh, no data needed for the forward problem.

Course form (heat equation $u_t=u_{xx}$ with zero BC and IC $\bar u$; L3#s7-8):
$$R_{int,\theta}=\partial_tu_\theta-\partial_{xx}u_\theta,\qquad R_{tb,\theta}=u_\theta(\cdot,0)-\bar u,\qquad R_{sb,\theta}=u_\theta|_{\partial D},$$
$$\boxed{J(\theta)=\frac1{N_{tb}}\sum_{n}|R_{tb,\theta}(x_n)|^2+\frac1{N_{sb}}\sum_{n}|R_{sb,\theta}(x_n,t_n)|^2+\frac1{N_{int}}\sum_{n}|R_{int,\theta}(x_n,t_n)|^2,\qquad \theta^*=\arg\min_\theta J(\theta)}$$
with collocation set $S=S_{int}\cup S_{tb}\cup S_{sb}$ chosen randomly (or Sobol). Abstract form (L4#s3): for $\mathcal D(u)=f$, $R_\theta(y)=\mathcal D(u_\theta(y))-f(y)$ and $\theta^*=\arg\min_\theta\sum_iw_i|R_\theta(y_i)|^p$, a quadrature rule for $\|R_\theta\|_{L^p}^p$.

Read it as: a **quadratic-penalty method** for the constraints "PDE holds, BC holds, IC holds", with the constraint integrals estimated by Monte Carlo / quasi-Monte Carlo / Gauss points. Everything else (inverse problems, data assimilation, parametric PDEs) is "add another squared residual" or "add another input".

## Why it works

1. **Ansatz.** $u_\theta:(t,x)\mapsto\mathbb R$ is smooth (tanh), so every derivative in $\mathcal D$ exists pointwise. By universal approximation ([[universal-approximation-rates]]) some $\theta$ makes $u_\theta$ close to $u$ in the Sobolev norm $\mathcal D$ needs, hence makes the residual small (L4#s20: $\mathcal E_G\le C\|u-u_\theta\|_{W^{s,p}}$).
2. **Derivatives by autodiff.** In code, the gradient of the *scalar* $\sum_iu_\theta(z_i)$ with respect to the stacked inputs gives every per-point derivative at once, since $\partial_{z_i}\sum_ju_\theta(z_j)=\nabla u_\theta(z_i)$; repeat for second derivatives (Tut03/Tut04 `torch.autograd.grad(u.sum(), input_int, create_graph=True)`). `create_graph=True` keeps the graph so the loss can be differentiated again in $\theta$.
3. **Integrals become sums.** $\int_D|R_\theta|^2\approx\sum_iw_i|R_\theta(y_i)|^2$: random points ($w_i=|D|/N$, MC rate $N^{-1/2}$), Sobol / Latin hypercube (QMC, about $N^{-1}$), or Gauss rules (low dimension). This is [[empirical-average-estimators]] applied to the residual; the rate later becomes the quadrature term in [[pinn-error-analysis]].
4. **Penalty, not constraint.** Each condition is a squared residual; the minimum is $0$ iff all hold at the collocation points. The relative weights (slides' per-point $w$, tutorial's $\lambda_u$, project's $\lambda$) trade the terms off; at finite weight it is the quadratic penalty method of constrained optimisation ([[augmented-lagrangian-admm]]: hPINN instead enforces hard constraints "by using the penalty method and the augmented Lagrangian method", from paper: arXiv 2102.04626, abstract).
5. **Optimise.** Nonconvex in $\theta$; the course default is Adam then L-BFGS (full batch, strong-Wolfe line search). Why plain GD is slow is the subject of [[pinn-operator-preconditioning]]; whether a small loss means a small error is [[pinn-error-analysis]].

## Variants and scaling up

- **Systems and extra constraints.** Incompressible Navier-Stokes needs a separate divergence residual: $R_{u,\theta}=\partial_tu_\theta+(u_\theta\cdot\nabla)u_\theta+\nabla p_\theta-f$, $R_{div,\theta}=\mathrm{div}\,u_\theta$ (L3#s16).
- **Data assimilation / unique continuation.** Unknown BC/IC, but observations $\mathcal L(u)=g$ on $D'\subset D$: residuals $R_\theta=\mathcal D(u_\theta)-f$ on $D$ and $R_{d,\theta}=\mathcal L(u_\theta)-g$ on $D'$ (L3#s22).
- **Parameter identification.** A second network $k_\phi$ for the unknown coefficient, trained jointly; measurement misfit added. Radiative transfer: recover the absorption $k(x,\nu)$ from incident radiation (L3#s32-35; the slides name "PINNs with Tikhonov regularization" (Molinaro 2020) without the formula; the regulariser is the bridge to [[tikhonov-regularization]], needed because inverse problems are only conditionally stable, see [[pinn-error-analysis]]).
- **Parametric PDEs.** Make the parameter an input: $(t,x,y)\mapsto u_\theta$ (KdV with $y\in Y\subset\mathbb R^6$, error 0.5%; L3#s20).
- **Hard constraints (Lagaris).** Named on L4#s31 only; the standard form (taught directly) is $u_\theta=\tilde g+\ell\,N_\theta$ with $\tilde g$ matching the BC and $\ell|_{\partial\Omega}=0$, so the boundary term disappears. Also improves conditioning ([[pinn-operator-preconditioning]]).
- **Discrete-time (Runge-Kutta) PINN.** One network outputs all $q$ stages of an implicit RK step: $u^{n+c_i}=u^n-\Delta t\sum_ja_{ij}\mathcal N[u^{n+c_j}]$, $u^{n+1}=u^n-\Delta t\sum_jb_j\mathcal N[u^{n+c_j}]$ (from paper: arXiv 1711.10561, eq. 7). Allen-Cahn $u_t-0.0001u_{xx}+5u^3-5u=0$: one step $\Delta t=0.8$ with $q=100$, 4x200 network, relative error $6.99\cdot10^{-3}$.
- **Weak / variational residuals** (from paper: arXiv 2402.10926, Sec. 2.3). Change only what is squared: VPINN $\sum_{k=1}^K\big(\int_\Omega u_\theta\mathcal L^*[\psi_k]-\int_\Omega f\psi_k\big)^2$ (eq. 2.50, fixed test functions: Petrov-Galerkin); wPINN $\max_\vartheta\big(\int_\Omega u_\theta\mathcal L^*[\psi_\vartheta]-\int_\Omega f\psi_\vartheta\big)^2$ (eq. 2.51, a min-max problem; with Kruzkov entropies for conservation laws); Deep Ritz minimises the energy, $I[u_\theta]+\lambda\int_{\partial\Omega}(\mathcal B[u_\theta]-g)^2$ (eq. 2.65). Derivatives move onto the test function by [[integration-by-parts-trick]], the same step as the weak form in [[weak-formulation-lax-milgram]]. (Taught directly:) a strong-form $L^2$ residual is not equivalent to the error for elliptic problems, while the $V^*$ (e.g. $H^{-1}$) residual is; that is the analytic reason to prefer weak losses.
- **Nondimensionalise first** (from 18.303, sources/18.303/Lecture1.pdf#p1): $\kappa\nabla^2T=\partial_tT$ on an $L\times L$ box becomes $\nabla^2T=\partial_tT$ on the unit box with $x/L$, $\kappa t/L^2$; it fixes the scales the loss terms are balanced at.
- **Versus differentiable physics** ([[differentiable-physics-training]]): both put physics in the loss, but DP differentiates through a numerical solver (a discretisation you control, hard constraints) while a PINN squares the residual of the network itself. Versus adjoints ([[adjoint-method]]): for inverse problems a PINN is an all-at-once penalty formulation (state and parameter optimised together), the reduced-space adjoint method eliminates the state by solving the PDE exactly at every step.
- **Physics-informed operator loss** (from U18's slides, AISE L12#s4): the same residual added as a regulariser to an operator-learning loss (PINO style).

## Recognition

- "Solve a PDE without a mesh / without data", high dimension (Kolmogorov, Black-Scholes), awkward geometry, or an inverse problem with scattered measurements → PINN residual loss.
- An unknown coefficient, source or BC alongside sparse observations → extra network + data-misfit term.
- Many solves of the same PDE family with different inputs → *not* a PINN (one training per instance) but operator learning ([[operator-learning-encode-reconstruct]]).
- A smooth, low-dimensional forward problem → a classical solver wins by orders of magnitude (L4#s33-34).

## Applications

Pointer key: `L<n>#s<k>` = page $k$ of the local copy sources/sciml/aise-slides/AISE25Lect<n>.pdf (= https://camlab-ethz.github.io/ai4s-course/fall2025/schedule/AISE25Lect<n>.pdf), title slide $=s1$ (L3 pointers re-checked against the local file in review, 2026-12-20). `Tut0x` = the GitHub 2024 notebooks of the HS2025 Colabs (https://github.com/camlab-ethz/AI_Science_Engineering, commit fd02ac9). No official solutions exist for tutorials or project beyond the notebooks' own code.

- **Heat-equation PINN** (L3#s7 "Heat Eqn: $u_t=u_{xx}$ with 0-BC and IC", L3#s8). **[tutorial]** Tut03: $u_t=u_{xx}$ on $x\in[-1,1]$, $u_0=-\sin(\pi x)$, `domain_extrema` $t\in[0,0.6]$ (a comment says $[0,0.1]$), Sobol points ($n_{int}=256$, $n_{sb}=n_{tb}=64$), $\lambda_u=10$, 4 hidden layers of 20, L-BFGS with `line_search_fn="strong_wolfe"`; the code minimises $\log_{10}(\lambda_u(L_{sb}+L_{tb})+L_{int})$ (the $\log_{10}$ only rescales the gradient by $1/L$; it is not a preconditioner).
- **Mesh-free high dimension** (L3#s10 "Results for Multi-d Heat Eqn with Random points"): heat equation 1-D to 100-D, total error 0.0035% to 2.6% (depth 4, width 20); finance PDEs (L3#s11; L4#s15: Black-Scholes 1.0-1.8%, Heston 1.0-1.4% at $d=20,50,100$).
- **Burgers / conservation laws** (L3#s12-14): weighted $J=\sum_nw_n^{tb}|R_{tb}|^2+\sum_nw_n^{sb}|R_{sb}|^2+\sum_nw_n^{int}|R_{int}|^2$, Sobol points, $N_{int}=8192$, $N_{tb}=N_{sb}=256$, depth 8, width 20; $\nu=10^{-2}$: 1.0%, $\nu=10^{-3}$: 1.2%. Raissi's Burgers (from paper: arXiv 1711.10561, eqs. 3-4): $MSE=MSE_u+MSE_f$, $N_u=100$ IC/BC points, $N_f=10{,}000$ Latin-hypercube collocation points, 9x20 tanh net, L-BFGS, relative $L^2$ error $6.7\cdot10^{-4}$.
- **Navier-Stokes** (L3#s15-18): divergence residual; Taylor vortex and double shear layer.
- **Data assimilation for Poisson, heat, Stokes** (L3#s22-31): Poisson with $N=20^2\dots160^2$ points, total error 1.1%→0.8% clean and 2.3%→1.3% with 1% noise (L3#s23-25, table on s25); the noise floor reflects conditional stability.
- **Parameter identification.** Radiative transfer, 5-D: $k$-error 2.8%, $u$-error 0.7% (L3#s35). **[tutorial]** Tut04: $u_t=k(x)u_{xx}+s$ on $[0,0.1]\times[-1,1]$, residual `grad_u_t - k*grad_u_xx - s`, second 4x20 network for $k$ (true $k=\sin(\pi x)+1.1$), 25x50 sensor grid with additive $0.01\,\xi$ Gaussian noise, loss $\log_{10}(\lambda_u(L_{sb}+L_{tb}+L_{meas})+L_{int})$, L-BFGS over both networks.
- **[project]** AISE Project 1, Task 2 (AISE2025_Project.pdf, Project 1): $-\Delta u=f$ on $[0,1]^2$, $u=0$ on $\partial D$, with $K\in\{1,4,16\}$ Fourier scales; $L_{PINN}(\theta)=\frac1{N_f}\sum|-\Delta\hat u_\theta-f|^2+\lambda L_{BC}$ vs $L_{Data}=\frac1{N_d}\sum|\hat u_\theta-u_{exact}|^2$, MLP $(x,y)\mapsto\hat u$, Adam then L-BFGS. Expect the PINN to degrade with $K$ ([[pinn-operator-preconditioning]]).
- **Cost check** (L4#s33-35 = L5#s13-15): 1-D Burgers by finite differences 0.1 s vs PINN about 5 min; 2-D Navier-Stokes spectral about 1 s vs PINN 30-60 min; "work for problems with easy solutions".

Note (errata): Tut03 `compute_pde_residual` contains a dead line using an undefined `u_sq` (NameError if run as is; its result is unused), and the verbose print labels are swapped ("PDE Loss" prints $\log_{10}$ of the boundary+initial loss, "Function Loss" the interior loss). The slides use per-point weights $w$, the tutorials $\lambda_u$; same role.

## Facets

- statement
- derivation
- recognition
- applications
- residuals-int-bc-ic
- collocation-as-quadrature
- autodiff-input-derivatives-sum-trick
- soft-constraint-weights
- penalty-vs-augmented-lagrangian
- hard-constraint-ansatz
- adam-then-lbfgs
- data-assimilation-term
- parameter-id-extra-network
- parametric-pinn
- discrete-time-rk-pinn
- strong-vs-weak-residual
- nondimensionalization
- pinn-vs-differentiable-physics
- all-at-once-vs-reduced-adjoint
- when-pinns-pay-off

## Miss notes

<!-- lg.py and Claude append short notes here about what went wrong in reviews. -->
