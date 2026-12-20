---
id: pinn-operator-preconditioning
title: Operator preconditioning view of PINN training (conditioning of D*D)
areas: [sciml]
prereqs: [pinn-residual-training, ntk-linearization, conditioning-condition-number, descent-lemma-rate-hierarchy, pde-operators-as-linear-algebra]
confusable: [pinn-error-analysis, spectral-bias]
shares_idea: [preconditioning, conditioning-condition-number, ntk-linearization, qr-least-squares, discrete-laplacian-spectrum, gd-quadratic-stability, newton-local-convergence, gauss-newton-least-squares, spectral-bias, edge-of-stability-central-flows]
sources: [https://camlab-ethz.github.io/ai4s-course/fall2025/schedule/AISE25Lect4.pdf#s22, https://camlab-ethz.github.io/ai4s-course/fall2025/schedule/AISE25Lect4.pdf#s23, https://camlab-ethz.github.io/ai4s-course/fall2025/schedule/AISE25Lect4.pdf#s24, https://camlab-ethz.github.io/ai4s-course/fall2025/schedule/AISE25Lect4.pdf#s25, https://camlab-ethz.github.io/ai4s-course/fall2025/schedule/AISE25Lect4.pdf#s27, https://camlab-ethz.github.io/ai4s-course/fall2025/schedule/AISE25Lect4.pdf#s31, https://camlab-ethz.github.io/ai4s-course/fall2025/schedule/AISE25Lect5.pdf#s5, https://camlab-ethz.github.io/ai4s-course/fall2025/schedule/AISE25Lect5.pdf#s11, https://camlab-ethz.github.io/ai4s-course/AISE2025_Project.pdf#P1, arXiv:2310.05801, arXiv:2402.10926, arXiv:2007.14527, arXiv:2109.01050, arXiv:2402.01868]
---

## Statement

The move: to predict and fix slow PINN training, **linearise the model around its initialisation**. Gradient descent on the physics loss then becomes a linear iteration $\theta_{k+1}=(I-\eta A)\theta_k+\text{const}$, where $A$ is the Gram matrix of the features $\mathcal D\phi_i$: the Hermitian square $\mathcal D^*\mathcal D$ of the PDE operator, seen through the tangent features of the network. Steps needed scale like $\kappa(A)\log\frac1\epsilon$, and $\mathcal D^*\mathcal D$ squares the condition number of a differential operator, so PINN training is badly conditioned by construction. Then read every training trick as a **preconditioner** $P$ that makes $\kappa(P^\top AP)$ small.

Setting (from paper: arXiv 2310.05801, Sec. 2; lecture form L4#s22-24). Linear PDE $\mathcal Du=f$ in $\Omega$, $u=g$ on $\partial\Omega$; loss $L(\theta)=\frac12\int_\Omega|\mathcal Du_\theta-f|^2dx+\frac\lambda2\int_{\partial\Omega}|u_\theta-g|^2dx$. Tangent features $\phi_i(x)=\partial_{\theta_i}u(x;\theta_0)$. The paper's eq. (2.6):
$$A_{ij}=\langle\mathcal D\phi_i,\mathcal D\phi_j\rangle_{L^2(\Omega)}+\lambda\langle\phi_i,\phi_j\rangle_{L^2(\partial\Omega)},\qquad B_i=\langle f-\mathcal Du_{\theta_0},\mathcal D\phi_i\rangle_{L^2(\Omega)}+\lambda\langle g-u_{\theta_0},\phi_i\rangle_{L^2(\partial\Omega)}.$$
Simplified GD (eq. 2.8, with $\tilde\theta_0=\theta_0$): $\tilde\theta_{k+1}=(I-\eta A)\tilde\theta_k+\eta(A\theta_0+B)$.

$$\boxed{\eta=\frac{c}{\lambda_{max}(A)},\ 0<c<1:\qquad \|\tilde\theta_k-\theta^*\|_2\le\Big(1-\frac{c}{\kappa(A)}\Big)^k\|\theta_0-\theta^*\|_2,\quad \theta^*=\theta_0+A^{-1}B}$$
(Thm 2.3, eqs. 2.10-2.11; $O(\kappa(A)\ln\frac1\epsilon)$ steps, eq. 2.12). **Thm 2.4:** with $T:\mathbb R^n\to\mathcal H=\mathrm{span}\{\phi_k\}$, $Tv=\sum_kv_k\phi_k$, and $\mathcal A=\mathcal D^*\mathcal D$: $\kappa(A)\ge\kappa(\mathcal A\circ TT^*)$, with equality when the Gram matrix $\langle\phi,\phi\rangle_{\mathcal H}$ is invertible. **Thm 3.1** (Poisson with Fourier features): $A=D+\lambda vv^\top$ with $D_{kk}=k^4$, so $\kappa(A(\lambda))\ge K^4$ for every $\lambda$; the diagonal preconditioner $P_{kk}=1/k^2$ ($k\ne0$), $P_{00}=\gamma$ gives $\kappa(P^\top AP)\le C$ independent of $K$, and $\to1$ as $\gamma\to\infty$ with $\lambda=2\pi/\gamma^2$.

Read it as: a PINN is least squares on the operator $\mathcal D$, so its optimisation sees $\mathcal D^*\mathcal D$, exactly like the normal equations see $A^\top A$. For $\mathcal D=-\Delta$ the relevant operator is $\Delta^2$ (L4#s24): symbol $k^4$, so $\kappa\sim K^4$ in the number of resolved modes. GD needs $\sim K^4$ steps; the cure is the same as in numerical linear algebra, a preconditioner.

## Why it works

1. **Linearise (eq. 2.5, taught as in the paper).** $u(x;\theta)\approx u(x;\theta_0)+\sum_j(\theta-\theta_0)_j\phi_j(x)$. For linear $\mathcal D$, $\mathcal Du_\theta\approx\mathcal Du_{\theta_0}+\sum_j(\theta-\theta_0)_j\mathcal D\phi_j$. The paper keeps the dropped Hessian terms in an error $\varepsilon_k$ (eq. 2.7, defined in eq. A.1) and Lemma 2.1 bounds the gap between the true and simplified iterations when $\varepsilon_k$ is small.
2. **Gradient of the linearised loss.** $\partial_{\theta_i}L=\langle\mathcal Du_\theta-f,\mathcal D\phi_i\rangle+\lambda\langle u_\theta-g,\phi_i\rangle_{\partial\Omega}=\sum_jA_{ij}(\theta-\theta_0)_j-B_i$, i.e. $\nabla L=A(\theta-\theta_0)-B$: a quadratic with Hessian $A$.
3. **GD is a linear iteration.** $\theta_{k+1}=\theta_k-\eta(A(\theta_k-\theta_0)-B)=(I-\eta A)\theta_k+\eta(A\theta_0+B)$, eq. 2.8. Fixed point: $A\theta^*=A\theta_0+B$.
4. **Contract the error.** $e_k=\tilde\theta_k-\theta^*$ satisfies $e_{k+1}=(I-\eta A)e_k$. $A$ is symmetric positive semidefinite (a Gram matrix) and assumed invertible, so $I-\eta A$ has eigenvalues $1-\eta\lambda_i$. With $\eta=c/\lambda_{max}$ these lie in $[1-c,\,1-c\lambda_{min}/\lambda_{max}]\subset(0,1)$, so $\|I-\eta A\|_2=1-c/\kappa(A)$ and $\|e_k\|\le(1-c/\kappa)^k\|e_0\|$. Using $1-x\le e^{-x}$, $k\ge\frac{\kappa}{c}\ln\frac1\epsilon$ suffices. This is [[descent-lemma-rate-hierarchy]] on a quadratic; the stability limit $\eta<2/\lambda_{max}$ is [[gd-quadratic-stability]].
5. **Where $\mathcal D^*\mathcal D$ appears (Thm 2.4).** $A_{ij}=\langle T e_i,\mathcal A Te_j\rangle$ with $\mathcal A=\mathcal D^*\mathcal D$ (+ the boundary term), so $A=T^*\mathcal AT$. (Taught directly:) $T^*(\mathcal AT)$ and $(\mathcal AT)T^*$ have the same nonzero eigenvalues, so the matrix inherits the spectrum of $\mathcal D^*\mathcal D$ compressed onto the tangent space $\mathcal H$; the paper's inequality says the matrix can only be worse conditioned than the operator on $\mathcal H$.
6. **Poisson with Fourier features (Thm 3.1, App. B.1).** Model $u_\theta(x)=\sum_{k=-K}^K\theta_k\phi_k(x)$ on $(-\pi,\pi)$, $\phi_0=1/\sqrt{2\pi}$, $\phi_{-k}=\cos(kx)/\sqrt\pi$, $\phi_k=\sin(kx)/\sqrt\pi$, $\mathcal D=d^2/dx^2$. Then $\mathcal D\phi_{\pm k}=-k^2\phi_{\pm k}$ and orthonormality give $\langle\mathcal D\phi_k,\mathcal D\phi_l\rangle=k^4\delta_{kl}$; the boundary term adds $\lambda vv^\top$, $v=\phi(\pi)$. (Taught directly, why $\kappa\ge K^4$:) $\lambda_{max}(D+\lambda vv^\top)\ge\lambda_{max}(D)=K^4$ because $\lambda vv^\top\succeq0$; by Cauchy interlacing for a rank-one update the smallest eigenvalue is at most the second-smallest diagonal entry of $D$, which is $1$ (the sorted diagonal is $0,1,1,16,16,\dots$). So $\kappa\ge K^4$ for every $\lambda$: no loss weight can fix it.
7. **Precondition.** Reparametrise $\theta=P\hat\theta$. The linearised Hessian becomes $\tilde A=P^\top AP$ (from paper: arXiv 2402.10926, eq. 7.25), and GD in $\hat\theta$ equals GD in $\theta$ with the gradient multiplied by the positive definite $PP^\top$ (eq. 7.27). With $P_{kk}=1/k^2$, $P^\top DP=I$ on $k\ne0$ and only the zero mode (fixed by the boundary term, scaled by $\gamma$) is left, giving Thm 3.1's bounded $\kappa$.
8. **Function-space twin: the NTK (from paper: arXiv 2007.14527, Lemma 3.1).** With $J$ the Jacobian of $[u(x_b);\mathcal Lu(x_r)]$ in $\theta$, gradient flow gives $\frac{d}{dt}[u(x_b);\mathcal Lu(x_r)]=-K\,[u(x_b)-g;\mathcal Lu(x_r)-f]$, $K=JJ^\top=\begin{pmatrix}K_{uu}&K_{ur}\\K_{ru}&K_{rr}\end{pmatrix}$ (eqs. 3.8-3.9). The discrete parameter-space $A$ is $J^\top J$, which has the same nonzero eigenvalues as $K$ ([[ntk-linearization]]: NTK $JJ^\top$ vs Gauss-Newton $J^\top J$). The constant-kernel assumption is justified only at infinite width: DRBMB Lemma 2.2 (one hidden layer, linear $\mathcal D$), WYP Thms 4.3-4.4 (one hidden layer, 1-D Poisson).

Note (errata): L4#s22 defines $C_i=\langle\mathcal Du(\theta_0)-f,\mathcal D\phi_i\rangle$ and writes $\theta_{k+1}=(I-\eta A)\theta_k+\eta(A\theta_0+C)$; with that sign of $C$ the update should read $+\eta(A\theta_0-C)$ (step 3; the paper's $B=-C$ is consistent). The paper uses the same letter $A$ for the matrix and the operator $\mathcal D^*\mathcal D$ in Thm 2.4. "$\lambda^*$" in eq. B.10 is the minimiser $\arg\min_\lambda\kappa(A(\lambda))$.

## Variants and scaling up

- **Loss weight = preconditioner.** $\lambda$ enters $A$ only through the boundary block. Optimal $\lambda^*=\arg\min_\lambda\kappa(A(\lambda))\sim K^2$ for 1-D Poisson (numerical, App. B.2.1, Fig. 4), against prior heuristics scaling like $K^{3.5}$ and $K^4$ (from paper: arXiv 2310.05801, eq. B.10; arXiv 2402.10926, Ex. 7.13, which reports the resulting condition numbers are very similar). But by step 6 no $\lambda$ beats $K^4$: balancing terms is a weak preconditioner.
- **Hard boundary conditions.** Toy Poisson: best soft-constraint $\kappa=3+2\sqrt2\approx5.83$; hard BC by multiplying by $\sin$ gives $4$, by subtracting $u_\theta(\pi)$ gives $1$; eq. 7.42 states the hard-BC $\kappa$ is strictly below $\min_\lambda$ of the soft one (from paper: arXiv 2402.10926, Sec. 7).
- **Advection** $u_t+\beta u_x=0$: $\kappa(A(\beta))$ grows like $\beta^2$; a diagonal preconditioner with entries $1/|m+\beta k|$ on the space-time Fourier features keeps it flat (from paper: arXiv 2310.05801, Sec. 3, App. C.2).
- **Time splitting / causality.** Splitting $[0,T]$ into $N$ windows changes the effective speed, so "one can argue" each submodel's $\kappa$ drops by $N^2$ (the paper's hedge; no derivation; App. B.2.2). Same family: causal training (Wang et al.), seq2seq time-marching (Krishnapriyan: convection $\beta=40$, $\Delta t=0.1$: error $8.25\cdot10^{-1}\to2.41\cdot10^{-1}$; from paper: arXiv 2109.01050).
- **Second-order methods.** For a linear model the Hessian of the loss *is* $A$, so Newton is the perfect preconditioner (from paper: arXiv 2310.05801, App. B.4, eq. B.21; the paper notes the exact Hessian is too costly). For the linearised model this Newton matrix is the Gauss-Newton matrix $J^\top J$ ([[gauss-newton-least-squares]], [[newton-local-convergence]]). Adam+L-BFGS beats either alone and NysNewton-CG improves further (from paper: arXiv 2402.01868, abstract).
- **Weak/variational losses** test the residual against $\psi_k$, i.e. measure $\mathcal Du-f$ in a dual norm; that removes one factor of the operator, the PDE analogue of solving least squares by QR instead of the normal equations ([[qr-least-squares]]; taught directly, see [[pinn-residual-training]] for the losses).
- **Which modes converge first (devil's-advocate; taught directly).** In the Fourier-feature model mode $k$ has eigenvalue $k^4$, so with $\eta\sim K^{-4}$ the *low* modes converge slowest: the residual loss reverses data-loss [[spectral-bias]]. A real network's NTK decays in frequency, so the effective weight is (NTK eigenvalue) $\times|\text{symbol}|^2$ and the two effects compete. WYP only state as an observation that "high frequency functions typically lead to high eigenvalues in $K_{rr}$" (Sec. 5).
- **Not the same constant as error analysis.** $C_{pde}$ in [[pinn-error-analysis]] is roughly $\|\mathcal D^{-1}\|$ (bottom of the spectrum: does small residual mean small error?); $\kappa(\mathcal D^*\mathcal D)$ sees both ends (how fast does training get there?).

## Recognition

- "PINN training stalls / loss plateaus / gets worse as the solution gets more oscillatory or the advection speed grows" → compute the symbol of $\mathcal D^*\mathcal D$ on the modes you need to resolve: $\kappa\sim(\text{max symbol}/\text{min symbol})^2$.
- Any proposed trick (loss weights, hard BCs, curriculum, causal windows, Fourier-feature scaling, L-BFGS, natural gradient) → ask which $P$ it implements and what it does to $\kappa(P^\top AP)$.
- "Why is the PINN step size so small?" → $\eta<2/\lambda_{max}(A)$ and $\lambda_{max}\sim K^4$ for second-order operators.
- Residual loss squared through a differential operator, a least-squares problem with $\mathcal D^*\mathcal D$ in it → same conditioning loss as the normal equations.

## Applications

Pointer key: `L<n>#s<k>` = slide $k$ of https://camlab-ethz.github.io/ai4s-course/fall2025/schedule/AISE25Lect<n>.pdf, counting the title slide as $s1$ in text-extraction order (match by slide title; checked 2026-12-20). No official solutions exist for the course project.

- **Lecture derivation** (L4#s22 "Theoretical framework of De Ryck et al. (2023)", L4#s23 "Dynamics of simplified GD", L4#s24 "More on Simp GD"): Gram matrix, simplified GD as the NTK regime, rate $(1-c/\kappa(A))^k$, $A=\mathcal D^*\mathcal D$, $\mathcal D=-\Delta\Rightarrow A=\Delta^2$, "must precondition $\mathcal D^*\mathcal D$". Repeated as L5#s4-11.
- **1-D Poisson $-u''=-k^2\sin(kx)$ and 1-D advection $u_t+\beta u_x=0$** (L4#s25-30 = L5#s5-10; plots only on the slides): $\kappa\ge K^4$ and $\kappa\sim\beta^2$ unpreconditioned, flat when preconditioned (arXiv 2310.05801, Sec. 3, Fig. 2).
- **NTK block dynamics and trace weights** (arXiv 2007.14527): error modes decay like $e^{-\lambda_it}$ (eq. 5.3), average rate $c=\mathrm{Tr}K/n$ (Def. 5.1); $K_{rr}$ eigenvalues are much larger than $K_{uu}$'s, so boundary data lag; weights $\lambda_b=\mathrm{Tr}K/\mathrm{Tr}K_{uu}$, $\lambda_r=\mathrm{Tr}K/\mathrm{Tr}K_{rr}$ (eqs. 6.5-6.6, $\approx100$ and $1$ at init) cut the relative $L^2$ error on $u=\sin(4\pi x)$ from $2.40\cdot10^{-1}$ to $1.63\cdot10^{-3}$ (Sec. 7.2: width 100, one hidden layer, GD lr $10^{-5}$, 40,000 steps). Read as a diagonal (block) preconditioner on function space.
- **Lecture remedy list as preconditioners** (L4#s31 = L5#s11 "Preconditioning techniques"): data vs physics balance, hard BCs (Lagaris et al.), causal learning (Wang et al.), second-order optimisers (Zeinhofer et al.), multi-stage networks (Lai et al.).
- **Convection failure** (arXiv 2109.01050): $u_t+\beta u_x=0$, $u(x,0)=\sin x$; plain PINN relative error $0.750/0.897/0.961$ at $\beta=20/30/40$; curriculum in $\beta$ gives $9.84\cdot10^{-3}/2.02\cdot10^{-2}/5.33\cdot10^{-2}$. Their rough $\kappa$ estimates (App. B.1: the regularization operator's $O(\nu N^2)$ for diffusion and $O(\beta N)$ for convection, squared by the $L^2$ loss; the summary line then says diffusion scales as $N^2$ and convection as $N$, dropping the square) are heuristics.
- **[project]** AISE Project 1, Task 3 (bonus; AISE2025_Project.pdf, Project 1): loss landscapes $g(\alpha,\beta)=L(\theta^*+\alpha\delta+\beta\eta)$ for PINN vs data loss on $-\Delta u=f$ with $K\in\{1,4,16\}$ scales; relate sharpness to Krishnapriyan's failure modes. Prediction from this concept: the PINN landscape's sharpness grows like $K^4$ (the $\Delta^2$ symbol), the data loss's does not. No official solution.
- **Aryan's 18.S995 final project (Adam edge of stability in PINNs)** (bridge, not from AISE): for the linearised PINN the loss Hessian is $A$, so the sharpness GD must keep below $2/\eta$ is $\lambda_{max}(A)$, set by the top symbol of $\mathcal D^*\mathcal D$; Adam instead equilibrates its preconditioned sharpness $\lambda_1(P^{-1}H)$ at $(2+2\beta_1)/((1-\beta_1)\eta)=38/\eta$ for $\beta_1=0.9$ (Cohen et al. 2022, as homed in [[edge-of-stability-central-flows]]).
- **Numerical linear algebra reading** (taught directly): $\kappa(\mathcal D^*\mathcal D)\approx\kappa(\mathcal D)^2$, the same squaring as $\kappa(A^\top A)=\kappa(A)^2$ ([[qr-least-squares]]); the discrete Laplacian's $\kappa\sim h^{-2}$ becomes $h^{-4}$ ([[discrete-laplacian-spectrum]]).

## Facets

- statement
- derivation
- recognition
- applications
- linearise-around-theta0
- gram-matrix-A
- simplified-gd-linear-iteration
- kappa-rate
- hermitian-square
- squares-kappa-like-normal-equations
- fourier-feature-poisson-K4
- interlacing-lambda-min-le-1
- diagonal-preconditioner-1-over-k2
- reparametrisation-equals-preconditioning
- loss-weight-as-preconditioner
- hard-bc-kappa
- advection-beta-squared
- time-splitting-N2
- newton-ideal-preconditioner
- ntk-block-structure
- A-vs-NTK-same-spectrum
- residual-loss-reweights-frequencies
- slide-sign-errata
- adam-eos-link

## Miss notes

<!-- lg.py and Claude append short notes here about what went wrong in reviews. -->
