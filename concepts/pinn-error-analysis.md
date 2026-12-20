---
id: pinn-error-analysis
title: Residual-based error bounds for PINNs (stability + quadrature)
areas: [sciml]
prereqs: [pinn-residual-training, poincare-friedrichs-coercivity, empirical-average-estimators, universal-approximation-rates]
confusable: [pinn-operator-preconditioning, galerkin-cea-quasioptimality]
shares_idea: [conditioning-condition-number, fd-stability-von-neumann, chernoff-mgf-method, union-bound-epsilon-net, tikhonov-regularization, weak-formulation-lax-milgram, riesz-map-dual-space]
sources: [https://camlab-ethz.github.io/ai4s-course/fall2025/schedule/AISE25Lect4.pdf#s8, https://camlab-ethz.github.io/ai4s-course/fall2025/schedule/AISE25Lect4.pdf#s9, https://camlab-ethz.github.io/ai4s-course/fall2025/schedule/AISE25Lect4.pdf#s10, https://camlab-ethz.github.io/ai4s-course/fall2025/schedule/AISE25Lect4.pdf#s11, https://camlab-ethz.github.io/ai4s-course/fall2025/schedule/AISE25Lect4.pdf#s12, https://camlab-ethz.github.io/ai4s-course/fall2025/schedule/AISE25Lect4.pdf#s13, https://camlab-ethz.github.io/ai4s-course/fall2025/schedule/AISE25Lect4.pdf#s14, https://camlab-ethz.github.io/ai4s-course/fall2025/schedule/AISE25Lect4.pdf#s15, https://camlab-ethz.github.io/ai4s-course/fall2025/schedule/AISE25Lect4.pdf#s16, https://camlab-ethz.github.io/ai4s-course/fall2025/schedule/AISE25Lect4.pdf#s18, https://camlab-ethz.github.io/ai4s-course/fall2025/schedule/AISE25Lect4.pdf#s19, https://camlab-ethz.github.io/ai4s-course/fall2025/schedule/AISE25Lect4.pdf#s20, https://camlab-ethz.github.io/ai4s-course/fall2025/schedule/AISE25Lect3.pdf#s23, https://camlab-ethz.github.io/ai4s-course/fall2025/schedule/AISE25Lect3.pdf#s25, arXiv:2006.16144, arXiv:2402.10926]
---

## Statement

The move: bound the true error of a trained PINN by **quantities you can compute**, chaining three estimates. (Stability) the error is at most $C_{pde}$ times the residual, from a stability/coercivity estimate of the PDE itself; (generalisation) the residual norm is at most the training loss plus a quadrature/sampling error; (approximation) some network has a small residual. Then read off what the constants say about the physics: all of it sits in $C_{pde}$.

Lecture notation (L4#s8): total error $\mathcal E(\theta)=\|u-u_\theta\|_p$, residual ("generalisation") error $\mathcal E_G(\theta)=\|\mathcal D(u_\theta)-f\|_p$, training error $\mathcal E_T$ = the quadrature sum. Three questions (L4#s9): can $\mathcal E_T$ be made small; does small $\mathcal E_T$ give small $\mathcal E_G$; does small $\mathcal E_G$ give small $\mathcal E$?

Stability assumption (from paper: arXiv 2006.16144, Ass. 2.1, eq. 2.3; L4#s10): for $u,v\in Z$,
$$\|u-v\|_X\le C_{pde}(\|u\|_Z,\|v\|_Z)\,\|\mathcal D(u)-\mathcal D(v)\|_Y .$$
Quadrature assumption (eqs. 2.6-2.7): $|\bar g-\bar g_N|\le C_{quad}N^{-\alpha}$ for $\bar g_N=\sum_iw_ig(y_i)$. Then (Thm 2.6, eq. 2.22, with $Y=L^p$ and MM's $\mathcal E_G:=\|u-u^*\|_X$ the *true* error):
$$\boxed{\|u-u^*\|_X\ \le\ C_{pde}\,\mathcal E_T+C_{pde}\,C_{quad}^{1/p}\,N^{-\alpha/p}}$$

Read it as: a posteriori error = (PDE stability constant) $\times$ (what you trained to) + (PDE stability constant) $\times$ (how badly your points integrate the residual). The network never appears except through $C_{quad}$ (which depends on the residual's regularity and may grow with $N$).

## Why it works

1. **Residual to error.** Put $v=u_\theta$ and use $\mathcal D(u)=f$: $\|u-u_\theta\|_X\le C_{pde}\|f-\mathcal D(u_\theta)\|_Y=C_{pde}\|R_\theta\|_Y$ (L4#s10: $\mathcal E\le C_{pde}\mathcal E_G$ in lecture notation). This is exactly the a posteriori use of a well-posedness estimate; for Poisson $C_{pde}$ comes from [[poincare-friedrichs-coercivity]].
2. **Residual to training loss.** $\|R_\theta\|_{L^p}^p=\int|R_\theta|^p$ is an integral; $\mathcal E_T^p=\sum_iw_i|R_\theta(y_i)|^p$ is its quadrature. Apply the quadrature bound to $g=|R_{\theta^*}|^p$: $\|R\|_p^p\le\mathcal E_T^p+C_{quad}N^{-\alpha}$, then $(a+b)^{1/p}\le a^{1/p}+b^{1/p}$ gives $\|R\|_p\le\mathcal E_T+C_{quad}^{1/p}N^{-\alpha/p}$ (L4#s11: $\mathcal E_G\le\mathcal E_T+C_{quad}(u_{\theta^*})^{1/p}N^{-\alpha/p}$).
3. **Chain.** Multiply step 2 by $C_{pde}$ and use step 1: eq. 2.22.
4. **Rates by point choice** (MM Sec. 2.2): Gauss rules for $\bar d\le4$, $\alpha$ set by the integrand's regularity; Sobol/QMC for $4\le\bar d\approx20$ with bounded Hardy-Krause variation, error $\sim(\log N)^{\bar d}N^{-1}$ so $\alpha=1$; Monte Carlo for $\bar d\gg20$, $\alpha=\frac12$ in the RMS sense ([[empirical-average-estimators]]).
5. **Approximation (Q1).** $\mathcal E_G\le C(u,u_\theta)\|u-u_\theta\|_{W^{s,p}}$ with $s$ the order of $\mathcal D$ (L4#s20), so a network that approximates $u$ in $W^{s,p}$ ([[universal-approximation-rates]]) has a small residual. Whether training *finds* it is left open (L4#s19: training error is "a black box"; see [[pinn-operator-preconditioning]]).
6. **General decomposition** (from paper: arXiv 2402.10926, eq. 3.11): $\mathcal E^*\le C\big(\mathcal E_G(\hat\theta)+2\sup_\theta|\mathcal E_T(\theta,S)-\mathcal E_G(\theta)|+\mathcal E_T^*-\mathcal E_T(\hat\theta)\big)^\alpha$: approximation + generalisation gap + optimisation, with the stability exponent $\alpha$ ($\alpha<1$ for conditionally stable problems).

## Variants and scaling up

- **Stability constants can blow up: Burgers.** Lecture form $\mathcal E\le Ce^{CT}(\mathcal E_T+C_qN^{-\alpha})$ with $C=C(\|\nabla u^\nu\|_\infty)$, and $\|\nabla u^\nu\|_\infty\sim1/\sqrt\nu$, so the bound degrades at shocks (L4#s18). Paper form: Thm 4.1 / eq. 4.8 with $C=1+2C_{f,u,u^*}$, $C_{f,u,u^*}=|f''(\max\{\|u\|_\infty,\|u^*\|_\infty\})|\,\|u_x\|_\infty$ (eq. 4.9); the paper says the bound stops controlling the error as $\nu\to0$. Fix: weak PINNs (wPINNs) with an $L^1$ bound proved by Kruzkov's doubling of variables (from paper: arXiv 2402.10926, Thm 5.10, eq. 5.24).
- **Boundary residual weighs more.** Semilinear heat (MM Thm 3.1, eq. 3.12): $\mathcal E_G\le C_1\big(\mathcal E_T^{tb}+\mathcal E_T^{int}+C_2(\mathcal E_T^{sb})^{1/2}+\text{quad}\big)$, $C_1=\sqrt{T+(1+2C_f)T^2e^{(1+2C_f)T}}$, $C_2=\sqrt{C_{\partial D}T^{1/2}}$: the boundary residual enters under a square root, motivating larger boundary weights.
- **Dimension-free Kolmogorov PDEs** (L4#s13-15): heat and Black-Scholes in $d\gg1$; a tanh network of size $O(\epsilon^{-\alpha(d)})$ polynomial in $d$ emulates Monte Carlo via Dynkin's formula, and $\mathcal E_G^2\sim O(\mathcal E_T^2+C\log(\sqrt N)/\sqrt N)$ via Hoeffding (De Ryck-Mishra 2021, as stated on L4#s14).
- **Random points, covering numbers** (from paper: arXiv 2402.10926, Thm 6.2, eq. 6.5): $\mathbb E[\mathcal E_G(\theta^*(S))^2]\le\mathbb E[\mathcal E_T(\theta^*(S),S)^2]+\sqrt{\frac{2c^2(n+1)}{N}\ln(R\mathfrak L\sqrt N)}$ for $N\ge2c^2e^8/(2R\mathfrak L)^{n/2}$, $n$ parameters in the box $\Theta=[-R,R]^n$, Lipschitz constant $\mathfrak L$: Hoeffding ([[chernoff-mgf-method]]) on an $\epsilon$-net of parameter space plus a union bound ([[union-bound-epsilon-net]]).
- **Navier-Stokes** (L4#s16): for smooth $u\in H^k$ there is a PINN of size $O(M^{d+1})$ with $\mathcal E_G\le O(M^{1-k}\log M)$, and $\mathcal E^2\sim O(\mathcal E_T^2+N^{-\alpha})$; the divergence residual is needed for stability. (MM itself does incompressible Euler, Sec. 5; the NS result is De Ryck-Jagtap-Mishra as cited on the slide.)
- **Inverse problems are only conditionally stable.** Unique continuation for Poisson: $\|u-u_\theta\|_{H^1}\le C(\log(\text{residual sum}))^{-\tau}$, $\tau\in(0,1)$, from the three-balls inequality (from paper: arXiv 2402.10926, Lemma 5.19, eq. 5.37). This is why noisy data assimilation stalls (L3#s23-25: 1% noise keeps the total error at 1.3-2.3%) and why a [[tikhonov-regularization]] term appears.
- **The norm matters.** Poisson energy: $2(I[w]-I[\tilde u])\le\|w-\tilde u\|^2_{H^1}\le2\max\{2C_P+1,2\}(I[w]-I[\tilde u])$ (from paper: arXiv 2402.10926, Prop. 5.12, eq. 5.27): the Deep Ritz energy gap controls the $H^1$ error with a Poincaré constant. For HJB, Thm 5.14 is a counterexample: for every $p\in(1,d/4)$ there are $w$ with $L^p$ residual below any $\epsilon$ and $W^{m,r}$ error above any $A$, so a stable residual norm needs $p$ growing linearly in $d$. XPINNs are not found stable for Poisson or heat; cPINNs are stable for Navier-Stokes, advection-diffusion and scalar conservation laws (Ex. 5.15). (Taught directly, from C6.4's view:) for elliptic problems the residual measured in $V^*=H^{-1}$ (via the [[riesz-map-dual-space]]) is equivalent to the $H^1$ error, while the strong $L^2$ residual is not; variational PINN losses exploit this ([[weak-formulation-lax-milgram]]).
- **Same logic as Lax.** Consistency (small residual) + stability ($C_{pde}$) gives convergence, as in [[fd-stability-von-neumann]].

## Recognition

- "Does a small PINN loss mean a small error?" → find the PDE's stability estimate ($C_{pde}$), then add the quadrature error for your point type.
- Error gets worse as viscosity $\to0$ / near shocks / long times → $C_{pde}$ depends on $\|\nabla u\|_\infty$ or $e^{CT}$.
- Inverse or data-assimilation problem with noisy data → only Hölder/log stability; expect a noise floor and regularise.
- Telling apart from [[galerkin-cea-quasioptimality]]: Céa is an *a priori* quasi-optimality over a linear trial space ($\|u-u_h\|\le C\inf_v\|u-v\|$); the PINN bound is *a posteriori* (computed from the trained residual) and the trial set is nonlinear, so Céa's Galerkin-orthogonality argument does not apply.
- Telling apart from [[pinn-operator-preconditioning]]: $C_{pde}\sim\|\mathcal D^{-1}\|$ (bottom of the spectrum) controls accuracy at a given loss; $\kappa(\mathcal D^*\mathcal D)$ (both ends) controls how fast training reaches that loss.

## Applications

Pointer key: `L<n>#s<k>` = slide $k$ of https://camlab-ethz.github.io/ai4s-course/fall2025/schedule/AISE25Lect<n>.pdf, title slide $=s1$ in text-extraction order (match by title; checked 2026-12-20). MM = Mishra-Molinaro, arXiv 2006.16144. No official solutions.

- **Abstract theorem and the three-question strategy** (L4#s8-12 "Why do PINNs work for an abstract PDE?", "Key theoretical questions", "On bounds on total error in terms of residuals", "On bounds of residual in terms of training error", "A strategy for PINN error bounds"; MM Thm 2.6).
- **Kolmogorov PDEs** (L4#s13-15): numerical results heat $d=20/50/100$: training 0.006/0.006/0.004, total 0.79%/1.5%/2.6%.
- **Burgers shock vs rarefaction.** Slide table (L4#s18): $\nu=10^{-3},10^{-4},0$: shock 1.0%, 11.2%, 23.1%; rarefaction 2.2%, 1.6%, 1.2%. MM Tables 3-4 (sine data, shock): $\nu=0.01/\pi,0.005/\pi,0.001/\pi,0$: 1.0%, 1.2%, 11.0%, 23.0%; rarefaction 2.2%, 1.8%, 1.6%, 1.2%. The rarefaction stays easy because $\|u_x\|_\infty$ stays bounded.
- **Navier-Stokes rates** (L4#s16 "Navier-Stokes equations").
- **Approximation step** (L4#s20-21 "On the smallness of Training Error").
- **Noisy data assimilation** (L3#s23-25, Poisson) explained by conditional stability (ActaNum Lemma 5.19).
- **Work-precision motivation** (L1#s32): explicit FD for the heat equation costs $C\sim\Delta x^{-(d+2)}\sim\mathcal E^{-(d+2)/2}$; the PINN bound with MC points has no $d$ in the rate $N^{-1/2}$ (constants may still depend on $d$).

Note (errata): **notation clash.** The slides and the Acta Numerica survey call the residual norm $\|R_\theta\|$ the "generalisation error" $\mathcal E_G$ and the true error $\mathcal E$ ($\mathcal E^*$); MM (arXiv 2006.16144, eq. 2.20) call the true error $\mathcal E_G$. The slide's Burgers rows $\nu=10^{-3},10^{-4}$ match MM's $\nu=0.01/\pi\approx3.2\cdot10^{-3}$ and $0.001/\pi\approx3.2\cdot10^{-4}$ (rarefaction 2.2%, 1.6%), and the shock percentages 11.2% / 23.1% differ slightly from MM's 11.0% / 23.0%.

## Facets

- statement
- derivation
- recognition
- applications
- stability-assumption
- residual-to-error
- quadrature-error-term
- point-sampling-rates
- approx-gen-opt-decomposition
- notation-clash-E_G
- constant-blowup-at-shocks
- boundary-residual-square-root
- wpinn-L1-stability
- conditional-stability-inverse
- covering-number-gap
- dimension-free-kolmogorov-dynkin
- norm-choice-matters
- apriori-vs-aposteriori
- C_pde-vs-kappa

## Miss notes

<!-- lg.py and Claude append short notes here about what went wrong in reviews. -->
