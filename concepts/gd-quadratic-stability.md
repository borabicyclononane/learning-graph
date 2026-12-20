---
id: gd-quadratic-stability
title: Spectral stability of GD on a quadratic: one scalar factor per eigenmode
areas: [18.S995]
prereqs: []
confusable: [descent-lemma-rate-hierarchy, edge-of-stability-central-flows, spectral-contraction]
shares_idea: [ode-stability-regions-stiffness, fd-stability-von-neumann, descent-lemma-rate-hierarchy, spectral-contraction, stationary-iterations-splitting, conditioning-condition-number, proximal-point-resolvent, newton-local-convergence, power-inverse-rayleigh-iteration, chebyshev-acceleration, krylov-polynomial-argument, discrete-laplacian-spectrum, eigenfunction-expansion, sgd-analysis, sgd-noisy-quadratic, pinn-operator-preconditioning, scale-invariant-physics-updates]
sources: [sources/18.S995/optimization.pdf#p1, sources/18.S995/optimization.pdf#p2, sources/18.S995/optimization.pdf#p3, sources/18.S995/optimization.pdf#p4, sources/18.S995/optimization.pdf#p5, sources/18.S995/optimization.pdf#p6, sources/18.S995/optimization.pdf#p7, sources/18.S995/optimization.pdf#p8, sources/18.S995/lecture-02-standard-param.pdf#p3, sources/18.S995/lecture-02-standard-param.pdf#p4, sources/18.S995/lecture-03-ntk.pdf#p1, arXiv:2609.02728#appB.2, arXiv:2607.21716#sec5.2, arXiv:2103.00065#sec2, sources/6.7220/rec07-sol.pdf#p4, sources/6.7220/rec08-nesterov.ipynb#cell27, sources/6.7220/rec08-nesterov.ipynb#cell28, sources/6.7220/lec24-generalized-proximal-point-and-newtons-method.pdf#p6, sources/18.303/Lecture22.pdf#p1]
---

## Statement

The move: to understand what a linear(ized) iteration does, **diagonalize it**. On the quadratic model $\mathcal L(w)=\frac12w^\top Hw$ ($H\succeq0$, minimizer shifted to $w^\star=0$, eigenvalues $\lambda_1\ge\dots\ge\lambda_d\ge0$, $L=\lambda_1$, coordinates $w_i$ in the eigenbasis), gradient descent is
$$w\leftarrow w-\eta Hw\ \Longrightarrow\ w^{(t)}=(I-\eta H)^tw^{(0)},\qquad \mathcal L(w^{(t)})=\frac12\sum_{i=1}^d\lambda_i\big(w_i^{(0)}\big)^2(1-\eta\lambda_i)^{2t}\quad(1).$$
Each eigenmode is multiplied by the scalar $1-\eta\lambda_i$ per step, independently of the others. Read everything off that scalar:
- $0<\eta\lambda_i<1$: monotone decay; $1<\eta\lambda_i<2$: oscillating decay; $\eta\lambda_i=2$: oscillates without decaying; $\eta\lambda_i>2$: diverges.
$$\boxed{\text{GD on a quadratic is stable iff }\ \eta<\frac{2}{\lambda_{\max}(H)}=\frac2L}$$
- Time scale: $(1-\varepsilon)^t\approx e^{-\varepsilon t}$ is $\approx1$ for $t\ll1/\varepsilon$ and $\approx0$ for $t\gg1/\varepsilon$, so after $t$ steps GD has learned every mode with $\lambda\gtrsim1/(\eta t)$ and none below.

Read it as: **the large eigenvalues control how big a step you can take, the small eigenvalues control how long you have to train** (optimization notes, §2.1). Every rate statement about GD on a quadratic (worst case, strongly convex, power law) is a statement about which modes have collapsed by time $t$ and how much loss the rest still carry.

## Why it works

1. **Linear recursion.** $\nabla\mathcal L(w)=Hw$, so one step is the linear map $I-\eta H$; $t$ steps is its $t$-th power.
2. **Diagonalize.** $H=Q\Lambda Q^\top$ with $Q$ orthogonal, so $(I-\eta H)^t=Q(I-\eta\Lambda)^tQ^\top$ and in eigen-coordinates $w_i^{(t)}=(1-\eta\lambda_i)^tw_i^{(0)}$. Plugging into $\frac12\sum_i\lambda_iw_i^2$ gives (1).
3. **Stability.** Mode $i$ stays bounded iff $|1-\eta\lambda_i|\le1$, i.e. $0\le\eta\lambda_i\le2$; the binding mode is the top one, so $\eta<2/\lambda_1$ (strict for decay of the top mode). The regimes are the sign and size of $1-\eta\lambda_i$.
4. **Worst-case rate (the adversary game, §2.1.1).** You fix $t$, $L$, $R=\|w^{(0)}-w^\star\|$; the adversary picks $0\preceq H\preceq LI$ and $w^{(0)}$ after seeing $t$. Take $\eta=1/L$ (costs at most a factor 2). From (1), $\mathcal L(w^{(t)})\le\frac{R^2}2\max_{\lambda\in[0,L]}\lambda(1-\eta\lambda)^{2t}\le\frac{R^2}2\max_\lambda\lambda e^{-2t\eta\lambda}$. With $g(z)=ze^{-z}\le1/e$ at $z=2\eta\lambda t$: $\mathcal L(w^{(t)})\le\frac{R^2}{4\eta t}\cdot\frac1e=\frac{LR^2}{4et}$, worst eigenvalue $\lambda=L/(2t)$. Theorem 1 (smooth convex, $\eta=1/L$): $\mathcal L(w^{(t)})-\mathcal L(w^\star)\le\frac{L\|w^{(0)}-w^\star\|^2}{2t}$. The notes' point: this needs the adversary to plant an eigenvalue at $\asymp L/t$ *and* put the initial displacement on that eigenvector, so it is "unnecessarily pessimistic".
5. **Strongly convex (§2.1.2).** $\lambda_{\min}\ge\mu$, $\kappa=L/\mu$. Balance the extreme factors: $1-\eta\mu=-(1-\eta L)\iff\eta=\frac2{L+\mu}$; then every $\lambda\in[\mu,L]$ contracts by at least $1-\frac{2\mu}{L+\mu}=1-\frac2{\kappa+1}$, so $\mathcal L(w^{(t)})\le\mathcal L(w^{(0)})(1-\frac2{\kappa+1})^{2t}\le\mathcal L(w^{(0)})e^{-4t/(\kappa+1)}$: $O(\kappa\log(1/\varepsilon))$ steps. Theorem 2 states the same rate for $L$-smooth, $\mu$-strongly convex functions.
6. **Beyond quadratics: descent lemma (Lemma 1, §2.1.4).** If $\nabla^2\mathcal L\preceq LI$ everywhere, Taylor with an intermediate point $v$ on the segment gives $\mathcal L(w^{(t+1)})=\mathcal L(w^{(t)})+\langle\nabla\mathcal L,\Delta\rangle+\frac12\Delta^\top\nabla^2\mathcal L(v)\Delta\le\mathcal L(w^{(t)})-\eta(1-\frac{\eta L}2)\|\nabla\mathcal L(w^{(t)})\|^2$ with $\Delta=-\eta\nabla\mathcal L$: the same threshold $2/L$, now guaranteeing monotone decrease without convexity.

**Worked example (taught directly).** $H=\mathrm{diag}(10,1)$, so $2/L=0.2$. With $\eta=0.15$: factors $1-1.5=-0.5$ (mode 1 oscillates and decays, loss factor $0.25$ per step) and $1-0.15=0.85$ (mode 2 decays monotonically, loss factor $0.7225$); after 10 steps mode 1 is at $0.25^{10}\approx10^{-6}$ of its loss, mode 2 still at $0.7225^{10}\approx0.04$: the small eigenvalue sets the time. With $\eta=0.21$ mode 1 has factor $-1.1$ and blows up. The optimal constant step is $\eta=2/11$: factors $-9/11$ and $+9/11=1-2/(\kappa+1)$ with $\kappa=10$.

## Variants and scaling up

- **Units (§1).** $[g]=[\mathcal L]/[w]$, $[H]=[\mathcal L]/[w]^2$, so $[\eta]=[w]^2/[\mathcal L]=1/[H]$: the natural step is an inverse curvature ($\eta=1/\|H\|$, or Newton's $H^{-1}$). Using only $\mathcal L$ and $g$: $[\eta]=[\mathcal L]/[g]^2$, the Polyak step $(\mathcal L(w)-\mathcal L^\star)/\|g\|^2$. For Adam/sign-GD the direction is unitless and $[\eta]=[w]$ (see [[mup-width-scaling]]).
- **Source/capacity rates.** With $\lambda_i=i^{-\alpha_c}$ and per-mode initial loss $b_i\propto i^{-\alpha_s}$, the "which modes have collapsed" count gives $\mathcal L(w^{(t)})\asymp t^{-(\alpha_s-1)/\alpha_c}$ (Theorem 3); this is [[spectral-bias]]'s engine.
- **Function-space version.** For a network, $\eta\asymp1/\|\nabla_\theta f\|^2$ is "$\eta\lambda_{\max}(K)\lesssim$ const" for the tangent kernel; in SP the stable LR range shrinks like $1/m$ with width (lecture 2 heatmap). See [[ntk-linearization]].
- **Momentum.** The same per-mode analysis with a $2\times2$ matrix per eigenvalue gives the threshold $2(1+\beta)/\lambda_1$ (heavy ball): [[momentum-heavy-ball]].
- **SGD: mean-square stability (from paper: Wang-Huang-Li-Wang-Wu 2026, arXiv:2609.02728 App. B.2).** Gaussian linear regression, batch $B$, $\hat H$ the minibatch Hessian: $\mathbb E[\hat HA\hat H]=HAH+\frac1B\big(HAH+\mathrm{tr}(HA)H\big)$ (their Lemma A.1 / Cor. A.2). Tracking second moments $u_{i,k}$ per eigenmode: $u_{i,k+1}=a_iu_{i,k}+\frac{\eta^2}B\lambda_i(\ell_k+\sigma^2)$, $a_i=(1-\eta\lambda_i)^2+\frac{\eta^2}B\lambda_i^2$ (eq. 45), where $\ell_k=\sum_j\lambda_ju_{j,k}$ couples the modes. Local condition $a_i<1\iff\eta<\frac{2B}{(B+1)\lambda_{\max}}$; global condition (Thm B.2) $\kappa_{sgd}(\eta)=\sum_i\frac{\eta\lambda_i}{2B-(B+1)\eta\lambda_i}<1$, whence (Cor. B.3)
$$\frac{2B}{(B+1)\lambda_{\max}+\mathrm{tr}H}\le\eta^{crit}_{sgd}\le\min\Big\{\frac{2B}{(B+1)\lambda_{\max}},\frac{2B}{\mathrm{tr}H}\Big\}.$$
Derivation of the global condition (taught directly, from the stated recursion): at a stationary point $u_i=\frac{\eta^2\lambda_i(\ell+\sigma^2)/B}{1-a_i}$ and $1-a_i=\eta\lambda_i\big(2-\frac{(B+1)\eta\lambda_i}{B}\big)$, so $\ell=\sum_i\lambda_iu_i=(\ell+\sigma^2)\kappa_{sgd}$, finite iff $\kappa_{sgd}<1$. Read it as: the critical LR grows $\propto B$ while $B\lesssim\mathrm{tr}H/\lambda_{\max}$ (an effective rank), then saturates at GD's $2/\lambda_{\max}$; for a power-law spectrum with $\mathrm{tr}H/\lambda_{\max}=O(1)$ it barely grows. Meterez et al. 2026 (arXiv:2607.21716 §5.2, Prop. 1, quoting Mulayoff-Michaeli) state the same picture qualitatively: the mean-square-stable set is monotone in $\eta$ and in the temperature $\tau=\eta/B$, bounded by $\eta_{crit}=2/\lambda_1$ (as for GD) and a $\tau_{crit}$ set by how homogeneous the minibatch Hessians are. (The 11/17 "Linear Regression & Stability" lecture has no posted notes; which source Damian used is unknown.)
- **Implicit steps.** Backward Euler / proximal point has factor $1/(1+\eta\lambda)\in(0,1)$ for every $\lambda>0$: unconditionally stable ([[proximal-point-resolvent]], [[ode-stability-regions-stiffness]]).

## Recognition

- Any "will this iteration blow up / how fast does it converge / what step size" question for a linear or linearized update: find the iteration matrix and its spectrum.
- A loss curve that oscillates but decreases: some mode has $1<\eta\lambda<2$. One that blows up after a LR increase: $\eta\lambda_{\max}$ crossed 2.
- "Why is GD slow on this problem": small eigenvalues (long training), not large ones; "why can't I raise the LR": the top eigenvalue.
- Explicit time-stepping of a stiff linear ODE or a diffusion discretization: same scalar test with $z=-\eta\lambda$ (forward Euler amplification $1+z$).

## Applications

- **Worst-case $O(LR^2/t)$ by the adversary game**, worst eigenvalue $L/(2t)$, bound $LR^2/(4et)$; Theorem 1 (sources/18.S995/optimization.pdf#p4, sources/18.S995/optimization.pdf#p5).
- **Strongly convex step $2/(L+\mu)$ and $O(\kappa\log1/\varepsilon)$**, Theorem 2 (sources/18.S995/optimization.pdf#p5).
- **Descent lemma**, Lemma 1 with proof (sources/18.S995/optimization.pdf#p7, sources/18.S995/optimization.pdf#p8); see [[descent-lemma-rate-hierarchy]].
- **Units, Polyak step, Adam's units, decoupled weight decay $[\gamma]=1/[\eta]$** (sources/18.S995/optimization.pdf#p2, sources/18.S995/optimization.pdf#p3).
- **Prediction-update heuristic $\eta\asymp1/\|\nabla_\theta f\|^2$ and the SP heatmap (stable range $\propto1/m$)** (sources/18.S995/lecture-02-standard-param.pdf#p3, sources/18.S995/lecture-02-standard-param.pdf#p4; sources/18.S995/lecture-03-ntk.pdf#p1).
- **EoS paper's Prop. 1**: on $\frac12x^\top Ax+b^\top x+c$, GD diverges if any eigenvalue exceeds $2/\eta$; each eigen-coordinate evolves independently (from paper: arXiv:2103.00065 §2).
- **SGD critical LR vs batch size** (from paper: arXiv:2609.02728 App. B.2; arXiv:2607.21716 §5.2), facet above; feeds the stability side of [[sgd-noisy-quadratic]].
- **6.7220**: one step on $\frac12x^\top Qx$ with $h=1/L$ is $x_1=(I-\frac1LQ)x_0$ [rec, official solution] (sources/6.7220/rec07-sol.pdf#p4); GD stable for $0<\eta<2/L$ on $\frac12Lx^2$, run at $\eta\in\{1,1.4,1.8,2.1\}/L$ against AGM [rec notebook] (sources/6.7220/rec08-nesterov.ipynb#cell27, sources/6.7220/rec08-nesterov.ipynb#cell28); damped Newton vs GD error maps $(I-hH_t)$ vs $(I-hG_t)$, Remark 4.3 (sources/6.7220/lec24-generalized-proximal-point-and-newtons-method.pdf#p6); see [[newton-local-convergence]].
- **Forward Euler on the heat equation** is GD on $\frac12u^\top Ku-f^\top u$: $\lambda_{\max}\approx4/\Delta x^2$ from the sawtooth $k=\pi$ mode, so $\Delta t<\Delta x^2/2$ (sources/18.303/Lecture22.pdf#p1; [[fd-stability-von-neumann]], [[discrete-laplacian-spectrum]]).
- **Richardson iteration** $x\leftarrow x+\omega(b-Ax)$ is GD on $\frac12x^\top Ax-b^\top x$, optimal $\omega=2/(\lambda_{\min}+\lambda_{\max})$ (taught directly; [[stationary-iterations-splitting]]). GD on a quadratic is also power iteration on $I-\eta H$ ([[power-inverse-rayleigh-iteration]]).
- **PINNs**: the linearized PINN step is GD on a quadratic with matrix $A$ (DRBMB, arXiv:2310.05801 eq. 2.6), so $\eta\propto1/\lambda_{\max}(A)$ and $\kappa(A)\gtrsim K^4$ for Poisson makes the stable step shrink like $K^{-4}$ (from paper, via U17; [[pinn-operator-preconditioning]]).
- Quiz/pset coverage: not available (psets not committed; Aryan: not useful).

Note (errata): the optimization notes overload $L$ (the loss $\mathcal L$, the smoothness constant, and $L=\lambda_1$); keep them apart. Meterez et al. §5.2 writes the SGD second-moment map without the transpose on the right factor (harmless: $H_B$ is symmetric).

## Facets

- statement
- derivation
- recognition
- applications
- eigenmode-factor
- three-regimes
- two-over-lambda-max
- learned-down-to-one-over-eta-t
- worst-case-adversary
- optimal-step-2-over-L-plus-mu
- descent-lemma
- units-of-eta
- polyak-step-from-units
- forward-euler-view
- backward-euler-unconditional
- function-space-stability
- sgd-second-moment-recursion
- gaussian-fourth-moment
- kappa-sgd-renewal
- effective-rank-batch

## Miss notes

<!-- lg.py and Claude append short notes here about what went wrong in reviews. -->
