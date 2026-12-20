---
id: sgd-noisy-quadratic
title: SGD on a noisy quadratic: noise floor, schedules, averaging, critical batch size
areas: [18.S995]
prereqs: [gd-quadratic-stability]
confusable: [sgd-analysis]
shares_idea: [sgd-analysis, gd-quadratic-stability, momentum-heavy-ball, preconditioning, langevin-discretization, empirical-average-estimators, spectral-bias]
sources: [sources/18.S995/optimization.pdf#p1, sources/18.S995/optimization.pdf#p11, arXiv:1907.04164#sec3, arXiv:1812.06162#sec2, arXiv:1812.06162#appC, arXiv:2509.19189#sec4, arXiv:2509.19189#sec5, arXiv:2607.21716#sec4.4, arXiv:2609.02728#appB.2]
---

## Statement

The move (from paper: Zhang et al. 2019, "noisy quadratic model", arXiv:1907.04164 §3.1): model SGD near a minimum as GD on $\mathcal L=\frac12\theta^\top H\theta$ plus additive gradient noise of covariance $C/B$ ($H$, $C$ codiagonal, eigenvalues $h_i$, $c_i$; LR $\alpha$; batch $B$), and track each eigenmode's **mean and variance**. Per mode (eq. 2) $\theta_i(t+1)=(1-\alpha h_i)\theta_i(t)+\alpha\sqrt{c_i/B}\,\xi$, so (eq. 4)
$$\mathbb E\ell_i(t)=(1-\alpha h_i)^{2t}\,\mathbb E\ell_i(0)+\big[1-(1-\alpha h_i)^{2t}\big]\,\boxed{\frac{\alpha c_i}{2B(2-\alpha h_i)}}.$$
Read it as: **bias decays exactly as in GD; the variance settles at a floor proportional to the temperature $\alpha/B$.** Schedules, averaging, momentum, preconditioning and batch-size scaling are all moves in this bias-vs-floor trade.

Provenance: The 11/5 (SGD), 11/10 (Schedules & Averaging) and 11/12 (Critical Batch Size) lectures have no posted notes; the optimization notes only promise that quadratics already show "the role of noise, learning rate schedules, weight averaging, critical batch sizes, and power laws" (sources/18.S995/optimization.pdf#p1). Everything below is from papers.

## Why it works

1. **Variance recursion (steps filled in, taught directly).** $\mathrm{Var}\,\theta_i(t+1)=(1-\alpha h_i)^2\mathrm{Var}\,\theta_i(t)+\alpha^2c_i/B$ (fresh independent noise), mean $(1-\alpha h_i)^t\theta_i(0)$.
2. **Fixed point.** $v_\infty=\frac{\alpha^2c_i/B}{1-(1-\alpha h_i)^2}=\frac{\alpha c_i}{Bh_i(2-\alpha h_i)}$, so $\ell_i=\frac12h_iv_\infty=\frac{\alpha c_i}{2B(2-\alpha h_i)}$; the geometric approach to it gives eq. 4 (valid for $\alpha h_i\le2$).
3. **Consequences.** Larger $\alpha$: faster bias, higher floor. Larger $B$ at fixed $\alpha$: lower floor, same bias speed. If $\alpha h_i\ll1$, the floor depends on $(\alpha,B)$ only through $\alpha/B$: doubling both keeps the floor and halves the bias time (linear LR-batch scaling), until $\alpha h_{\max}$ hits the stability limit.

**Worked example (taught directly).** $h=c=1$, $B=1$: $\alpha=0.1$ gives floor $0.1/3.8\approx0.026$ and bias factor $0.81$ per step; $\alpha=0.05$ gives floor $\approx0.013$ but bias factor $0.9025$ (about twice as many steps). $(\alpha,B)=(0.2,2)$ gives floor $0.2/(4\cdot1.8)\approx0.028$ (almost the same as $(0.1,1)$) with bias factor $0.64$: half the steps, twice the samples per step. That is perfect batch scaling, and it ends once $\alpha$ can no longer grow (stability) or the bias, not the floor, dominates.

## Variants and scaling up

- **One-step model and the gradient noise scale (from paper: McCandlish et al. 2018, arXiv:1812.06162 §2.2).** $\mathbb E[L(\theta-\epsilon G_{est})]\approx L-\epsilon|G|^2+\frac12\epsilon^2\big(G^\top HG+\mathrm{tr}(H\Sigma)/B\big)$ (eq. 2.5); minimizing in $\epsilon$: $\epsilon_{opt}=\frac{\epsilon_{max}}{1+B_{noise}/B}$, $\epsilon_{max}=\frac{|G|^2}{G^\top HG}$, $\Delta L_{opt}=\frac{\Delta L_{max}}{1+B_{noise}/B}$, $B_{noise}=\frac{\mathrm{tr}(H\Sigma)}{G^\top HG}$, $B_{simple}=\frac{\mathrm{tr}\Sigma}{|G|^2}$ (eqs. 2.6-2.9). Steps vs examples: $(S/S_{min}-1)(E/E_{min}-1)=1$, $B_{crit}=E_{min}/S_{min}\approx B_{noise}$ (eqs. 2.11-2.12); at $B_{crit}$ training takes $2\times$ the minimal steps and examples. $B_{noise}$ grows as $|G|$ shrinks (ImageNet: $\sim2{,}000\to100{,}000$); temperature $T\approx\epsilon/B$ and $B_{noise}\propto1/T$ (App. C).
- **Critical batch size (NQM §3.7).** Below it, steps-to-target halve per batch doubling and the optimal LR grows $\propto B$; above it, diminishing then no returns. Momentum and preconditioning raise it; EMA lowers it.
- **Momentum (NQM §3.2, Thm 1).** Overdamped momentum ≈ SGD with LR $\alpha/(1-\beta)$ and floor amplified by $\approx1/(1-\beta)$: no gain at small $B$ (where LR is noise-limited), gain at large $B$ ([[momentum-heavy-ball]]). Polyak momentum enlarges the critical batch size (from paper: Wang et al. 2026, arXiv:2609.02728).
- **Preconditioning (NQM §3.3).** $P=H^p$: equivalent to SGD on $\tilde H=H^{1-p}$, $\kappa\to\kappa^{1-p}$, but the floor increases with $p$ (eq. 10), so Adam/K-FAC-style preconditioning pays off at large batch ([[preconditioning]]).
- **Averaging (NQM §3.4, Thm 2).** EMA $\tilde\theta(t+1)=\gamma\tilde\theta(t)+(1-\gamma)\theta(t+1)$ multiplies the floor by $\frac{(1-\gamma)(1+(1-\alpha h)\gamma)}{(1+\gamma)(1-(1-\alpha h)\gamma)}<1$ without slowing the bias rate. Tail/Polyak averaging makes the variance term decay like $O(1/T)$ instead of flooring (from paper: Meterez et al. 2026, arXiv:2607.21716 §4.4; their LLM fits give $T^{-\gamma}$ with $\gamma\approx1$) ([[empirical-average-estimators]]).
- **Schedules (from paper: Li et al. 2025, functional scaling laws, arXiv:2509.19189).** Intrinsic time $T(\tau)=\int_0^\tau\varphi$ (sum of LRs; eq. 7). Thm 4.2 (eq. 9): $\mathbb E R-\frac{\sigma^2}2\approx M^{-s\beta}+e(t)+\int_0^tK(t-z)[e(z)+\sigma^2]\gamma(z)dz$, $e(t)=(1+t)^{-s}$ (signal), $K(t)=(1+t)^{-(2-1/\beta)}$ (forgetting), $\gamma\propto\eta/B$ (noise injected). Constant LR (Thm 5.2): $E_K\approx M^{-s\beta}+(\eta K)^{-s}+\frac\eta B\sigma^2$, the bias + floor picture with the bias being [[spectral-bias]]'s power law ($s=(\alpha_s-1)/\alpha_c$ in Damian's convention). Decaying at the end (exponential, WSD; Thms 5.3-5.4) keeps most of the intrinsic time while the kernel forgets the noise injected earlier, removing most of the floor.
- **Stability side.** The largest stable LR itself grows $\propto B$ up to $B\approx\mathrm{tr}H/\lambda_{\max}$ (mean-square stability; [[gd-quadratic-stability]]).
- **Langevin bridge (taught directly).** Constant-step SGD near a minimum is a discretized Ornstein-Uhlenbeck / Langevin process at temperature $\propto\alpha/B$; the floor is its stationary variance ([[langevin-discretization]]).

## Recognition

- A loss curve that plateaus at a level that drops when the LR is cut or the batch grows: noise floor.
- "Should I double the batch / scale the LR / add momentum / average / decay at the end?": write bias and floor per mode, see which one limits you.
- "Is my batch past the critical batch size?": compare $B$ with $B_{noise}\approx\mathrm{tr}\Sigma/|G|^2$.
- Versus [[sgd-analysis]]: that is the worst-case expected distance recursion for convex problems ($D^2/(hT)+h\sigma^2$); this is the exact per-mode recursion on quadratics.

## Applications

- **NQM per-mode risk, momentum, preconditioning, EMA, critical batch size, optimal schedules (high then roughly exponential decay; final LR $\propto B$)** (arXiv:1907.04164 §3.1-3.7, §4).
- **Gradient noise scale and steps-examples trade-off** (arXiv:1812.06162 §2.2-2.3, App. C-D).
- **Functional scaling laws for constant, exponential and WSD schedules** (arXiv:2509.19189 §4-5).
- **Averaging in LLM-scale quadratic fits** (arXiv:2607.21716 §4.4).
- **PINN collocation minibatches** are the same object: minibatch residual gradients add noise with covariance $\propto1/B$ (bridge, taught directly).
- Quiz/pset coverage: not available (the SGD quiz is not committed).

Note (errata): notation clashes across papers: NQM's $\alpha$ is the LR and $h_i$ the curvatures; McCandlish's $\epsilon$ is the LR; Li et al.'s $\beta$ is capacity (not momentum) and their $\alpha=s\beta$ is "intrinsic difficulty". NQM assumes $C=H$ in its experiments (§3.5), which they call nontrivial.

## Facets

- statement
- derivation
- recognition
- applications
- additive-noise-model
- per-mode-moment-recursion
- bias-vs-steady-state-risk
- temperature-eta-over-B
- linear-lr-batch-scaling
- one-step-optimal-lr
- gradient-noise-scale
- steps-examples-tradeoff
- critical-batch-size
- momentum-effective-lr
- preconditioning-raises-cbs
- ema-averaging
- intrinsic-time
- schedule-noise-convolution
- wsd-decay-removes-floor

## Miss notes

<!-- lg.py and Claude append short notes here about what went wrong in reviews. -->
