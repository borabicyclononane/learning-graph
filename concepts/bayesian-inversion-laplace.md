---
id: bayesian-inversion-laplace
title: Bayesian inversion: MAP = Tikhonov, and the Laplace posterior from the Hessian
areas: [inverse-problems, probability]
prereqs: [tikhonov-regularization, adjoint-hessian-action, svd-low-rank-approximation]
confusable: [tikhonov-regularization, diffusion-posterior-guidance]
shares_idea: [gaussian-elimination-schur, svd-low-rank-approximation, metropolis-hastings, langevin-discretization, estimating-equation-asymptotics, operator-learning-encode-reconstruct, diffusion-posterior-guidance, entropy-kl-mi]
sources: [sources/inverse-problems/ghattas-willcox-acta-2021.pdf#p26-p35, sources/inverse-problems/ghattas-willcox-acta-2021.pdf#p54-p62, sources/inverse-problems/intro-slides.pdf#p11, sources/inverse-problems/intro-slides.pdf#p35, sources/inverse-problems/notes_ch1.pdf#p4-p5, sources/inverse-problems/spectrum_hessian.pdf#p8, sources/inverse-problems/syllabus-f15.pdf#p2, https://github.com/hippylib/hippylib/blob/0a3a7e3/tutorial/3_SubsurfaceBayesian.ipynb#cell0, https://www.oden.utexas.edu/media/reports/2012/1218.pdf#sec5-7]
---

## Statement

Builds on: [[tikhonov-regularization]] (the MAP point is a Tikhonov solution), [[adjoint-hessian-action]] (Hessian actions and the regularization-preconditioned spectrum) and [[svd-low-rank-approximation]] (truncated eigendecomposition). The new move is to read the Tikhonov functional as a negative log-posterior and its Hessian as an inverse covariance.

The move: treat the parameter as random. With a Gaussian prior $m\sim\mathcal N(m_{pr},\Gamma_{pr})$ and additive Gaussian noise $d=f(m)+\eta$, $\eta\sim\mathcal N(0,\Gamma_{noise})$, Bayes' rule $\pi_{post}=\frac1Z\pi_{like}\pi_{pr}$ (GW 4.1) gives
$$\pi_{post}(m)\propto\exp\!\Big(-\tfrac12\|f(m)-d\|^2_{\Gamma^{-1}_{noise}}-\tfrac12\|m-m_{pr}\|^2_{\Gamma^{-1}_{pr}}\Big)=\exp(-\Phi(m))\qquad(4.4)$$
So:
- **MAP = Tikhonov** with noise-weighted misfit and regularization operator $\Gamma_{pr}^{-1}$ (4.5). It is found by the same inexact Newton-CG.
- **Laplace approximation**: $\pi_{post}\approx\mathcal N(m_{map},H_{map}^{-1})$ with $H_{map}=\nabla^2\Phi(m_{map})=H^{data}_{map}+\Gamma_{pr}^{-1}$, from the second-order Taylor expansion of $\Phi$ at its minimizer (4.6). It is **exact when $f$ is linear**.
- **Make it computable by low rank** (GW 4.7-4.8; hIPPYlib tut3). Solve the generalized eigenproblem $H^{data}_{map}v_j=\lambda_j\Gamma_{pr}^{-1}v_j$ for the $r$ dominant pairs ($V_r^T\Gamma_{pr}^{-1}V_r=I_r$). Then Sherman-Morrison-Woodbury gives
$$\boxed{\Gamma_{post}=H_{map}^{-1}=\Gamma_{pr}-V_rD_rV_r^T+O\Big(\sum_{j>r}\frac{\lambda_j}{1+\lambda_j}\Big),\qquad D_r=\mathrm{diag}\Big(\frac{\lambda_j}{\lambda_j+1}\Big)}$$
Keep the modes with $\lambda_j\gtrsim1$: there the data beat the prior. The rest revert to the prior.

Read it as: the posterior is the prior, minus a low-rank correction in the few directions the data inform. Those are the same directions that make CG converge fast in the deterministic problem.

## Why it works

1. **MAP = Tikhonov** (GW 4.5; Occam vs Bayes slide, intro-slides.pdf#p11). $m_{map}=\arg\max\pi_{post}=\arg\min[-\log\pi_{post}]=\arg\min\Phi$, the regularized least-squares functional (3.3) with weighted norms.
2. **Laplace** (GW §4.3). $\Phi(m)\approx\Phi(m_{map})+g^T(m-m_{map})+\frac12\|m-m_{map}\|^2_{H_{map}}$ with $g(m_{map})=0$, so $\exp(-\Phi)\propto\exp(-\frac12\|m-m_{map}\|^2_{H_{map}})$: a Gaussian with covariance $H_{map}^{-1}$ and normalizer $\det(H^{1/2}_{map})/(2\pi)^{n_m/2}$ (4.6). If $f$ is linear, $\Phi$ is quadratic and this is exact. It stays accurate in poorly informed directions (posterior ≈ Gaussian prior) and in highly informed ones (tiny variance, so linearizing $f$ over the support is fine).
3. **Woodbury on the prior-preconditioned misfit** (derivation taught directly; result in GW 4.8 and hIPPYlib tut3). Write $H^{data}\approx\Gamma_{pr}^{-1}V_r\Lambda_rV_r^T\Gamma_{pr}^{-1}$. Then $(\Gamma_{pr}^{-1}+\Gamma_{pr}^{-1}V_r\Lambda_rV_r^T\Gamma_{pr}^{-1})^{-1}=\Gamma_{pr}-V_r(\Lambda_r^{-1}+V_r^T\Gamma_{pr}^{-1}V_r)^{-1}V_r^T=\Gamma_{pr}-V_r(\Lambda_r^{-1}+I)^{-1}V_r^T$, and $(\lambda^{-1}+1)^{-1}=\lambda/(\lambda+1)$.
4. **Cost** (GW p32-33). A randomized eigensolver needs only $H^{data}$ actions (two linearized PDE solves each, [[adjoint-hessian-action]]) and solves with $\Gamma_{pr}$, which is cheap because $\Gamma_{pr}=(-\gamma\Delta_h+\delta I_h)^{-\nu}$ is an inverse elliptic operator (multigrid, $O(n_m)$). It needs $O(r)$ actions. $r$ is mesh-independent because the dominant eigenfunctions are smooth. Total: $r$ pairs of linearized forward/adjoint solves plus $r$ prior solves.

## Variants and scaling up

- **Prior choice** (GW 4.3). $\Gamma_{pr}=(-\gamma\Delta+\delta I)^{-\nu}$, $\nu>\omega/2$ in $\omega$ space dimensions. This makes the covariance trace-class (bounded pointwise variance, a well-posed infinite-dimensional problem, Stuart 2010). Correlation length $\rho\propto\sqrt{\gamma/\delta}$, variance $\sigma^2\propto\delta^{-\nu}\rho^{-\omega}$. It is a Matérn subclass. hIPPYlib uses $\mathcal A^{-2}$. Infinite-dimensional Bayes needs Radon-Nikodym derivatives instead of densities (vocabulary only).
- **What the low rank buys** (GW p31-32): posterior covariance, pointwise variance $\mathrm{diag}(H^{-1}_{map})$, samples $H^{-1/2}_{map}x$, and $\det(H^{1/2}_{map})$, all in compact form (Villa et al. 2021, hIPPYlib).
- **Optimal experimental design** (GW §4.4, vocabulary). A-optimal: $\min_z\mathrm{tr}(H^{-1})\approx\sum_j\frac{\lambda_j}{1+\lambda_j}$. D-optimal: $\min\det(H^{-1})$, which for linear problems is equivalent to maximizing the expected information gain $\mathbb E_d[D_{KL}(\pi_{post}\|\pi_{pr})]\approx\frac12\sum_j\log(1+\lambda_j)$ (GW print it without the $\frac12$; see errata) ([[entropy-kl-mi]]). A bilevel problem, orders of magnitude costlier than the inversion.
- **Beyond Laplace.** MCMC is the gold standard but needs millions of forward solves for black-box samplers ([[metropolis-hastings]]; random-walk MH tuned to acceptance ≈ 0.234 (from paper: Bui-Thanh 2012 §7.3, via WebFetch); [[langevin-discretization]]). Hessian-informed proposals, transport maps and surrogates exploit the same low-rank structure. U17: about $10^4$ forward solves for MCMC, and FNO-surrogate function-space MCMC in 2.5 min vs 18 h ([[operator-learning-encode-reconstruct]]). U18: SBI and guided diffusion sampling as the generative alternative ([[diffusion-posterior-guidance]]).
- **Frequentist cousin.** The Laplace covariance $H^{-1}$ is the inverse-Fisher / sandwich-type asymptotic covariance of an M-estimator ([[estimating-equation-asymptotics]]).

## Recognition

- "Quantify uncertainty in the inferred field / give error bars / where can the data be trusted": Laplace around the MAP point.
- A regularization term that is a squared elliptic-operator norm: read it as a Gaussian prior with inverse-elliptic covariance.
- Posterior covariance in high dimension: low-rank update of the prior via the prior-preconditioned misfit Hessian, never a dense inverse.

## Applications

- **Worked example (computed here (taught directly)): scalar linear-Gaussian.** $d=am+\eta$, $\eta\sim\mathcal N(0,\sigma^2)$, prior $m\sim\mathcal N(0,\gamma^2)$.
   - $\Phi=\frac{(am-d)^2}{2\sigma^2}+\frac{m^2}{2\gamma^2}$, so $H=\frac{a^2}{\sigma^2}+\frac1{\gamma^2}$ and $m_{map}=\frac{ad/\sigma^2}{H}$: Tikhonov with $\kappa=\sigma^2/\gamma^2$.
   - Generalized eigenvalue: $\lambda=\frac{a^2/\sigma^2}{1/\gamma^2}=\frac{a^2\gamma^2}{\sigma^2}$, the signal-to-noise ratio of the data relative to the prior.
   - Posterior variance $H^{-1}=\frac{\gamma^2}{1+\lambda}=\gamma^2-\gamma^2\frac{\lambda}{1+\lambda}$: exactly the Woodbury form, with $V=\gamma$ ($V^T\Gamma_{pr}^{-1}V=1$). $\lambda\gg1$: the data dominate. $\lambda\ll1$: the posterior ≈ the prior.
- **Linear-Gaussian deconvolution** (from paper: Bui-Thanh 2012 §5-6, via WebFetch). $H=\frac1{\sigma^2}A^TA+\frac1{\gamma^2}\Gamma^{-1}$, $m_{map}=\frac1{\sigma^2}H^{-1}A^Ty_{obs}$ = posterior mean, $\Gamma_{post}=H^{-1}$, $\kappa=\sigma^2/\gamma^2$.
- **Antarctic ice sheet** (GW §6, PDF pp. 54-62; intro-slides.pdf#p35; spectrum_hessian.pdf#p8). Nonlinear Stokes forward model; log basal friction on the base; prior $\mathcal A^{-2}$ with $\gamma=10$, $\delta=10^{-5}$; 10% noise; 409,545 parameters, 3,785,889 unknowns per state-like field. Spectrum of (4.7) decays like $j^{-3}$, the same for 410K and 1.19M parameters. Truncated at about 5000 modes (0.42%-1.2% of parameters). About 5000 Hessian actions ≈ 10,000 linearized Stokes solves for the posterior, vs 107,578 for the MAP point. Posterior standard deviation varies by two orders of magnitude: reliable under fast ice streams, unreliable in the interior. The dominant eigenfunctions are localized and anisotropic, so prior-only Karhunen-Loève modes would be a poor reduced basis.
- **Course framing** (notes_ch1.pdf#p4-p5). Deterministic vs Bayesian inversion; "the choice of the prior in the probabilistic approach is closely related to regularization methods"; Bayesian inversion is costly at PDE scale. The syllabus lists "Bayesian approach to inverse problems" as the last topic (syllabus-f15.pdf#p2). No assignment covers it.
- **hIPPYlib tut3** (cell 0). Prior $\mathcal A^{-2}=(-\gamma\Delta+\delta I)^{-2}$, generalized eigenproblem with $V^T\Gamma_{pr}^{-1}V=I$, Woodbury formula with $D_r=\mathrm{diag}(\lambda_i/(\lambda_i+1))$.

Note (errata): GW p32 prints $D_r=\mathrm{diag}(\lambda_j/\lambda_{j+1})$; it should be $\lambda_j/(\lambda_j+1)$ (hIPPYlib tut3 and the error term confirm). GW p28 says "in one dimension $\omega=1$ is sufficient, whereas in two and three dimensions we often take $\omega=2$"; both mean $\nu$. GW §4.4 writes $\mathrm{EIG}\simeq\sum_j\log(1+\lambda_j)$; for a linear-Gaussian problem the exact value is $\frac12\log\det(I+\Gamma_{pr}^{1/2}H^{data}\Gamma_{pr}^{1/2})=\frac12\sum_j\log(1+\lambda_j)$ (expected KL from prior to posterior: the trace and mean terms cancel in expectation, leaving half the log-determinant ratio; checked directly, review 2026-12-20). The Antarctic mode count is 4000 on spectrum_hessian.pdf#p8 and about 5000 in GW §6.3.

## Facets

- statement
- derivation
- recognition
- applications
- bayes-for-inverse-problems
- gaussian-likelihood-prior
- map-equals-tikhonov
- kappa-equals-noise-over-prior-variance
- laplace-approximation
- linear-gaussian-posterior-exact
- prior-preconditioned-eigenproblem
- woodbury-low-rank-posterior
- data-beat-prior-lambda-gt-1
- trace-class-prior-vocab
- oed-vocab
- mcmc-as-gold-standard

## Miss notes

<!-- lg.py and Claude append short notes here about what went wrong in reviews. -->
