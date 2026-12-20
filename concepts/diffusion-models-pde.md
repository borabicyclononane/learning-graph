---
id: diffusion-models-pde
title: "Diffusion models for chaotic PDEs: learn the conditional law, not the mean (GenCFD, ACDM)"
areas: [sciml]
prereqs: [tweedie-denoising, time-reversal-diffusion, time-conditioned-operator-learning, operator-learning-encode-reconstruct]
confusable: [diffusion-posterior-guidance, flow-matching]
shares_idea: [tweedie-denoising, time-reversal-diffusion, wasserstein-distance, spectral-bias, empirical-average-estimators, flow-matching]
sources: [sources/sciml/aise-slides/AISE25Lect11.pdf#p3, sources/sciml/aise-slides/AISE25Lect11.pdf#p4, sources/sciml/aise-slides/AISE25Lect11.pdf#p5, sources/sciml/aise-slides/AISE25Lect11.pdf#p6, sources/sciml/aise-slides/AISE25Lect11.pdf#p7, sources/sciml/aise-slides/AISE25Lect11.pdf#p10, sources/sciml/aise-slides/AISE25Lect11.pdf#p11, sources/sciml/aise-slides/AISE25Lect11.pdf#p12, sources/sciml/aise-slides/AISE25Lect11.pdf#p19, sources/sciml/aise-slides/AISE25Lect11.pdf#p20, sources/sciml/aise-slides/AISE25Lect11.pdf#p21, sources/sciml/aise-slides/AISE25Lect11.pdf#p22, arXiv:2409.18359 Main Eqs. 1-3 and Sec. 4, SI Eqs. 13 15 18 35 38-45, sources/sciml/pbdl-book/probmodels-time.ipynb#cell1, sources/sciml/pbdl-book/probmodels-time.ipynb#cell2, sources/sciml/pbdl-book/probmodels-uncond.md#comparing-architectures, sources/sciml/pbdl-book/probmodels-ddpm-fm.ipynb#cell1, https://github.com/camlab-ethz/AI_Science_Engineering/blob/main/Tutorial%2011%20-%20Introduction%20to%20JAX%2C%20NDEs%20and%20diffusion%20models.ipynb]
---

## Statement

The move: when the solution map is **chaotic or multiscale** (a tiny change of the input gives an $O(1)$ change of the output), stop regressing a deterministic operator with an $L^2$ loss: its optimum is the *ensemble mean*, which loses the small scales. Learn instead the **conditional distribution** $P(u(t)\mid\bar u)$ with a conditional score-based diffusion model (a denoiser conditioned on the initial data and the lead time), sample it, and evaluate with *statistics* (mean, standard deviation, pointwise Wasserstein distance, spectra) rather than per-sample error.

Setup (Lecture 11, sources/sciml/aise-slides/AISE25Lect11.pdf#p5-p6, #p12). Let $\mathcal S$ be the solution operator, $\bar u^*$ a nominal initial datum and $\delta\bar u$ a small perturbation (measurement noise, discretisation error). The object to approximate is the push-forward law $\mathrm{Law}_{\delta\bar u}\big(\mathcal S(\bar u^*+\delta\bar u)\big)$ (the "statistical solution" of Fjordholm-Lanthaler-Mishra 2016, as cited). **Insensitivity** of a trained network, $\Psi_\theta(\bar u+\delta\bar u)\approx\Psi_\theta(\bar u)$ for $\delta\bar u\ll1$, together with $\mathrm{Lip}(\Psi_\theta)\sim O(1)$ ("edge of chaos"), spectral bias and bounded gradients, forces a deterministic network to collapse to the mean (#p5). From the paper (arXiv:2409.18359, Sec. 4):
$$\boxed{\Psi_\theta(\bar u^*)=\mathbb E_{\delta\bar u}\,\mathcal S(\bar u^*+\delta\bar u)}\qquad(\text{optimal }L^2\text{ network under insensitivity}).$$
Generative alternative (GenCFD; from paper: arXiv:2409.18359 Main Eqs. 1-3, SI Eqs. 13, 15, 18): forward VE noising $du_\tau=\sqrt{2\dot\sigma_\tau\sigma_\tau}\,dW_\tau$, reverse SDE
$$du_\tau=-2\dot\sigma_\tau\sigma_\tau\,\nabla_{u}\log p_\tau(u_\tau\mid\bar u)\,d\tau+\sqrt{2\dot\sigma_\tau\sigma_\tau}\,d\widehat W_\tau,\qquad\nabla_u\log p_\tau(u_\tau\mid\bar u)\approx\frac{D_\theta(u_\tau,\bar u,\sigma_\tau)-u_\tau}{\sigma_\tau^2},$$
with the denoiser trained by $\mathcal J(D_\theta)=\mathbb E_{\bar u}\mathbb E_{u\mid\bar u}\mathbb E_{\eta\sim\mathcal N(0,\sigma_\tau^2I)}\|D_\theta(u+\eta;\bar u,\sigma_\tau)-u\|^2$ (the lecture writes the same objective, #p10-p11; the lead time is an extra input of $D_\theta$).

Read it as: both losses are an average over the same random $u=\mathcal S(\bar u^*+\delta\bar u)$; the plain $L^2$ network is rewarded for outputting its mean, but the *denoiser's* optimum is a function of $u+\eta$, hence a score of the law of $u$, not a single value.

## Why it works

1. **Regression to the mean.** Fix $\bar u^*$ and assume insensitivity, so $\Psi_\theta(\bar u^*+\delta\bar u)\approx\psi:=\Psi_\theta(\bar u^*)$ for all $\delta\bar u$ in the support. Then
$$\mathbb E\|\mathcal S(\bar u^*+\delta\bar u)-\psi\|^2=\big\|\mathbb E\,\mathcal S(\bar u^*+\delta\bar u)-\psi\big\|^2+\mathrm{Var}_{\delta\bar u}\big[\mathcal S(\bar u^*+\delta\bar u)\big],$$
a bias term plus a variance that does not depend on $\theta$; the minimiser is $\psi=\mathbb E\,\mathcal S(\bar u^*+\delta\bar u)$ (bias-variance split, taught directly; the paper states this as its Eq./Sec. 4 argument). For a chaotic $\mathcal S$ the mean over a perturbation ball is smooth and misses the small scales.
2. **The same insensitivity helps the denoiser.** Apply it to $D_\theta(u+\eta;\bar u^*+\delta\bar u,\sigma)\approx D_\theta(u+\eta;\bar u^*,\sigma)$ and change variables to $u=\mathcal S(\bar u^*+\delta\bar u)$: the loss becomes $\mathbb E_{u}\mathbb E_\eta\|D_\theta(u+\eta;\bar u^*,\sigma)-u\|^2$ with $u\sim\mathrm{Law}_{\delta\bar u}(\mathcal S(\bar u^*+\delta\bar u))$. This is exactly the denoising problem of [[tweedie-denoising]] for the law of $u$: its minimiser is $D(v)=\mathbb E[u\mid u+\eta=v]=v+\sigma^2\nabla\log p_\sigma(v)$, the score of the *noised law*, so the insensitivity that kills a regressor recovers the whole distribution (#p12).
3. **Sampling by time reversal.** With scores of the noised laws for all $\sigma_\tau$, the reverse SDE above samples the law starting from noise; this is the construction of [[time-reversal-diffusion]] in the continuous VE form (the drift is $-2\dot\sigma\sigma\times$ score; the shape function $s_\tau$ of the SI is set to $1$ in the main text).
4. **Why the *same fact* gives opposite verdicts.** "The $L^2$-minimiser is a conditional mean" is the engine of Tweedie denoising (good: it yields the score) and the failure of a deterministic surrogate of chaotic flow (bad: it yields the mean). The difference is what is held fixed: the denoiser sees the noisy sample $u+\eta$ and the mean is over $u\mid u+\eta$; the surrogate sees only $\bar u$ and averages over all perturbed outcomes.
5. **Rigorous toy models** (from paper: arXiv:2409.18359, Main Fig. 4 and SI Sec. 7, whose proofs were only partly read): $\mathcal S^\Delta(\bar u)=m(\bar u)+\Lambda(\bar u/\Delta)$ with $\Lambda$ a zero-mean oscillation. An MSE-trained MLP converges to $m$ as $\Delta\to0$, a diffusion-trained MLP to the limiting uniform law; the SI bounds the denoiser error by $C\,L^*\,W_1(\mu^\Delta,\mu)$ using Kantorovich duality ([[wasserstein-distance]]), for a Lipschitz-constrained network with constant $L^*$.

## Variants and scaling up

- **GenCFD architecture** (from paper: arXiv:2409.18359 SI Eqs. 35, 38-45): a UViT denoiser $D_\theta(u_\tau,\bar u,\text{lead time},\sigma)$ with EDM-style preconditioning ($\sigma_{data}=0.5$, noise-level conditioning $c_{noise}(\sigma)=\tfrac14\log\sigma$) and an extra variance term in the loss; Euler-Maruyama sampling with a fixed number of steps (the proposal read $N=128$).
- **Autoregressive conditional diffusion (ACDM)**: for long rollouts condition on the previous state. PBDL's rule: treat the conditioning like the output of the diffusion, i.e. noise and denoise the conditioning jointly with the data so the network is forced to use it (sources/sciml/pbdl-book/probmodels-time.ipynb#cell2). Diffusion-based time predictors are "unconditionally stable": on transonic wake flows, rollouts of 200,000 steps stay stable where noise-trained single-step baselines can fail (sources/sciml/pbdl-book/probmodels-time.ipynb#cell1; sources/sciml/pbdl-book/probmodels-uncond.md#comparing-architectures; compare [[solver-in-the-loop-correction]] for the unrolled-training route).
- **DDPM vs flow matching** as the generative engine on the same RANS-airfoil task; flow matching reaches comparable standard-deviation fields with about 20 steps versus 200 for DDPM, and 1 step fails to give the spread (sources/sciml/pbdl-book/probmodels-ddpm-fm.ipynb#cell39): [[flow-matching]].
- **Guidance by physics** instead of unconditional generation: [[diffusion-posterior-guidance]].

## Recognition

- A PDE with sensitive dependence (turbulence, shocks, fractures) where a trained operator "looks smooth" and its energy spectrum decays too fast: the failure is regression to the mean, not under-training.
- The right target is a *distribution*, so the metrics are statistics: mean, standard deviation, pointwise $W_1$ (spatially integrated), energy spectra, one-point PDFs.
- Telling apart from [[spectral-bias]]: spectral bias is a property of *training dynamics* (low frequencies are learned first); GenCFD's collapse is a property of the *loss and the data law* (an average over an ensemble), and persists even for a perfectly trained network.
- Telling apart from [[diffusion-posterior-guidance]]: GenCFD learns $P(u(t)\mid\bar u)$ from data (a forward problem under uncertainty); guidance solves an inverse problem $p(x\mid y)$ with a simulator in the sampling loop.

## Applications

- **Forward UQ**: ground-truth statistics from ensembles of perturbed runs (macro and micro perturbations), empirical mean and standard deviation of the ensemble ([[empirical-average-estimators]]; from paper: arXiv:2409.18359 SI Eqs. 11, 58-59).
- **3-D Taylor-Green vortex, cylindrical shear layer, nozzle jet, cloud-shock, convective boundary layer**: deterministic baselines (C-FNO, UViT) smear vortices and their spectra decay too fast; GenCFD matches kinetic-energy and vorticity samples, mean, variance, point pdfs and spectra (sources/sciml/aise-slides/AISE25Lect11.pdf#p13-p19; figure-only). Speed: nozzle jet 3.5 h (LBM) vs 1.45 s; cloud-shock 5 h (FVM) vs 0.45 s; convective boundary layer 13.3 h (FDM) vs 3.8 s (#p20).
- **Micro-macro Taylor-Green table**: mean error, standard-deviation error and Wasserstein distance for GenCFD vs C-FNO vs UViT (#p19; the numbers are scrambled in the text extraction, read them off the slide).
- **Toy model** (#p21; paper: Main Fig. 4).
- **Perspective** (#p22): multiscale PDEs, sensitive dependence, structural mechanics, material science, inverse problems and UQ; other generative models (rectified flows, normalizing flows) can be used instead.
- **[tutorial] AISE Tutorial 11 Task 3**: VP SDE $dx=-\tfrac12\beta(t)x\,dt+\sqrt{\beta(t)}\,dw$, score U-Net, ODE/SDE sampling on MNIST (tutorial; read by the U18 proposal, not re-checked here; no official solution).

Note (errata): the SI's general forward SDE has a shape function $s_\tau$ (Eq. 13); the main text's Eq. (1) is the $s_\tau=1$ case, and the denoiser relation in the SI (Eq. 18) additionally divides by $s_\tau$. The metric definitions of SI Sec. 6.9 and the SI Section 7 proofs beyond what is cited were not read; numbers from SI tables are not quoted.

## Facets

- statement
- derivation
- recognition
- applications
- chaotic-sensitivity
- regression-to-mean
- insensitivity-hypothesis
- bias-variance-split
- conditional-law-target
- statistical-solutions-ensembles
- conditional-denoiser
- edm-preconditioning
- ve-sde-sampler
- statistical-metrics
- spectral-collapse-of-deterministic-models
- acdm-rollout-stability
- toy-models

## Miss notes

<!-- lg.py and Claude append short notes here about what went wrong in reviews. -->
