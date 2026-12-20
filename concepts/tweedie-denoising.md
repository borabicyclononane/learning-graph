---
id: tweedie-denoising
title: Tweedie's formula and denoising score matching
areas: [6.7810, sciml]
prereqs: [langevin-discretization]
confusable: [integration-by-parts-trick]
shares_idea: [integration-by-parts-trick, time-reversal-diffusion, partition-function-free-surrogates, diffusion-models-pde, flow-matching, diffusion-posterior-guidance]
sources: [sources/6.7810/lec23-diffusion-sampling.pdf#p1, sources/6.7810/lec23-diffusion-sampling.pdf#p2, sources/6.7810/lec23-diffusion-sampling.pdf#p3, sources/6.7810/lec23-diffusion-sampling.pdf#p7]
---

## Statement

The move: to estimate a score from samples without second derivatives, **add Gaussian noise and regress the clean variable on the noisy one**. For Gaussian noise the regression function (the MMSE denoiser) equals the observation plus $\sigma^2$ times the score of the noisy density, so learning to denoise is learning the score.

Denoising model $V=U+\sigma W$, $W\sim N(0,I_d)$ independent of $U$ (FB.1.1a); $\phi^*=\arg\min_\phi\mathbb{E}\|U-\phi(V)\|^2$ is $\phi^*(v)=\mathbb{E}[U\mid V=v]$ (FB.1.1b,c). **Tweedie's formula:**
$$\boxed{\mathbb{E}[U\mid V=v]=v+\sigma^2\nabla_v\log p_V(v)}\qquad(\text{FB.1.1d})$$
**Denoising score matching:** $\hat\theta\in\arg\min_\theta\frac1n\sum_i\|U_i-\psi(V_i;\theta)\|^2$ (FB.1.2a), then $\nabla_v\log p_V(v)\approx(\psi(v;\hat\theta)-v)/\sigma^2$ (FB.1.2b).

Read it as: the best denoiser moves the observation uphill on the noisy log density by $\sigma^2\times$ its gradient; plain least-squares regression gives the score of $p_V$ (not of $p_U$).

## Why it works

**MMSE = conditional mean.** $\mathbb{E}\|U-\phi(V)\|^2=\mathbb{E}\|U-\mathbb{E}[U|V]\|^2+\mathbb{E}\|\mathbb{E}[U|V]-\phi(V)\|^2$; the cross term vanishes by the tower property.

**Tweedie (Gaussian integration by parts on the convolution).** $q(w)=(2\pi\sigma^2)^{-d/2}e^{-\|w\|^2/(2\sigma^2)}$ has $\nabla_wq(w)=-\frac{w}{\sigma^2}q(w)$. With $p_V(v)=\int q(v-u)p_U(u)du$, differentiate under the integral (dominated convergence):
$$\sigma^2\nabla_vp_V(v)=\int-(v-u)q(v-u)p_U(u)du=-v\,p_V(v)+\int u\,q(v-u)p_U(u)du.$$
Divide by $p_V(v)$: $v+\sigma^2\nabla\log p_V(v)=\int u\,\frac{q(v-u)p_U(u)}{p_V(v)}du=\int u\,p_{U|V}(u|v)du=\mathbb{E}[U|V=v]$.

## Variants and scaling up

- **Naive sampler (FB.1.3)**: noise data $V_i=U_i+\sigma W_i$, regress, $\hat s_v(v)=(\psi(v;\hat\theta)-v)/\sigma^2$ (FB.1.4), run ULA ([[langevin-discretization]]). Tension: small $\sigma$ keeps $p_V\approx p_U$ but the $1/\sigma^2$ blows up regression error; large $\sigma$ samples a blurred density.
- **Fix**: many small noise levels along a diffusion path ([[time-reversal-diffusion]]); there $U=X^k+\delta g^k(X^k)$, $V=X^{k+1}$, $\sigma^2=2\delta$.
- Versus direct score matching ([[integration-by-parts-trick]]): that targets $s_{p_U}$ but needs $\nabla\cdot s_q$; this targets $s_{p_V}$ with only regression.
- Any regression method works (neural nets, kernels, random forests, Nadaraya-Watson).

## Recognition

- Additive Gaussian noise together with a posterior mean / conditional mean / MMSE estimator.
- Need $\nabla\log p$ but only have samples: noise them and regress.
- Expressions $v+\sigma^2\nabla\log p_V(v)$ or "(denoiser $-$ input)$/\sigma^2$".
- Gaussian prior + Gaussian noise: posterior mean from the score of the marginal.

## Applications

- **Tweedie proof** (sources/6.7810/lec23-diffusion-sampling.pdf#p1, sources/6.7810/lec23-diffusion-sampling.pdf#p2).
- **Score estimation by least squares** (FB.1.2a,b) (sources/6.7810/lec23-diffusion-sampling.pdf#p2).
- **Naive denoise-then-ULA sampler and the $\sigma$ tension** (sources/6.7810/lec23-diffusion-sampling.pdf#p3).
- **Learning the reverse drift**: regress $X^k+\delta g^k(X^k)$ on $X^{k+1}$ → $\psi\approx x+2\delta\nabla\log p^{k+1}_\delta(x)$ (sources/6.7810/lec23-diffusion-sampling.pdf#p7; [[time-reversal-diffusion]]).
- **Gaussian shrinkage check**: $U\sim N(0,\tau^2)$ → $p_V=N(0,\tau^2+\sigma^2)$, score $-v/(\tau^2+\sigma^2)$ → $\mathbb{E}[U|V=v]=v-\frac{\sigma^2v}{\tau^2+\sigma^2}=\frac{\tau^2}{\tau^2+\sigma^2}v$.
- Quiz coverage: none.

Note (errata): §FB.1.2 says the pairs $(V_i,U_i)$ come "from the noising model (FB.1.5b)"; it means the denoising model (FB.1.1a).

PDE applications: the same denoiser appears as a score estimator for PDE solution fields and as the plug-in estimate of a clean state inside simulator guidance.

- **GenCFD conditional denoiser (PDE)**: the score of the noised conditional law is $\nabla_u\log p_\tau(u_\tau\mid\bar u)\approx(D_\theta(u_\tau,\bar u,\sigma_\tau)-u_\tau)/\sigma_\tau^2$, the Tweedie relation with a denoiser $D_\theta$ conditioned on the initial data and the lead time; the denoiser objective is $\mathbb E\|D_\theta(u+\eta;\bar u,\sigma)-u\|^2$ (sources/sciml/aise-slides/AISE25Lect11.pdf#p10; from paper: arXiv:2409.18359 Main Eq. 2; [[diffusion-models-pde]]).
- **Plug-in clean estimate for guidance**: $\hat x(x_t)=\mathbb E[x_0\mid x_t]=x_t+\sigma_t^2\nabla\log p_t(x_t)$ is evaluated through a simulator so that $\nabla_{x_t}\log p(y\mid x_t)\approx\nabla_{x_t}\log p(y\mid\hat x(x_t))$ (sources/sciml/pbdl-book/probmodels-phys.md#physics-guided-flow-matching; [[diffusion-posterior-guidance]]). Note (errata): PBDL prints this estimate as $(\mathbb E_q[x_0\mid x_t]-x_t)/t\sigma^2$, which is the score, not the estimate. The flow-matching analogue is $\hat x_1=x_t+(1-t)v_\theta(x_t,y,t)$ ([[flow-matching]]).
- **Telling-apart, same fact with opposite verdicts**: "the $L^2$ minimiser is a conditional mean" gives the score in denoising (good), but makes a deterministic surrogate of a chaotic PDE regress to the ensemble mean (bad) (sources/sciml/aise-slides/AISE25Lect11.pdf#p5, #p12; [[diffusion-models-pde]]).

## Facets

- statement
- derivation
- recognition
- applications
- mmse-is-conditional-mean
- gaussian-density-gradient-trick
- score-from-denoiser
- denoising-regression-objective
- naive-sampler-sigma-tension
- gaussian-shrinkage-example
- pde-conditional-denoiser
- plug-in-clean-estimate-for-guidance
- mean-regression-vs-denoising-contrast

## Miss notes

<!-- lg.py and Claude append short notes here about what went wrong in reviews. -->
