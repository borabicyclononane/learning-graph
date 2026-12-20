---
id: diffusion-posterior-guidance
title: Solving inverse problems by steering a pretrained diffusion or flow model with a differentiable simulator
areas: [sciml, inverse-problems]
prereqs: [tweedie-denoising, time-reversal-diffusion, differentiable-physics-training, bayesian-inversion-laplace]
confusable: [diffusion-models-pde, bayesian-inversion-laplace]
shares_idea: [flow-matching, langevin-discretization, adjoint-method, tikhonov-regularization, solver-in-the-loop-correction]
sources: [sources/sciml/pbdl-book/probmodels-intro.md#simulation-based-inference, sources/sciml/pbdl-book/probmodels-phys.md#guiding-diffusion-models, sources/sciml/pbdl-book/probmodels-phys.md#physics-guided-flow-matching, sources/sciml/pbdl-book/probmodels-phys.md#physics-based-controls, sources/sciml/pbdl-book/probmodels-phys.md#additional-considerations, sources/sciml/pbdl-book/probmodels-phys.md#an-example-from-astrophysics, sources/sciml/pbdl-book/probmodels-phys.md#score-matching-with-differentiable-physics, sources/sciml/pbdl-book/probmodels-sbisim.ipynb#cell0, sources/sciml/pbdl-book/probmodels-sbisim.ipynb#cell36, sources/sciml/pbdl-book/probmodels-sbisim.ipynb#cell50]
---

## Statement

The move: to sample the posterior $p(x\mid y)$ of an inverse problem $y=\mathcal P(x)$ with a differentiable simulator $\mathcal P$, **keep a generative prior and add the likelihood's pull at every sampling step**. Bayes splits the conditional score; the intractable $\nabla_{x_t}\log p(y\mid x_t)$ is approximated by running the simulator on the *denoised estimate* $\hat x(x_t)$ and backpropagating through it. Use the estimate, not the noisy $x_t$, because simulators fail on noisy inputs.

Setting (sources/sciml/pbdl-book/probmodels-intro.md#simulation-based-inference): forward simulator $y\sim p(y\mid x,z)$ with latent $z$, likelihood $p(y\mid x)=\int p(y,z\mid x)dz$ (usually intractable), posterior $p(x\mid y)=p(y\mid x)p(x)/p(y)$; a conditional density estimator $q_\theta(x\mid y)$ trained on simulations gives fast sampling (simulation-based inference). For a diffusion prior (sources/sciml/pbdl-book/probmodels-phys.md#physics-guided-flow-matching):
$$\boxed{\nabla_{x_t}\log p(x_t\mid y)=\nabla_{x_t}\log p(x_t)+\nabla_{x_t}\log p(y\mid x_t),\qquad p(y\mid x_t)\approx p\big(y\mid\hat x(x_t)\big),\ \ \hat x=\mathbb E[x_0\mid x_t].}$$
The first term is the pretrained score. **Diffusion posterior sampling (DPS)** adds a step along $-\nabla_x\|\mathcal P(\hat x)-y\|_2$ to each denoising update $x_{\rm new}=x-\hat\alpha_t\epsilon_\theta(x,t)+\hat\sigma_t\mathcal N(0,I)$ (#guiding-diffusion-models). For flow matching the estimate is one-step extrapolation $\hat x_1=x_t+(1-t)v_\theta(x_t,y,t)$ ([[flow-matching]]), and instead of adding the gradient PBDL (Holzschuh et al. 2024) feeds a **control signal** to a small second network (about 10% of the weights; the pretrained flow is frozen):
$$c(\hat x_1,y)=\big[C\big(\mathcal P(\hat x_1),y\big);\ \nabla_{\hat x_1}C\big(\mathcal P(\hat x_1),y\big)\big],\qquad\frac{dx}{dt}=v^C_\theta(v,c,t),$$
trained with the ordinary flow-matching loss, only for $t\ge0.8$ where $\hat x_1$ is reliable (#physics-based-controls, #additional-considerations).

Read it as: ask the prior "what clean sample are you heading to?", ask the simulator "how well does that explain $y$?", and nudge the trajectory toward better explanations without letting the simulator overwrite the prior's spread.

## Why it works

1. **Bayes on the score.** $\log p(x_t\mid y)=\log p(x_t)+\log p(y\mid x_t)-\log p(y)$; differentiating in $x_t$ kills $\log p(y)$. The first term is what a trained diffusion model learns; only the likelihood term is new (the decomposition is stated in #physics-guided-flow-matching).
2. **Why plug in the denoised estimate.** $p(y\mid x_t)=\int p(y\mid x_0)p(x_0\mid x_t)dx_0$ is intractable; replacing $p(x_0\mid x_t)$ by a point mass at its mean $\hat x(x_t)=\mathbb E[x_0\mid x_t]$ gives $p(y\mid x_t)\approx p(y\mid\hat x(x_t))$. By Tweedie, $\hat x=x_t+\sigma_t^2\nabla\log p_t(x_t)$ for the VE noising ([[tweedie-denoising]]), so the estimate is free from the same network.
3. **Why guidance on noisy $x$ fails early.** At high noise $\hat x$ is poor and $\mathcal P$ is evaluated far from its valid inputs, so $\nabla\mathcal P$ is meaningless; flow matching's near-straight paths give better $\hat x_1$ earlier, and the control is only used for $t\ge0.8$ (#physics-guided-flow-matching, #additional-considerations).
4. **Why a control network rather than a raw gradient step.** The raw DPS gradient is like an optimisation of the inverse problem and "could pull the different points of the posterior towards a single case favored by the simulator" (#guiding-diffusion-models). With the control network the estimate only enters as an *input* of $v^C_\theta$, trained by the unchanged flow-matching loss, so the theoretical guarantees of flow matching are kept; DPS-style likelihood guidance is not covered by that theory (#additional-considerations).
5. **Gradient through the simulator** is [[differentiable-physics-training]]: reverse-mode chaining of the simulator's transposed Jacobians, i.e. the discrete [[adjoint-method]]; for a non-differentiable simulator a learned encoder $c=\mathrm{Enc}(\mathcal P(\hat x_1),y)$ replaces it with the gradient stopped at $\mathcal P$; for a stochastic simulator $\nabla\mathbb E_z=\mathbb E_z\nabla$, draw $z\sim\mathcal N(0,I)$ per sample in training and keep it fixed per trajectory at inference.

## Variants and scaling up

- **SMDP: physical time as diffusion time** (sources/sciml/pbdl-book/probmodels-phys.md#score-matching-with-differentiable-physics, Holzschuh et al. 2023). A dissipative forward process (e.g. stochastic heat equation) is the noising; reverse with an approximate inverse simulator plus a learned correction, $x_m\approx x_{m+1}+\Delta t\,[\tilde{\mathcal P}^{-1}(x_{m+1})+s_\theta(x_{m+1},t_{m+1})]$; inference integrates $dx=[-\tilde{\mathcal P}^{-1}(x)+Cs_\theta(x,t)]dt+g(t)dW$ by Euler-Maruyama, and $C=1$ without noise gives the probability-flow ODE. A single-step loss is score matching; unrolling several steps (a sliding window of size $S$) relates to maximum-likelihood training of the probability flow (sources/sciml/pbdl-book/probmodels-sbisim.ipynb#cell36). This sampler is a Langevin-type step with an inverse-physics drift ([[langevin-discretization]]).
- **Control from a learned encoder** when $\mathcal P$ is not differentiable (above).
- **Compared with a Laplace-Gaussian posterior** ([[bayesian-inversion-laplace]]): Laplace gives a Gaussian around the MAP via the Hessian; guidance gives samples from a learned, possibly multimodal prior reweighted by the simulator likelihood.

## Recognition

- An observation $y$ of a simulator output and a learned prior over states or parameters: guidance (reweight the prior's sampling by the simulator).
- Need for a posterior (multiple explanations, uncertainty), not just a MAP estimate: generative posterior, not a point solve.
- A requirement for "control over residual accuracy" beyond the network's own error plateau: the simulator's gradient supplies an external refinement knob.
- Telling apart from [[diffusion-models-pde]]: there the target is a conditional law learned from data in a forward problem; here the simulator enters the sampling loop for an inverse problem.
- Telling apart from [[tikhonov-regularization]]: the DPS data-fit pull is Tikhonov-like (a data-misfit gradient added to a prior's pull), but the prior is a learned score and the output is a sample set.

## Applications

- **Strong gravitational lensing** (sources/sciml/pbdl-book/probmodels-phys.md#an-example-from-astrophysics): best classic baseline AIES $\chi^2$ 1.74, flow matching with simulator 1.48 (best possible with the noise: 1.17); inference 10 s (network) vs 19 s (with simulator) vs more than $50\times$ longer for classical solvers (ca. $35\times$ faster than AIES); DPS does not keep up with the classical solvers in accuracy. The text states the lensing result as "competitive with MCMC"; the table is a figure, only the quoted numbers are in the text.
- **Stochastic heat equation (SMDP)**, $u_t=\alpha\Delta u+g\xi$, $32\times32$, recover $x_0$ from $x_T$: ODE inference gives the lowest reconstruction MSE but smooth solutions with high spectral error; the SDE variant (noise as a source of entropy) synthesises high frequencies and has low spectral error, with the same weights (#score-matching-with-differentiable-physics).
- **Toy quadratic SDE** with the learned score field and ODE/SDE sampling (sources/sciml/pbdl-book/probmodels-sbisim.ipynb#cell36, #cell50; notebook, no official solution).
- **Simulation-based inference framing** (posterior vs ABC/MCMC): sources/sciml/pbdl-book/probmodels-intro.md#simulation-based-inference.

Note (errata): PBDL writes the Tweedie estimate as "$(\mathbb E_q[x_0\mid x_t]-x_t)/t\sigma^2$", which is the score (up to sign convention), not the estimate; use $\hat x=x_t+\sigma_t^2\nabla\log p_t(x_t)$ from [[tweedie-denoising]]. The SMDP caption has a typo (`\matcal`). PBDL's rule of thumb is that diffusion modelling is warranted only when the solution is genuinely a distribution; otherwise a deterministic solver is simpler.

## Facets

- statement
- derivation
- recognition
- applications
- bayes-score-split
- tweedie-plug-in-likelihood
- dps-gradient-step
- one-step-extrapolation
- control-network
- gradient-vs-learned-control
- late-time-only-control
- stochastic-simulator-z
- smdp-physics-time-as-diffusion-time
- sbi-posterior-estimator
- aleatoric-vs-epistemic

## Miss notes

<!-- lg.py and Claude append short notes here about what went wrong in reviews. -->
