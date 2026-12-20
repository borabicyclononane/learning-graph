---
id: time-reversal-diffusion
title: Forward-backward (time-reversed) diffusions
areas: [6.7810, sciml]
prereqs: [langevin-discretization, tweedie-denoising]
confusable: [langevin-discretization, forward-backward-chains]
shares_idea: [tweedie-denoising, langevin-discretization, flow-matching, diffusion-models-pde]
sources: [sources/6.7810/lec23-diffusion-sampling.pdf#p3, sources/6.7810/lec23-diffusion-sampling.pdf#p4, sources/6.7810/lec23-diffusion-sampling.pdf#p5, sources/6.7810/lec23-diffusion-sampling.pdf#p6, sources/6.7810/lec23-diffusion-sampling.pdf#p7, sources/6.7810/lec23-diffusion-sampling.pdf#p8, sources/6.7810/lec23-diffusion-sampling.pdf#p9, sources/6.7810/lec23-diffusion-sampling.pdf#p10]
---

## Statement

The move: to turn easy noise into samples from an unknown $p^\star$ given only data, **run a known noising diffusion forward from the data, then simulate its time reversal**. The reverse chain's drift is the forward drift minus twice the score of the forward marginal at that time, and each of those scores is learned by Tweedie regression on consecutive pairs of the forward trajectories.

**Forward ("noisification").** $X^0\sim p^\star$,
$$X^{k+1}=X^k+\delta g^k(X^k)+\sqrt{2\delta}W^k,\quad k=0,\dots,K-1\qquad(\text{FB.1.5a})$$
Standard choice $g^k(x)=-x$: $X^{k+1}=(1-\delta)X^k+\sqrt{2\delta}W^k$ (FB.1.5b), marginals $p^k_\delta\to N\big(0,(1-\delta/2)^{-1}I_d\big)$ for $\delta\in(0,1)$.

**Backward.** With $p^{k+1}_\delta$ the law of $X^{k+1}$,
$$\boxed{h^{k+1}(x)=g^{k+1}(x)-2\nabla_x\log p^{k+1}_\delta(x)}\ (\text{FB.1.6a}),\qquad\widetilde X^k=\widetilde X^{k+1}-\delta h^{k+1}(\widetilde X^{k+1})+\sqrt{2\delta}\widetilde W^{k+1}\ (\text{FB.1.6b}),$$
from $\widetilde X^K\sim N(0,I_d)$ down to $\widetilde X^0\approx p^\star$.

**Learning $h^{k+1}$.** $\underbrace{X^{k+1}}_{V}=\underbrace{X^k+\delta g^k(X^k)}_{U}+\underbrace{\sqrt{2\delta}}_{\sigma}W^k$ is a Gaussian denoising problem, so regressing $U$ on $V$ gives $\psi(x)\approx x+2\delta\nabla\log p^{k+1}_\delta(x)$ (Tweedie with $\sigma^2=2\delta$), hence $h^{k+1}(x)\approx g^{k+1}(x)-(\psi(x)-x)/\delta$.

Read it as: no single noise level has to be both small (faithful) and large (learnable); each backward step only undoes a $\sqrt{2\delta}$ perturbation of a known marginal, starting from a law that is trivial to sample.

## Why it works

**Reverse-time SDE (appendix, beyond scope).** For $dX(t)=f_t(X(t))dt+\sqrt2\,dB(t)$ on $[0,T]$ with marginals $p_t$, the process $d\widetilde X(t)=\{f_t(\widetilde X_t)-2\nabla_x\log p_t(\widetilde X(t))\}dt+\sqrt2\,d\widetilde B(t)$ run backward from $T$ has $\widetilde X(t)\overset d=X(t)$ for every $t$, in particular $\widetilde X(0)\sim p_0=p^\star$. Discretize with $\widetilde X^k=\widetilde X(k\delta)$ and $\widetilde W\overset d=-\widetilde W$ to get (FB.1.6b).

**Fokker-Planck check ($d=1$).** Forward marginals solve $\partial_tp_t=-\partial_x(f_tp_t)+\partial_x^2p_t$ (FB.1.2a). The backward density solves $\partial_t\tilde p_t=-\partial_x[(f_t-2\partial_x\log p_t)\tilde p_t]-\partial_x^2\tilde p_t$ (FB.1.2d). Plug in $\tilde p_t=p_t$: $2(\partial_x\log p_t)p_t=2\partial_xp_t$, so the right side is $-\partial_x(f_tp_t)+2\partial_x^2p_t-\partial_x^2p_t=\partial_tp_t$. So $p_t$ solves both and the marginals match. The factor 2 is exactly what flips the sign of the diffusion term.

**Forward OU limit.** Variance recursion $v=(1-\delta)^2v+2\delta$ → $v=2\delta/(2\delta-\delta^2)=(1-\delta/2)^{-1}$.

## Variants and scaling up

- With $g^k=-x$: $-\delta h^{k+1}(x)=\delta x+\psi(x)-x$, so $\widetilde X^k=\psi(\widetilde X^{k+1})+\delta\widetilde X^{k+1}+\sqrt{2\delta}\widetilde W^{k+1}$: apply the denoiser, undo the slight forward shrinkage, re-inject a little noise.
- In practice one network $(x,k)\mapsto\psi(x,k;\theta)$ fits all steps from the full trajectory data, since neighbouring $h^k,h^{k+1}$ are close for small $\delta$.
- Error sources: discretization ($\delta>0$), starting from $N(0,I_d)$ rather than the true $p^K_\delta$ (finite $K$, and the OU limit is $(1-\delta/2)^{-1}I_d$, not $I_d$), regression error.
- The backward chain is a time-inhomogeneous ULA-type chain with drift $-h^{k+1}$ ([[langevin-discretization]]).
- Why it beats the naive single-$\sigma$ sampler: [[tweedie-denoising]].

## Recognition

- Generative modelling from samples: "diffusion models", "noise to data", "reverse the noising process".
- A drift correction $-2\nabla\log p_t$ or $g-2\nabla\log p$.
- Regressing (shrunk) $X^k$ on $X^{k+1}$ inside a sampler: Tweedie at $\sigma^2=2\delta$.
- Sanity checks via Gaussians: if $p^\star$ is already the OU stationary law, the reversed chain should look like the forward one.

## Applications

- **Noising a two-component Gaussian mixture**, $K=200$, $\delta=0.025$ (Figure FB.1) (sources/6.7810/lec23-diffusion-sampling.pdf#p4, sources/6.7810/lec23-diffusion-sampling.pdf#p5).
- **Reverse chain recovers the bimodal density** with a Nadaraya-Watson estimate of $h^{k+1}$, $n=1000$ trajectories (Figure FB.2) (sources/6.7810/lec23-diffusion-sampling.pdf#p6).
- **Training each $h^{k+1}$ by Tweedie regression** (sources/6.7810/lec23-diffusion-sampling.pdf#p7, sources/6.7810/lec23-diffusion-sampling.pdf#p8).
- **Reverse SDE, its discretization and the Fokker-Planck check** (sources/6.7810/lec23-diffusion-sampling.pdf#p8, sources/6.7810/lec23-diffusion-sampling.pdf#p9, sources/6.7810/lec23-diffusion-sampling.pdf#p10).
- **Stationary Gaussian check**: $p^\star=N(0,(1-\delta/2)^{-1})$ → score $-(1-\delta/2)x$ → $h(x)=-x+2(1-\delta/2)x=(1-\delta)x$ → $\widetilde X^k=(1-\delta+\delta^2)\widetilde X^{k+1}+\sqrt{2\delta}\widetilde W$, the forward OU chain up to $O(\delta^2)$, as expected for a reversible stationary process.
- Image/video generation motivation (sources/6.7810/lec21-langevin.pdf#p1).
- Quiz coverage: none.

Note (errata): the notes refer to "Lecture 17" for the discretized OU process and the Langevin SDE; that material is in the LD notes (lec21). In the appendix, (FB.1.2c) writes $q_t(y)$ inside a $\partial_s q_s$ equation; it should be $q_s(y)$.

PDE applications: continuous-time VE/VP forms and deterministic counterparts, as used for PDE surrogates.

- **VE and VP forward SDEs**: GenCFD uses $du_\tau=\sqrt{2\dot\sigma_\tau\sigma_\tau}\,dW_\tau$ (the $s_\tau=1$ case of its general forward SDE) with reverse drift $-2\dot\sigma_\tau\sigma_\tau\nabla\log p_\tau(u_\tau\mid\bar u)$, conditioned on the initial data and lead time, sampled by Euler-Maruyama with an exponential $\sigma$ schedule (from paper: arXiv:2409.18359 SI Eqs. 13, 15, 50-51; [[diffusion-models-pde]]). The AISE tutorial uses the VP SDE $dx=-\tfrac12\beta(t)x\,dt+\sqrt{\beta(t)}\,dw$ (tutorial 11 task 3; read by the U18 proposal, not re-checked here).
- **Probability-flow ODE** (drop the Brownian term **and halve the score term**): in the notation above, $\dot x=f_t(x)-\nabla_x\log p_t(x)$ instead of the reverse drift $f_t-2\nabla\log p_t$; Fokker-Planck check: $-\partial_x[(f_t-\partial_x\log p_t)p_t]=-\partial_x(f_tp_t)+\partial_x^2p_t$, so it is a deterministic transport with the same marginals (taught directly). PBDL's text says "remove the Brownian term" but its code uses `- 0.5 * forward_fn` (the halved score); in the toy it gives smooth motions toward the modes, in SMDP the lowest reconstruction MSE but poor spectra (sources/sciml/pbdl-book/probmodels-sbisim.ipynb#cell50, #cell51; sources/sciml/pbdl-book/probmodels-phys.md#score-matching-with-differentiable-physics; [[flow-matching]]).
- **Physical dissipation as the forward process (SMDP)**: heat diffusion perturbs and destroys the state; reverse with an approximate inverse simulator plus a learned score correction, $x_m\approx x_{m+1}+\Delta t[\tilde{\mathcal P}^{-1}(x_{m+1})+s_\theta(x_{m+1},t_{m+1})]$ (sources/sciml/pbdl-book/probmodels-phys.md#score-matching-with-differentiable-physics; [[diffusion-posterior-guidance]]).

## Facets

- statement
- derivation
- recognition
- applications
- forward-ou-noising
- ou-stationary-covariance
- reverse-drift-minus-2-score
- forward-step-as-denoising-problem
- sigma-squared-equals-2-delta
- reverse-sde-discretization
- fokker-planck-marginal-matching
- time-conditioned-network
- error-sources
- ve-vs-vp-schedules
- probability-flow-ode
- physical-time-as-diffusion-time

## Miss notes

<!-- lg.py and Claude append short notes here about what went wrong in reviews. -->
