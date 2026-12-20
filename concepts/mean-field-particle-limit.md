---
id: mean-field-particle-limit
title: Mean-field limit: neurons as interacting particles
areas: [18.S995]
prereqs: [mup-width-scaling, synchronous-coupling-ula, chernoff-mgf-method, wasserstein-distance]
confusable: [ntk-linearization]
shares_idea: [coupling-method, synchronous-coupling-ula, langevin-discretization, integration-by-parts-trick, wasserstein-distance, mup-width-scaling, index-model-overlap-dynamics]
sources: [sources/18.S995/lectures-04-06-mup-mean-field.pdf#p4, sources/18.S995/lectures-04-06-mup-mean-field.pdf#p5, sources/18.S995/lectures-04-06-mup-mean-field.pdf#p6, sources/18.S995/lectures-04-06-mup-mean-field.pdf#p7, sources/18.S995/lectures-04-06-mup-mean-field.pdf#p8, sources/18.S995/feature-learning.pdf#p4]
---

## Statement

Builds on: the synchronous-coupling move from 6.7810 ([[synchronous-coupling-ula]], [[coupling-method]]: run two processes on the same randomness and control their gap by a Grönwall recursion), plus Hoeffding ([[chernoff-mgf-method]]) and μP's update bookkeeping ([[mup-width-scaling]]). New here: the coupled partner is a "ghost" driven by the *limiting* prediction, which makes the ghosts i.i.d.

The move: a two-layer μP network, written with forward multipliers and common LR $\eta_0m$,
$$f(x)=\frac1m\sum_{j=1}^m\phi(x;\theta_j),\qquad \phi(x;\theta)=a\,\sigma(w\cdot x),\quad\theta_j=(a_j,w_j)\stackrel{iid}\sim\rho_0,$$
is $m$ **particles** in $\mathbb R^{d+1}$ that interact only through the shared prediction. An SGD step on $(x_t,y_t)$: $\theta_j\leftarrow\theta_j-\eta_0\,\ell'(f(x_t),y_t)\nabla_\theta\phi(x_t;\theta_j)$ (the LR's $m$ cancels the $1/m$ in each neuron's gradient, so each neuron moves $\Theta(1)$). As $m\to\infty$, $f$ concentrates, every neuron sees the same deterministic update, and the neurons stay i.i.d.: follow one random neuron driven by the averaged prediction (Def. 2, mean-field dynamics):
$$\bar f_t(x)=\mathbb E\,\phi(x;\bar\theta_t),\qquad \bar\theta_{t+1}=\bar\theta_t-\eta_0\,\ell'(\bar f_t(x_t),y_t)\nabla_\theta\phi(x_t;\bar\theta_t),\quad\bar\theta_0\sim\rho_0,\ \rho_t=\mathrm{law}(\bar\theta_t).$$
Theorem 1 (bounded init $\|\theta\|\le K$, $\sigma,\ell\in C^2$, $\|x_t\|,|y_t|\le R$): for every $\|x\|\le R$, $\delta\in(0,1)$, with probability $\ge1-\delta$,
$$\boxed{|f_T(x)-\bar f_T(x)|\le C_T\sqrt{\frac{\log(2/\delta)}m}}\qquad(C_T\text{ independent of }m).$$
In continuous time (small LR, full batch) the law $\rho_s$ solves the continuity equation $\partial_s\rho_s+\nabla_\theta\cdot(\rho_sv_{\rho_s})=0$ with $v_\rho(\theta)=-\mathbb E_{(x,y)}[\ell'(f_\rho(x),y)\nabla_\theta\phi(x;\theta)]$, $f_\rho=\mathbb E_{\theta\sim\rho}\phi(\cdot;\theta)$ (a McKean-Vlasov equation).

Read it as: an infinite-width two-layer net is a *distribution* of neurons that moves; unlike the NTK there is no fixed kernel, the state is all of $\rho_t$. The finite net is $m$ samples from it, accurate to $m^{-1/2}$ for any fixed horizon ("propagation of chaos").

## Why it works

Proof of Theorem 1 (L04 p5-7). Give each neuron a ghost $\bar\theta_j^0=\theta_j^0$ moved by the limiting prediction, $\bar\theta_j^{t+1}=\bar\theta_j^t-\eta_0\bar\ell'_t\nabla_\theta\phi(x_t;\bar\theta_j^t)$, $\bar\ell'_t=\ell'(\bar f_t(x_t),y_t)$; since $\bar f_t$ is deterministic, the ghosts are i.i.d. with law $\rho_t$. Split
$$|f_t(x)-\bar f_t(x)|\le\underbrace{\frac1m\sum_j|\phi(x;\theta_j^t)-\phi(x;\bar\theta_j^t)|}_{\text{coupling error}}+\underbrace{\Big|\frac1m\sum_j\phi(x;\bar\theta_j^t)-\bar f_t(x)\Big|}_{\text{sampling error }\varepsilon_t(x)}.$$
1. **Localization.** By induction all neurons and ghosts stay in a ball of radius $r_t$ independent of $m$ (the update is a continuous function on a compact set); so $\phi,\nabla\phi,\nabla^2\phi,\ell',\ell''$ are bounded there.
2. **Sampling error.** Bounded i.i.d. ghosts: Hoeffding gives $\varepsilon_t(x)\lesssim\sqrt{\log(2/\delta)/m}$; union bound over the $T+1$ pairs $(t,x_t)$ and the final $x$ (constants may depend on $T$).
3. **Coupling error.** $D_t=\frac1m\sum_j\|\theta_j^t-\bar\theta_j^t\|$; $\phi$ Lipschitz on the ball gives $|f_t-\bar f_t|\lesssim D_t+\varepsilon$. Subtract the updates, add and subtract $\bar\ell'_t\nabla\phi(x_t;\theta_j^t)$: $\|\theta_j^{t+1}-\bar\theta_j^{t+1}\|\le\|\theta_j^t-\bar\theta_j^t\|+\eta_0|\ell'_t-\bar\ell'_t|\cdot O(1)+\eta_0|\bar\ell'_t|\cdot O(\|\theta_j^t-\bar\theta_j^t\|)$, so $D_{t+1}\le(1+C)D_t+C\varepsilon$, $D_0=0$, hence $D_t\le e^{Ct}\varepsilon$.

Continuity equation (L04 p7): for a test function $\psi$, $\frac d{ds}\mathbb E\psi(\bar\theta_s)=\mathbb E[\nabla\psi\cdot v_{\rho_s}]$; write both sides as integrals against $\rho_s$ and integrate by parts: $\int\psi\,\partial_s\rho_s=-\int\psi\,\nabla\cdot(\rho_sv_{\rho_s})$ for all $\psi$ (the weak form; [[integration-by-parts-trick]]).

**Worked example (taught directly, from the proof's constants).** Take the Grönwall recursion with $C=1$, horizon $T=5$: $D_5\le(2^5-1)\varepsilon=31\varepsilon$. With $m=10^4$ and $\delta=0.05$, $\sqrt{\log(40)/10^4}\approx0.019$, so the bound is $\approx0.6$ times the hidden constants: fine at $T=5$, but $C_T\sim e^{CT}$ is useless for long training. That exponential is exactly what "uniform-in-time propagation of chaos" research tries to remove (notes cite Chen et al. 2022; Suzuki et al. 2023; Glasgow et al. 2025).

## Variants and scaling up

- **Where NTK fits ($\alpha$-scaling, Chizat et al.).** $f=\frac\alpha m\sum_j\phi(x;\theta_j)$: per-neuron maximal stable LR $\eta_0m/\alpha^2$, each particle moves $\Theta(1/\alpha)$; $\alpha=1$ is mean field (features move), $\alpha=\sqrt m$ is NTK (particles move $m^{-1/2}$); any $\alpha\to\infty$ gives the lazy limit, and NTK is the largest $\alpha$ whose initial output $\alpha/\sqrt m$ stays bounded ([[ntk-linearization]]).
- **Convex in $\rho$, not in the dynamics' geometry (L04 p8).** $f_\rho$ is linear in $\rho$, so $\mathcal L(\rho)=\mathbb E\,\ell(f_\rho(x),y)$ is convex in $\rho$ for convex $\ell$; but the dynamics move mass continuously (they cannot create mass where $\rho$ has none) and are a Wasserstein gradient flow of $\mathcal L$, which is not convex in that geometry, so they can stall ([[wasserstein-distance]]).
- **Noise fixes it (Chizat 2022).** Gaussian noise on every particle update spreads mass; annealing it to zero converges to a minimizer of $\mathcal L(\rho)+\frac\lambda2\mathbb E_\rho\|\theta\|^2$, but worst-case excess loss decays only like $1/\log t$ (mean-field Langevin; [[langevin-discretization]]).
- **No deep particle picture.** For hidden $W_\ell\in\mathbb R^{m\times m}$, "particles" would live in $\mathbb R^m$, which grows with width; the deep limit needs Tensor Programs or dynamical mean-field theory.

## Recognition

- A model that is an average of $m$ identical units with $\Theta(1)$ per-unit movement (two-layer μP nets, ensembles, particle methods): think "distribution of particles + McKean-Vlasov".
- "Does the finite system track the infinite one?": ghost coupling (same init, same data, limiting drift) + Hoeffding + Grönwall.
- "Why can't gradient descent use convexity in $\rho$?": mass transport vs adding mass.

## Applications

- **Def. 2 and the NN-vs-mean-field comparison table** (sources/18.S995/lectures-04-06-mup-mean-field.pdf#p4, sources/18.S995/lectures-04-06-mup-mean-field.pdf#p5).
- **Theorem 1 by ghost coupling** (core worked proof; sources/18.S995/lectures-04-06-mup-mean-field.pdf#p5, sources/18.S995/lectures-04-06-mup-mean-field.pdf#p6, sources/18.S995/lectures-04-06-mup-mean-field.pdf#p7).
- **Continuity equation via test functions; WGF; Chizat's noisy annealing; no deep extension** (sources/18.S995/lectures-04-06-mup-mean-field.pdf#p7, sources/18.S995/lectures-04-06-mup-mean-field.pdf#p8).
- **Mean-field nets beat the NTK on a ReLU single-index target**: test loss drops at $n\approx d$ while the NTK plateaus to $d^2$, $d^4$ (sources/18.S995/feature-learning.pdf#p4; [[index-model-overlap-dynamics]]).
- **Same construction as ULA's $W_2$ contraction** (6.7810: two chains, same Gaussian noise, Grönwall/contraction on the gap) ([[synchronous-coupling-ula]]).
- Quiz/pset coverage: not available.

Note (errata): L04 p4 says "as in Lecture 1" for $f=a^\top\sigma(Wx)$ (Lecture 1 notes are not posted; the same network is in Lecture 2). The notes keep a general velocity $v_\rho$; the gradient form $v_\rho=-\nabla_\theta\frac{\delta\mathcal L}{\delta\rho}$ is not derived there.

## Facets

- statement
- derivation
- recognition
- applications
- particles-as-empirical-measure
- lr-m-cancels-one-over-m
- neurons-stay-iid-to-first-order
- alpha-scaling-lazy-vs-active
- ghost-coupling
- localization
- hoeffding-union-bound
- gronwall-recursion
- propagation-of-chaos
- mckean-vlasov-velocity
- continuity-equation-weak-form
- convex-in-rho-not-in-w2
- noisy-annealed-mean-field
- no-deep-particle-picture

## Miss notes

<!-- lg.py and Claude append short notes here about what went wrong in reviews. -->
