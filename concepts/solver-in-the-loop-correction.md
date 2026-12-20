---
id: solver-in-the-loop-correction
title: Solver-in-the-loop: train a learned correction by unrolling it with the coarse differentiable solver
areas: [sciml]
prereqs: [differentiable-physics-training, fd-stability-von-neumann]
confusable: [time-conditioned-operator-learning, multigrid-two-grid, preconditioning]
shares_idea: [multigrid-two-grid, preconditioning, ode-stability-regions-stiffness, fourier-neural-operator, diffusion-models-pde, conjugate-gradient]
sources: [arXiv:2007.00016 Sec. 2-4 and App. A (Eqs. 3 9 12) and Table 1, sources/sciml/pbdl-book/diffphys-code-sol.ipynb#cell0, sources/sciml/pbdl-book/diffphys-code-sol.ipynb#cell1, sources/sciml/pbdl-book/diffphys-code-sol.ipynb#cell9, sources/sciml/pbdl-book/diffphys-code-sol.ipynb#cell15, sources/sciml/pbdl-book/diffphys-code-sol.ipynb#cell21, sources/sciml/pbdl-book/diffphys-code-sol.ipynb#cell25, sources/sciml/pbdl-book/diffphys-code-sol.ipynb#cell34, sources/sciml/pbdl-book/diffphys-code-sol.ipynb#cell36, sources/sciml/pbdl-book/diffphys-code-sol.ipynb#cell41, sources/sciml/pbdl-book/diffphys-examples.md#recurrent-evaluation, sources/sciml/pbdl-book/diffphys-discuss.md#reducing-data-shift-via-interaction, sources/sciml/pbdl-book/diffphys.md#implicit-gradient-calculations, sources/sciml/pbdl-book/probmodels-uncond.md#main-considerations-for-an-evaluation, sources/sciml/pbdl-book/probmodels-uncond.md#comparing-architectures, sources/sciml/pbdl-book/probmodels-uncond.md#stability-criteria, sources/sciml/pbdl-book/probmodels-uncond.md#batch-size-vs-rollout]
---

## Statement

The move: to cut the discretisation error of a cheap **source** solver $\mathcal P_s$ against an accurate **reference** $\mathcal P_r$, learn an additive correction $\mathcal C(\cdot\mid\theta)$ applied after each coarse step, and train it **through $n$ unrolled steps of the hybrid** $\mathcal P_s\mathcal C$ with the differentiable solver. Then the states the network sees in training are the states it will itself produce at inference (no data shift), and the loss sees how each correction propagates through later solver steps.

Setup (from paper: arXiv:2007.00016, Sec. 2 and App. A; sources/sciml/pbdl-book/diffphys-code-sol.ipynb#cell1). Reference states $\mathbf r\in\mathscr R$, source states $\mathbf s\in\mathscr S$, a transfer $\mathcal T$ (in the experiments bi- or tri-linear downsampling) with $\mathbf s_t=\mathcal T\mathbf r_t$ and $\mathbf s_{t+n}=\mathcal P_s^n(\mathcal T\mathbf r_t)$. The three training variants:
- **NON** (Eq. 3): $\arg\min_\theta\sum_{i=0}^{n}\|\mathbf s_{t+i}+\mathcal C(\mathbf s_{t+i}\mid\theta)-\mathcal T\mathbf r_{t+i}\|$, on states of the *uncorrected* source solver.
- **PRE** (Eq. 9): $\arg\min_\theta\sum_{i=0}^{n}\|\mathbf c_{t+i}-\mathcal C(\tilde{\mathbf s}_{t+i}\mid\theta)\|$, regressing precomputed correction fields $\mathbf c$.
- **SOL** (Eq. 12):
$$\boxed{\arg\min_\theta\sum_{i=0}^{n-1}\big\|\mathcal P_s(\tilde{\mathbf s}_{t+i})+\mathcal C\big(\mathcal P_s(\tilde{\mathbf s}_{t+i})\mid\theta\big)-\mathcal T\mathbf r_{t+i+1}\big\|,\qquad\tilde{\mathbf s}_{t+k}=(\mathcal P_s\mathcal C)^k(\mathcal T\mathbf r_t)}$$
The paper prints the norm as $\|\cdot\|_2$; the PBDL notebook uses the squared $L^2$ error of the final state, $\arg\min_\theta\big((\mathcal P_s\mathcal C)^n(\mathcal T\mathbf r_t)-\mathcal T\mathbf r_{t+n}\big)^2$ (sources/sciml/pbdl-book/diffphys-code-sol.ipynb#cell1) and an $L^2$ over all unrolled steps in code (#cell23).

Read it as: NON learns on the source manifold but is deployed on the corrected one; SOL makes the training inputs $\tilde{\mathbf s}$ depend on $\theta$, so the network is trained on its own distribution, and backprop through the solver (the unroll formula of [[differentiable-physics-training]]) tells each earlier correction how it affected every later state.

## Why it works

1. **The two manifolds.** $\mathcal P_s$ is consistent but under-resolves (e.g. too dissipative); its error after many steps is a structured, repeatable function of the state, so a network can learn it (sources/sciml/pbdl-book/diffphys-code-sol.ipynb#cell0).
2. **Data shift.** A corrected state differs from an uncorrected one, and the difference grows with rollout length. NON's training inputs are uncorrected states; at inference the network sees corrected states it was never trained on. PBDL calls this the classic data-shift problem and SOL an *a-posteriori* remedy: trajectories are generated on the fly by the current network (sources/sciml/pbdl-book/diffphys-discuss.md#reducing-data-shift-via-interaction).
3. **Error dynamics (why unrolling matters).** The hybrid step $\tilde{\mathbf s}\mapsto(\mathcal P_s\mathcal C)(\tilde{\mathbf s})$ is a new time stepper. A small error $e_k$ evolves as $e_{k+1}\approx J e_k+\tau_k$ with $J$ the step Jacobian and $\tau_k$ the local error; modes with $|\lambda(J)|>1$ grow exponentially and are invisible in a single-step loss (sources/sciml/pbdl-book/diffphys-examples.md#recurrent-evaluation). The $n$-step loss contains $J^k$ for $k<n$, so its gradient penalises exactly the corrections that excite growing modes. This is the learned analogue of the amplification-factor argument in [[fd-stability-von-neumann]] / [[ode-stability-regions-stiffness]] (bridge taught directly).
4. **Gradient.** Each network call at step $m$ receives the sum of the effects on all later loss terms through the solver Jacobians: the boxed formula of [[differentiable-physics-training]] with the solver step first and the network second. In PBDL's notebook the first network call therefore gets feedback from the 3 later states of a 4-step unroll (sources/sciml/pbdl-book/diffphys-code-sol.ipynb#cell25).
5. **Making long unrolls trainable.** Start the correction small (PBDL: Xavier-uniform init with gain 0.1, so a multi-step unroll can start immediately; otherwise a curriculum is needed) (sources/sciml/pbdl-book/diffphys-code-sol.ipynb#cell9). The paper pre-trains with short look-ahead (usually SOL$_2$) and then continues with longer ones, and saw no specific gain from starting SOL$_{32}$ from SOL$_2$ vs from SOL$_{16}$ (from paper: arXiv:2007.00016, training details in the appendix).

**Worked example (scalar, taught directly).** Reference $r_{k+1}=a r_k$, source $s_{k+1}=b s_k$ with $a=0.99$, $b=0.95$ (too dissipative), correction $\mathcal C(s)=\theta s$, so the hybrid is $\tilde s_{k+1}=(1+\theta)b\,\tilde s_k$ and the ideal $\theta^*=a/b-1\approx0.042$. Uncorrected, the relative amplitude after $k$ steps is $(b/a)^k$: about $0.27$ after 32 steps. With a mismatch $\theta=\theta^*+\epsilon$, the hybrid ratio is $(1+\epsilon b/a)^k\approx1+k\epsilon b/a$: the error grows linearly in time for small mismatch (PBDL's observed "source error rises linearly", #cell36). The one-step loss weighs $\epsilon$ once; the $n$-step loss $\sum_{k\le n}\big(((1+\theta)b)^k-a^k\big)^2$ weighs it roughly by $\sum_kk^2\sim n^3/3$, so the unroll sharpens the training signal on exactly the slowly compounding error. Linear and noise-free, NON and SOL share the same minimiser here; they separate once the correction must act on states the source solver alone never visits.

## Variants and scaling up

- **SRC / NON / PRE / SOL$_n$**: SRC = source solver alone; PRE needs correction targets computed in advance on the source manifold; SOL$_n$ = $n$-step look-ahead (from paper: arXiv:2007.00016, App. A).
- **Physics-residual loss instead of reference data** (SOL$_{DIV}$ in the CG experiment): needs no reference, but does not see boundary errors (from paper: arXiv:2007.00016, Table 1).
- **Unrolling an iterative solver instead of time**: learn a CG initial guess by backpropagating through CG iterations (sources/sciml/pbdl-book/diffphys.md#implicit-gradient-calculations, "IFT & Time" box; github tum-pbs/CG-Solver-in-the-Loop).
- **Training noise** as a cheaper substitute: perturb inputs with $\mathcal N(0,\sigma)$; best $\sigma\approx10^{-4}$ gives 34.5% improvement on buoyancy vs 60.0% for SOL (from paper: arXiv:2007.00016, main text and appendix).
- **Diffusion-based autoregressive models** (ACDM) reach unconditional stability without unrolling: [[diffusion-models-pde]].
- **Architectures**: FNOs gain less from unrolling because mode truncation already projects out the high frequencies that drive instability; convolutional operators gain the most (sources/sciml/pbdl-book/probmodels-uncond.md#main-considerations-for-an-evaluation; [[fourier-neural-operator]]).

## Recognition

- A cheap coarse solver exists and you want to keep it at inference, improved by a learned closure or correction ("correction task", not "prediction task").
- Rollouts that look fine for a few steps then drift or blow up: train through the rollout.
- Telling apart from [[time-conditioned-operator-learning]]: all2all removes the rollout from training and evaluation (direct jumps in lead time); SOL makes the rollout the training signal.
- Telling apart from [[multigrid-two-grid]]: both pair a coarse representation with a correction for what the coarse level cannot represent, with $\mathcal T$ playing restriction; but multigrid's coarse-grid correction improves the *fine* iterate of one linear solve, while SOL's network corrects the *coarse* state of a time stepper (bridge taught directly).
- Telling apart from [[preconditioning]]: a learned initial guess changes $x_0$ (fewer iterations from a closer start), not the spectrum or $\kappa$ of the operator.

## Applications

- **Paper benchmarks (velocity MAE, Table 1)** (from paper: arXiv:2007.00016, Table 1): wake flow SRC 0.146, PRE 0.031, NON 0.049, SOL$_{32}$ 0.013 (91% better than SRC); buoyancy SRC 1.590 to SOL$_{128}$ 0.620 (60%); forced advection-diffusion SRC 0.248, NON 0.159, SOL$_8$ 0.158 (SOL not better than NON there); 3-D wake SRC 0.167, NON 0.144, SOL$_{16}$ 0.130.
- **Learned CG initial guess** for the pressure Poisson solve: iterations to accuracy $10^{-3}$: SRC 121.6, residual-loss SOL$_{DIV}$ 79.03, SOL$_5$ 29.59 (from paper: arXiv:2007.00016, Table 1, CG row).
- **[notebook] PBDL Karman wake** (phiflow + PyTorch, Re as an input channel, fully convolutional net, `MSTEPS = 4`, batch size 3, Adam): the hybrid's relative error is typically 5-6x lower than the source solver's over 100-step rollouts at unseen Reynolds numbers; the source error rises linearly in time while the hybrid's stays low; exercise: set `msteps=1` (supervised, no gradient through the solver) and compare (sources/sciml/pbdl-book/diffphys-code-sol.ipynb#cell9, #cell15, #cell21, #cell34, #cell36, #cell41; no official solution).
- **Unconditional stability study** (ACDM benchmark, transonic wake *Tra* and cylinder flow *Inc*, rollouts of 200,000 steps): unrolled U-Nets with $m\le4$ training steps are consistently unstable, $m\ge8$ is enough across Mach numbers; residual vs direct prediction, 8x less data, or the backbone do not matter much; one of three noise-trained U-Nets failed on Tra-ext (sources/sciml/pbdl-book/probmodels-uncond.md#comparing-architectures, #stability-criteria).
- **Batch size vs rollout**: smaller batches help but are expensive; at fixed data seen, longer rollouts with a batch that fills GPU memory are the cheapest route to stable networks (sources/sciml/pbdl-book/probmodels-uncond.md#batch-size-vs-rollout).
- **Correction tasks in the wild**: turbulence closures, homogenisation, climate parametrisation (sources/sciml/pbdl-book/diffphys-examples.md, hint box); turbulent mixing layer in [[differentiable-physics-training]].

Note (errata): the paper's text says the residual-loss variant "requires 63% more steps" than SOL in the CG experiment; with the Table 1 numbers (79.03 vs 29.59) it is SOL that needs 63% fewer, i.e. SOL$_{DIV}$ needs about 167% more. The U18 proposal called the advection-diffusion row "forced Burgers"; the table row is advection-diffusion. PBDL's notebook prose states the per-step inequality as $e(\mathcal P_s(\mathcal C(\mathcal T\mathbf r_t)),\cdot)$ (correction before the solver) while the code and Eq. 12 apply the solver first.

## Facets

- statement
- derivation
- recognition
- applications
- source-vs-reference-manifold
- transfer-operator-T
- additive-correction
- non-pre-sol-variants
- data-shift-a-posteriori
- look-ahead-n-error-dynamics
- linear-error-growth-toy
- small-init-and-curriculum
- training-noise-alternative
- learned-initial-guess-cg
- rollout-stability-criteria
- batch-vs-rollout-tradeoff
- fno-frequency-projection

## Miss notes

<!-- lg.py and Claude append short notes here about what went wrong in reviews. -->
