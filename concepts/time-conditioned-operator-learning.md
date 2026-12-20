---
id: time-conditioned-operator-learning
title: Time-dependent operator learning: lead-time conditioning and all2all training via the semigroup property
areas: [sciml]
prereqs: [operator-learning-encode-reconstruct, fourier-neural-operator]
confusable: [solver-in-the-loop-correction]
shares_idea: [ode-stability-regions-stiffness, solver-in-the-loop-correction, pde-foundation-model-finetuning, diffusion-models-pde]
sources: [sources/sciml/aise-slides/AISE25Lect9.pdf#p4, sources/sciml/aise-slides/AISE25Lect9.pdf#p6, sources/sciml/aise-slides/AISE25Lect9.pdf#p7, sources/sciml/aise-slides/AISE25Lect9.pdf#p8, sources/sciml/aise-slides/AISE25Lect9.pdf#p9, sources/sciml/aise-slides/AISE25Lect9.pdf#p10, sources/sciml/aise-slides/AISE25Lect9.pdf#p14, sources/sciml/aise-slides/AISE25Lect12.pdf#p15, sources/sciml/aise-slides/AISE25Lect12.pdf#p18, arXiv:2405.19101 Eqs. 4-7, arXiv:2409.18359 SI Eqs. 19-20 and 35, https://github.com/camlab-ethz/AI_Science_Engineering/blob/main/Tutorial%20New%20-%20Time%20Dependent%20CNO.ipynb]
---

## Statement

The move: for an evolution PDE, learn the **whole solution operator** $S(\bar t,u)=u(t+\bar t)$ instead of a fixed-step map. Feed the lead time $\bar t$ into every normalisation layer, and train on **all ordered pairs** $(u(t_i),u(t_j))$, $i<j$, from each trajectory, which the semigroup property makes valid. Then choose at inference between one direct jump and an autoregressive rollout, at any time $t>0$, including times not seen in training.

Setting (sources/sciml/aise-slides/AISE25Lect9.pdf#p4): $u_t+\mathcal L(t,x,u)=0$, $u(0)=\bar u$; solution operator $S:(0,T)\times X\to X$, $S(t,\bar u)=u(t)$; for any increment $S(\Delta t,u(t))=u(t+\Delta t)$. Data are trajectories $(\bar u,u(t_1),\dots,u(T))$. The semigroup law is
$$S(t+s,\bar u)=S\big(s,S(t,\bar u)\big),\qquad\text{so}\quad u(t_j)=S(t_j-t_i,u(t_i))\ \ \text{for every }i<j.$$
**Conditional normalisation** (#p7): after each layer,
$$\boxed{N(w)=g_N(t)\,\frac{w-\mathbb E(w)}{\sqrt{\mathrm{Var}(w)+\epsilon}}+h_N(t)}$$
with $g_N,h_N$ MLPs (linear suffices); instance, batch or layer norm all work. Poseidon uses $\alpha(t)=\alpha t+\bar\alpha$, $\beta(t)=\beta t+\bar\beta$ in a layer norm (from paper: arXiv:2405.19101, Eq. 4; the appendix version uses vector-valued $W_\alpha t+b_\alpha$ and is not fully consistent with the main text).

Training sets (#p8-p9): one-at-a-time uses only $(\bar u,u(t_k))$, i.e. $K$ pairs per trajectory of $K$ later snapshots; **all2all** uses every $i<j$, giving $(K^2+K)/2$ pairs on the slide.

Read it as: a trajectory with 11 snapshots is not 10 samples, it is 55 samples of the same operator at different lead times (66 counting the zero-lead-time identity pairs, as Poseidon does); and the network is told the lead time, so one set of weights covers every $\bar t$.

## Why it works

1. **Why every pair is a legitimate sample.** The state at $t_i$ is itself an initial condition for the same PDE (autonomous, same operator), so $u(t_j)=S(t_j-t_i,u(t_i))$ is exact data for the operator $S(\bar t,\cdot)$ with $\bar t=t_j-t_i$. This is the semigroup property, nothing more.
2. **Counting.** With snapshots $t_0<\dots<t_K$ the pairs $(i,j)$, $i<j$, number $\binom{K+1}{2}=K(K+1)/2$; allowing $i=j$ (zero lead time, the identity) adds $K+1$ more, giving $(K+1)(K+2)/2$. Poseidon counts the latter: 11 snapshots ($K+1=11$) give $66$ pairs per trajectory, and $77{,}840$ trajectories give about $5.1$M training examples (from paper: arXiv:2405.19101; the arithmetic $77{,}840\times66\approx5.14$M differs slightly from the stated 5.11M). The lecture's $(K^2+K)/2$ (#p9, with $t_K=T$ and $\bar u=u(t_0)$) is exactly the $i<j$ count, without the identity pairs.
3. **Why condition on $\bar t$ at every layer.** Putting $\bar t$ only at the input forces the first layer to carry it through the whole network; a per-layer scale and shift $g_N(t),h_N(t)$ (FiLM-style) lets the operator change its behaviour with lead time everywhere. Since $\bar t$ is a continuous input, the learned operator can be evaluated at any $t$, not only the training grid (#p10-p12).
4. **Autoregressive vs direct.** Autoregressive one-step maps $\mathcal{NO}_{\Delta t}^{\circ k}(\bar u)$ need uniformly spaced data, are hard to train for long rollouts, accumulate error, and only evaluate at multiples of $\Delta t$ (#p6). A time-conditioned model can jump directly to $t$ (one evaluation, no accumulation) or roll out in any step pattern (#p9).

## Variants and scaling up

- **Backbones.** The same recipe is used with CNO (time-dependent CNO tutorial), scOT (Poseidon: [[pde-foundation-model-finetuning]]), and FNO (AISE2025 project 2, via the U17 reading). It is architecture-independent.
- **Generative models.** GenCFD's denoiser is conditioned on the lead time and the previous state, and trained on all-to-all pairs (from paper: arXiv:2409.18359, SI Eqs. 19-20, 35): [[diffusion-models-pde]].
- **Rollout as part of training instead.** Solver-in-the-loop training keeps a rollout in the loss and a numerical solver in the loop ([[solver-in-the-loop-correction]]); all2all instead removes the rollout from training by making every direct jump a supervised sample. Both fight the same enemy, error accumulation, which for a hybrid or learned stepper is a question about the amplification factor of the composed step ([[ode-stability-regions-stiffness]]).

## Recognition

- Trajectory data of an evolution PDE with limited trajectories: all2all multiplies the samples without new simulation.
- A need to query at arbitrary or out-of-training times: lead-time conditioning.
- Telling apart from [[solver-in-the-loop-correction]]: that concept trains through a rollout with the numerical solver present at inference; this one is solver-free at inference and trains on direct jumps.

## Applications

- **Autoregressive rollout and its issues** vs the time-conditioned $\mathrm{CNO}(\bar t,u(t))\approx u(t+\bar t)$ (sources/sciml/aise-slides/AISE25Lect9.pdf#p6-p7).
- **One-at-a-time vs all2all** (#p8-p9); **shear-layer results**: error vs time, out-of-distribution times, direct vs autoregressive inference, vanilla vs all2all scaling (#p10-p14; figure-only, numbers not extracted).
- **Poseidon backbone**: scOT with time-conditioned layer norm and all2all; $5.11$M pretraining examples (sources/sciml/aise-slides/AISE25Lect12.pdf#p15, #p18).
- **[tutorial] AISE "New - Time Dependent CNO"**: FiLM layer, all layers time-dependent, "CNO becomes continuous in time", all2all as $O(T^2)$ data augmentation (tutorial; read by the U18 proposal, not re-checked here; no official solution).
- **[project] AISE2025 Project 2** (all2all time-conditioned FNO; via the U17 reading, not re-checked here).

## Facets

- statement
- derivation
- recognition
- applications
- solution-semigroup
- autoregressive-vs-direct
- error-accumulation
- film-conditional-norm
- all2all-pair-count
- continuous-time-evaluation
- ood-times

## Miss notes

<!-- lg.py and Claude append short notes here about what went wrong in reviews. -->
