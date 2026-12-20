---
id: pde-foundation-model-finetuning
title: Pretrain on a few diverse PDE operators, fine-tune on new physics (Poseidon); sample complexity and EG/AG
areas: [sciml]
prereqs: [time-conditioned-operator-learning, operator-transformers-attention, operator-learning-encode-reconstruct]
confusable: [time-conditioned-operator-learning]
shares_idea: [pinn-residual-training, mup-width-scaling]
sources: [sources/sciml/aise-slides/AISE25Lect8.pdf#p6, sources/sciml/aise-slides/AISE25Lect8.pdf#p39, sources/sciml/aise-slides/AISE25Lect12.pdf#p3, sources/sciml/aise-slides/AISE25Lect12.pdf#p4, sources/sciml/aise-slides/AISE25Lect12.pdf#p5, sources/sciml/aise-slides/AISE25Lect12.pdf#p14, sources/sciml/aise-slides/AISE25Lect12.pdf#p16, sources/sciml/aise-slides/AISE25Lect12.pdf#p17, sources/sciml/aise-slides/AISE25Lect12.pdf#p18, sources/sciml/aise-slides/AISE25Lect12.pdf#p20, sources/sciml/aise-slides/AISE25Lect12.pdf#p23, sources/sciml/aise-slides/AISE25Lect12.pdf#p24, sources/sciml/aise-slides/AISE25Lect12.pdf#p32, sources/sciml/aise-slides/AISE25Lect12.pdf#p33, sources/sciml/aise-slides/AISE25Lect12.pdf#p34, sources/sciml/aise-slides/AISE25Lect12.pdf#p35, sources/sciml/aise-slides/AISE25Lect12.pdf#p36, sources/sciml/aise-slides/AISE25Lect12.pdf#p38, sources/sciml/aise-slides/AISE25Lect12.pdf#p39, sources/sciml/aise-slides/AISE25Lect12.pdf#p45, arXiv:2405.19101 Eqs. 10-11, https://github.com/camlab-ethz/AI_Science_Engineering/blob/main/Tutorial%20New%20-%20Transfer%20Learning%20for%20PDEs.ipynb]
---

## Statement

The move: when one neural operator needs $10^3$ to $10^4$ trajectories per task because its error falls only like $E\sim N^{-\alpha}$ with a small $\alpha$, **shift the whole scaling curve** instead of tuning one point of it: pretrain a large time-conditioned operator on a small but *diverse* set of PDE operators (all2all), then fine-tune on the new task with a fresh embedding/recovery and a transferred latent. Judge success by the curve, through two numbers measured against an FNO baseline trained on the task alone.

The caveat (Lecture 12, sources/sciml/aise-slides/AISE25Lect12.pdf#p3): "success is a curve, not a point"; models scale as $E\sim N^{-\alpha}$ with $\alpha$ small, theory predicts even worse rates (Lanthaler-Mishra-Karniadakis 2022, De Ryck-Mishra 2023 as cited on the slide), $10^3$-$10^4$ samples per task are needed, and PDE data are expensive. Poseidon's fine-tuning splits the parameters $\theta=[\hat\theta,\bar\theta]$ with $\dim\bar\theta\ll\dim\hat\theta$ (#p24):
$$[\hat\theta^{r+1},\bar\theta^{r+1}]=[\hat\theta^r,\bar\theta^r]-[\hat\eta_r,\bar\eta_r]\,\nabla_\theta L(\theta^r),\qquad\hat\theta^0=\hat\theta^*\ (\text{pretrained}),\ \ \bar\theta^0\sim\bar P\ (\text{fresh}),$$
with $\hat\eta_r$ small. Metrics (from paper: arXiv:2405.19101, Eq. 11; the slides use the names EG/AG without defining them, #p26 and Lecture 8 #p39), with $E_S$ the relative final-time $L^1$ error using $S$ task trajectories:
$$\boxed{\mathrm{AG}_S=\frac{E_S(\mathrm{FNO})}{E_S(\mathrm{model})},\qquad\mathrm{EG}_S=\frac{S}{s}\ \ \text{where }E_s(\mathrm{model})=E_S(\mathrm{FNO}).}$$
AG is the accuracy ratio at a fixed data budget; EG is how many times fewer trajectories the model needs to match FNO's error at $S$. (The paper's printed EG formula is garbled in the extraction; this is the reading consistent with Table 1, where $S=1024$ for EG and $S=128$ for AG on time-dependent tasks.)

Read it as: instead of asking "how good is the model at 1024 samples", ask "how many samples does it need to reach the baseline's 1024-sample error". Poseidon's headline answer is about 20 samples to reach FNO's 1024-sample error (from paper: arXiv:2405.19101, "a mere 20 samples"), i.e. $\mathrm{EG}\approx1024/20\approx50$; the median AG of about 6.5 was computed from Table 1 values in the extraction, not stated in the text.

## Why it works

1. **What the pretraining data is for.** Six operators on $[0,1]^2\times[0,1]$, periodic BCs, 11 snapshots each at $128\times128$: compressible Euler (CE-RP, CE-CRP, CE-KH, CE-Gauss; 9,640 trajectories each) and incompressible Navier-Stokes (NS-Sines, NS-Gauss; 19,640 each), $77{,}840$ trajectories in all (sources/sciml/aise-slides/AISE25Lect12.pdf#p16-p17; from paper: arXiv:2405.19101, Sec. 3). With all2all this is about $5.1$M examples ([[time-conditioned-operator-learning]]).
2. **Why fine-tuning splits the parameters.** The downstream PDE has its own number and meaning of channels, so the embedding and recovery layers cannot be transferred when the operator is new (non-native usage) and are drawn fresh; the large latent stage encodes generic spatiotemporal structure and is transferred with a small learning rate; the time-conditioning parameters are kept but trained with a larger rate (#p23-p24; from paper: arXiv:2405.19101, Eq. 10: bulk weights $\hat\theta$ at rate $\hat\eta$, time-embedding/norm parameters at a higher rate, embedding/recovery fresh if the PDE is new, or copied with a much larger rate if it is native; no numeric rates were visible).
3. **Why diversity beats volume.** On CE-RPUI the pretrained model learns shocks from CE-RP, large vortices from CE-KH and small vortices from CE-RPC (#p32-p34); a "less diverse" pretraining set scales visibly worse than the full set and even than an eighth of it (#p35-p36), tying to data-mixture effects in language/vision (the lecture's remark).
4. **How much physics sits in the latent.** On Allen-Cahn, fine-tuning all 158M parameters vs only 293K (frozen latent, trainable embeddings): error with 32 trajectories is FNO 3.69%, frozen latent 3.1%, transferred latent 1.35% (#p38-p39). A frozen pretrained latent already beats FNO trained from scratch.

## Variants and scaling up

- **Solution I: physics-informed regularisation.** $\theta^*=\arg\min_\theta\sum_i\big[\|S(f_i)-S_\theta(f_i)\|_Y+\lambda\|\mathcal L(S_\theta(f_i))-f_i\|_Z\big]$ (PINO-style, #p4). The lecture shows it fails even on linear advection $u_t+\beta u_x=0$, $\beta=30$ (#p5); the PDE-residual idea is that of [[pinn-residual-training]].
- **Scaling the model.** Sizes T 21M, B 158M, L 629M, XL 2.5B parameters; pretraining on 8 RTX-4090s takes 22 h (T), 118 h (B), 165 h (L); CNO-FM (109M) 178 h; Poseidon-XL 194 h on GH100 (#p18). Whether error scales as a clean power law in width is the kind of question [[mup-width-scaling]] addresses; the lecture only shows empirical scaling with data and model size (#p46-p47).
- **Other foundation models** (MPP, DPOT, CNO-FM) appear as baselines in the scaling plots (#p30, #p42); they are readings only.

## Recognition

- A new PDE task with a few dozen trajectories: pretrain-then-fine-tune, report the *curve* and EG/AG, not one error.
- "Why not add the PDE residual to the loss?" It did not rescue sample complexity on the lecture's advection test.
- Telling apart from [[time-conditioned-operator-learning]]: all2all and time conditioning are the *recipe inside the pretraining* (architecture-independent); this concept is the *transfer protocol and its evaluation*.

## Applications

- **Poseidon pretraining and the 15 PDEgym downstream tasks**, including unseen physics (Allen-Cahn, Poisson, Helmholtz, wave) (sources/sciml/aise-slides/AISE25Lect12.pdf#p14-p22; the per-task EG/AG table #p27-p28 is figure-only).
- **Headline** (from paper: arXiv:2405.19101): about 20 samples to match FNO's 1024 on the median time-dependent task; the lecture's CNO/scOT/FNO PDEgym table (EG 4.6/5.4/1, AG 2.61/2.56/1; Lecture 8 #p39) is the no-pretraining baseline.
- **CE-RPUI deep dive**: shock/vortex learning, diversity ablation (#p29-p36); **Allen-Cahn and Poisson**: transferred vs frozen latent (#p37-p44).
- **Inference cost** vs a numerical solver taking $10^{-1}$ to $10^2$ s (#p45).
- **[tutorial] AISE "New - Transfer Learning for PDEs"**: Poisson $-\Delta u=f$ with forcings from GP, piecewise-linear and Chebyshev families; transfer across input distributions (tutorial; read by the U18 proposal, not re-checked here; no official solution).

## Facets

- statement
- derivation
- recognition
- applications
- sample-complexity-curve
- pino-regulariser
- pretrain-diversity-over-size
- embedding-recovery-reinit
- two-learning-rates
- eg-ag-metrics
- frozen-latent-probe
- scaling-data-model
- native-vs-nonnative-tasks

## Miss notes

<!-- lg.py and Claude append short notes here about what went wrong in reviews. -->
