# Review: G-sciml (Opus pass, 2026-12-20)

Checked against the local AISE slides (pdftotext per page; L4 p11 and L7 p14 rendered), the local PBDL book files and notebooks, and the cited arXiv papers via WebFetch (2010.08895, 2107.07562, 2102.09618, 2310.05801, 2402.10926, 2007.14527, 2109.01050, 2006.16144, 2305.19913, 2302.01178, 2405.19101, 2007.00016; implicit-layers tutorial ch2/4/5).

- fourier-neural-operator: fixed: the eigenvalue of a convolution on $\Psi_k$ is $(\mathcal FK)(-k)$ under the slide's convention (note added); erratum added (the slide's $\mathcal F^{-1}$ uses $\Psi_k$, not its conjugate). The paper equations, benchmarks, hyperparameters, MCMC timings and KLM theorems were all checked: ok.
- implicit-differentiation: fixed: the KKT-Jacobian nonsingularity claim (strict complementarity alone is not enough; the standard condition is LICQ + SOSC + strict complementarity, labelled taught directly); the tanh gradient-agreement numbers (about 5e-5, not 1e-5; no unrolled Anderson gradient is printed); "iff" softened for the forward iteration; the ch5 Jacobian erratum completed ($\nu$-block and equality row). The Johnson lec26 and GW pointers were checked: ok.
- pinn-operator-preconditioning: fixed: the description of Krishnapriyan's $\kappa$ estimates (squared by the $L^2$ loss). Everything else checked against 2310.05801, 2402.10926 §7, 2007.14527 and the slides (the slide sign erratum is correct): ok.
- pinn-error-analysis: fixed: a false erratum (L4#s11 *does* have $C_{quad}^{1/p}$, confirmed by rendering the slide) and its echo in step 2; the HJB Thm 5.14 statement, which was garbled (it is a counterexample for $p\in(1,d/4)$); the Thm 6.2 parameter set is the box $[-R,R]^n$; L3 pointers shifted to the local pages (s23-25).
- pinn-residual-training: fixed: L3 slide pointers were off by one throughout (heat s7-8, multi-d s10, finance s11, NS residual s16, KdV s20, data assimilation s22, Poisson table s25, radiative transfer s32-35, inverse k-error s35); the pointer key now refers to the local file pages; frontmatter updated. The numbers were all checked: ok.
- universal-approximation-rates: ok (L2 p20 and L4 p4/p13/p14/p20 checked; Thm 4.3/4.4 checked against the Acta Numerica text; the worked example was recomputed).
- operator-learning-encode-reconstruct: fixed: the curse is now named with LMK's own term ("curse of dimensionality"; "parametric complexity" is Lanthaler-Stuart's later term). Thm 3.3/3.6/3.9, Rem. 3.4 and Lemma 3.25 were checked; the slide numbers were checked; the PCA-floor example was recomputed: ok.
- representation-equivalent-operators: fixed: added an erratum that L7 p14's downsampling filter $\mathrm{sinc}(2\bar w\cdot)$ should have cutoff $w$ (the CNO paper filters with $h_w$). The paper defs, eq. 3.3 and Prop. 3.7 were checked; worked examples 1-2 were recomputed: ok.
- operator-transformers-attention: fixed: errata added for the slides' "softmax$_k$" (it normalises over $j$) and for "permutation invariance" (the layers are equivariant). The slides p14-p39 were checked: ok.
- graph-neural-operators: ok (L9 p16-29 and L10 p8-31 checked).
- time-conditioned-operator-learning: fixed: the all2all count. The lecture's $(K^2+K)/2$ is exactly the $i<j$ count; 11 snapshots give 55 pairs, or 66 with identity pairs as Poseidon counts them. The "Read it as" line said 66 without saying so.
- pde-foundation-model-finetuning: fixed: the "Read it as" line contradicted itself ("about 20" vs "median EG about 50"). Now: 20 samples ⇒ EG ≈ 1024/20 ≈ 50 (paper quote checked). Slides p3-p45 were checked: ok.
- diffusion-models-pde: ok (VE SDE, reverse SDE, Tweedie and bias-variance were re-derived; L11 slides and PBDL cells were checked).
- diffusion-posterior-guidance: ok (PBDL probmodels-phys.md checked line by line, including the lensing numbers and the Tweedie erratum).
- flow-matching: fixed: the OT claim is now precise (the *conditional* path is the OT map between $\mathcal N(0,I)$ and $\mathcal N(x_1,\sigma_{\min}^2I)$; the marginal flow is not OT in general); the pointer for the missing-square remark is now flowmatching cell0. The conditional velocity was re-derived: ok.
- differentiable-physics-training: fixed: Burgers $\Delta x$ (domain $[-1,1]$, $N=128$ gives $1/64$, not $1/128$). The upwind Jacobian example was recomputed; the PBDL numbers were checked: ok.
- solver-in-the-loop-correction: ok (Eqs. 3/9/12, Table 1, the noise result and the 63% erratum were checked against 2007.00016; the scalar toy was recomputed; the notebook claims were checked).
- scale-invariant-physics-updates: ok (level 2: it has a Builds-on line and prereqs; the toy was recomputed; the HIG formula, truncation vs clamping and the SIP numbers were checked in PBDL).

Needs Aryan: none.

Validation: `python3 tools/lg.py validate` → 201 concepts, 0 errors, 0 warnings.
