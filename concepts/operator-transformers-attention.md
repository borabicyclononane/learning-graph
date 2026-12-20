---
id: operator-transformers-attention
title: Attention as a nonlinear kernel-integral operator (operator transformers, ViT/Swin patching, scOT)
areas: [sciml]
prereqs: [fourier-neural-operator, operator-learning-encode-reconstruct]
confusable: [fourier-neural-operator, graph-neural-operators]
shares_idea: [fourier-neural-operator, greens-functions-distributions, graph-neural-operators, representation-equivalent-operators, universal-approximation-rates]
sources: [sources/sciml/aise-slides/AISE25Lect8.pdf#p14, sources/sciml/aise-slides/AISE25Lect8.pdf#p15, sources/sciml/aise-slides/AISE25Lect8.pdf#p16, sources/sciml/aise-slides/AISE25Lect8.pdf#p17, sources/sciml/aise-slides/AISE25Lect8.pdf#p19, sources/sciml/aise-slides/AISE25Lect8.pdf#p20, sources/sciml/aise-slides/AISE25Lect8.pdf#p21, sources/sciml/aise-slides/AISE25Lect8.pdf#p22, sources/sciml/aise-slides/AISE25Lect8.pdf#p24, sources/sciml/aise-slides/AISE25Lect8.pdf#p25, sources/sciml/aise-slides/AISE25Lect8.pdf#p26, sources/sciml/aise-slides/AISE25Lect8.pdf#p27, sources/sciml/aise-slides/AISE25Lect8.pdf#p28, sources/sciml/aise-slides/AISE25Lect8.pdf#p29, sources/sciml/aise-slides/AISE25Lect8.pdf#p30, sources/sciml/aise-slides/AISE25Lect8.pdf#p31, sources/sciml/aise-slides/AISE25Lect8.pdf#p39, arXiv:2405.19101 Sec. 2 Eq. 3, https://github.com/camlab-ethz/AI_Science_Engineering/blob/main/Tutorial%2008%20-%20Vision%20Transformers%20for%20solving%20PDEs.ipynb]
---

## Statement

The move: read self-attention as a **neural-operator layer whose kernel depends on the input values** instead of on positions. FNO/CNO layers are linear kernel operators $\int_D K(x-y)v(y)\,dy$; attention is the nonlinear kernel operator $\int_D K(v(x),v(y))\,v(y)\,dy$. To make it affordable on 2-D/3-D fields, cut the token count (patching, ViT), restrict attention to windows (Swin) and move the windows between layers; add positional information by hand because attention itself is permutation-equivariant.

Self-attention on $K$ tokens $v_k\in\mathbb R^n$ with $Q,K,V\in\mathbb R^{m\times n}$, $W\in\mathbb R^{n\times m}$ (Lecture 8 slide "Attention is all you need", sources/sciml/aise-slides/AISE25Lect8.pdf#p14):
$$u_k=W\sum_{j=1}^K\mathrm{softmax}_j\Big(\frac{\langle Qv_k,Kv_j\rangle}{\sqrt m}\Big)\,Vv_j,\qquad(\mathrm{softmax}(w))_i=\frac{e^{w_i}}{\sum_{\ell}e^{w_\ell}}.$$
Multi-head: sum over $h=1..H$ of the same expression with $Q_h,K_h,V_h,W_h$ (#p15). Let $x_k$ be the points of a grid of spacing $\Delta$ and $v_k=v(x_k)$. Letting $\Delta\to0$ turns the sum over $j$ into an integral over $y$, giving (#p16-p17)
$$\boxed{u(x)=\mathcal A(v)(x)=W\!\int_D\frac{\exp\big(\langle Qv(x),Kv(y)\rangle/\sqrt m\big)}{\int_D\exp\big(\langle Qv(x),Kv(z)\rangle/\sqrt m\big)dz}\,Vv(y)\,dy=\int_DK\big(v(x),v(y)\big)v(y)\,dy.}$$
Read it as: every point $x$ averages the values $Vv(y)$ over the whole domain with weights that depend on how much its own value $v(x)$ "matches" $v(y)$; a nonlinear, global, data-dependent convolution.

Cost (#p24, #p28-p29): $O(mnK^2)$ in the number $K$ of tokens; with $p\times p$ patches of an $H\times W$ image the token count is $N=HW/p^2$ and the cost is $O((HW)^2/p^4)$; with windows of $M$ patches it is $O(HW\,M^2/p^2)$. Windows are shifted from layer to layer so information still crosses window borders.

Note (errata): the slide's continuous normaliser is written $\int_D\exp(\langle Qv(z),Kv(y)\rangle/\sqrt m)\,dz$, which normalises over the query variable with $y$ fixed. The discrete softmax normalises over the key index $j$, so the correct limit is the one boxed above (denominator integrates $Kv(z)$ with $x$ fixed). The text extraction of #p16-p17 shows the slide version. Likewise #p27 writes $\mathrm{MSA}(\mathrm{LN}(v))$ where the patch-embedded $\hat v$ is meant. #p14-p16 label the softmax $\mathrm{softmax}_k$; it normalises over the key index $j$ (as written above). #p22 says "permutation invariance"; the layers are permutation-*equivariant* (permuting inputs permutes outputs).

## Why it works

1. **Discrete to continuous.** For a uniform grid, $\sum_j\Delta\,f(x_j)\to\int_Df(y)\,dy$; the softmax weights $e^{w_{kj}}/\sum_\ell e^{w_{k\ell}}$ multiplied and divided by $\Delta$ become the ratio of integrals above, so the attention layer is the quadrature of a kernel integral operator with kernel $K(v(x),v(y))=\frac{e^{\langle Qv(x),Kv(y)\rangle/\sqrt m}}{\int e^{\langle Qv(x),Kv(z)\rangle/\sqrt m}dz}$ applied to $Vv(y)$ (this limit step is the lecture's, #p16; the quadrature phrasing is taught directly).
2. **Why "nonlinear kernel" matters.** FNO/CNO kernels $K(x-y)$ are fixed functions of position, so the layer is linear in $v$ and translation-invariant; the nonlinearity comes only from the pointwise activations between layers. Attention's kernel depends on $v$ itself, so one layer already is nonlinear in $v$ (#p17).
3. **Pointwise pieces are operators too.** $\mathrm{LN}(v)=\alpha\frac{v-\mu_v}{\hat\sigma_v}+\beta$ applied per point, $(\mathrm{LN}v)(x)=\mathrm{LN}(v(x))$, with $\mu_v,\hat\sigma_v$ taken over the $n$ features (#p19); $\mathrm{MLP}(v)(x)=W\sigma(\bar Wv(x)+B)$ (#p20). The block is $\bar u=\mathrm{MSA}(v)$, $\hat u=\mathrm{LN}(v+\bar u)$, $u'=\mathrm{MLP}(\hat u)$, $u=\mathrm{LN}(u'+\hat u)$ (#p21).
4. **Position must be added.** Permuting tokens permutes the outputs (the sum over $j$ and the pointwise maps do not see indices), so the layer has no notion of where a token is. Fix: $\hat v_k=\bar W_v\sigma(W_vv_k)+\bar W_e\sigma(W_ee_k)$ with $e_k$ the $k$-th unit vector, or fixed sine-cosine encodings (#p22).
5. **Patching as an operator.** Split $D=\cup_{k=1}^ND_k$ into equal non-overlapping patches; $\hat E(v)(x)=\sum_kF\big(\int_{D_k}W(x)v(x)dx\big)\mathbb 1_{D_k}(x)$ with a learnable $F$ and a patch-periodic weight function $W$ (#p26). Tokens are patches, so $K\to N=HW/p^2$ and the quadratic cost drops by $p^4$ (#p28). The ViT block is $\hat v=\hat E(v)+E_{pos}$, $\bar u=\hat v+\mathrm{MSA}(\mathrm{LN}(\hat v))$, $u=\bar u+\mathrm{MLP}(\mathrm{LN}(\bar u))$ (#p27).
6. **Windows.** Attention restricted to a window $D_x^w$ around $x$ costs $O(HW\,M^2/p^2)$ (#p29); shifting the windows across layers lets information reach patches outside a fixed window.

## Variants and scaling up

- **scOT (scalable operator transformer, Herde et al. 2024).** A SwinV2 U-Net: patch embedding, hierarchical stages with patch merging (down) and patch expansion (up), ConvNeXt skip blocks, **time-conditioned layer norm**, and "scaled cosine" similarity plus an MLP on log relative coordinates $(\Delta x,\Delta y)$ as the position bias instead of dot products and fixed encodings (#p30-p31). The lecture states it is a universal approximator of continuous operators (#p31; from paper: arXiv:2405.19101, Sec. 2, Eq. 3, not re-derived here). Its time conditioning is [[time-conditioned-operator-learning]]; its use as a backbone is [[pde-foundation-model-finetuning]].
- **Latent tokens.** The same layer is applied to latent tokens produced by a graph encoder in [[graph-neural-operators]] (GAOT); there the token set, not a grid, is what attention mixes.
- **Resolution caveat.** A ViT with a fixed patch size $p$ changes its token count with the input resolution, so it is not discretisation-invariant in the sense of [[representation-equivalent-operators]]; CNO is built to be (this is a caveat noted from the U17 reading, not a slide claim).

## Recognition

- A neural-operator layer where the mixing weights depend on the field values, or any architecture with $\mathrm{softmax}(QK^T)V$ on a PDE field: attention.
- A cost estimate asked for on an $H\times W$ field: tokens $=HW/p^2$, full attention $(HW)^2/p^4$, windowed $HW\,M^2/p^2$.
- "Why is a transformer on a PDE field not a convolution?" Nonlinear, input-dependent kernel; and no positional information without encodings.
- Telling apart from [[fourier-neural-operator]]: FNO is a *linear*, translation-invariant kernel layer evaluated through the FFT; attention is *nonlinear* in $v$ and position-blind unless encoded.
- Telling apart from [[graph-neural-operators]]: graph layers use a *local* (radius-ball) kernel summed over mesh neighbours; attention is *global* over tokens (made cheaper by patches/windows).

## Applications

- **Operator transformer block** with LN and MLP as pointwise operators (sources/sciml/aise-slides/AISE25Lect8.pdf#p19-p21; no official solution, lecture slides).
- **Positional encoding by learned or sine-cosine embeddings** (#p22).
- **ViT patch embedding as an operator and its cost** $O((HW)^2/p^4)$ (#p26-p28).
- **Swin windows with shifts, $O(HWM^2/p^2)$** (#p29).
- **scOT vs CNO vs FNO scaling**: Poisson (Gaussian sources), Helmholtz, wave and shear-layer plots of median relative $L^1$ error against the number of training samples (#p32-p38; the plots' numbers are figure-only, not extracted); PDEgym, 15 tasks, EG/AG relative to FNO (=1): CNO 4.6 / 2.61, scOT 5.4 / 2.56, with the slide's conclusion "sample complexity remains a problem" (#p39), which motivates [[pde-foundation-model-finetuning]]. EG/AG are defined in that concept (not on the slide).
- **[tutorial] AISE Tutorial 8 (Vision Transformers for PDEs)**: image as a sequence of patches, self-attention, multi-head self-attention, transformer block (tutorial; read by the U18 proposal, not re-checked here; no official solution).
- **Transolver / GAOT processors** reuse the transformer block on latent tokens ([[graph-neural-operators]]; Transolver is a reading only).

## Facets

- statement
- derivation
- recognition
- applications
- attention-softmax-qkv
- multi-head
- continuous-limit-kernel-integral
- nonlinear-vs-linear-kernel
- layernorm-mlp-pointwise
- positional-encoding-permutation
- quadratic-cost
- patching-cost-p4
- windowed-shifted-attention
- cosine-attention-relative-bias
- scot-hierarchical-unet
- patch-size-resolution-caveat

## Miss notes

<!-- lg.py and Claude append short notes here about what went wrong in reviews. -->
