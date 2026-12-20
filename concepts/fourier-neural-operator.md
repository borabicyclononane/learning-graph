---
id: fourier-neural-operator
title: Fourier neural operator (kernel-integral layers parametrised in Fourier space)
areas: [sciml]
prereqs: [fft-dft, eigenfunction-expansion, operator-learning-encode-reconstruct, universal-approximation-rates]
confusable: [representation-equivalent-operators]
shares_idea: [spectral-bias, greens-functions-distributions, eigenfunction-expansion, fft-dft, operator-learning-encode-reconstruct, operator-transformers-attention, graph-neural-operators, multigrid-two-grid]
sources: [https://camlab-ethz.github.io/ai4s-course/fall2025/schedule/AISE25Lect5.pdf#s32, https://camlab-ethz.github.io/ai4s-course/fall2025/schedule/AISE25Lect5.pdf#s33, https://camlab-ethz.github.io/ai4s-course/fall2025/schedule/AISE25Lect5.pdf#s34, https://camlab-ethz.github.io/ai4s-course/fall2025/schedule/AISE25Lect5.pdf#s35, https://camlab-ethz.github.io/ai4s-course/fall2025/schedule/AISE25Lect5.pdf#s36, https://camlab-ethz.github.io/ai4s-course/fall2025/schedule/AISE25Lect5.pdf#s37, https://camlab-ethz.github.io/ai4s-course/fall2025/schedule/AISE25Lect5.pdf#s38, https://camlab-ethz.github.io/ai4s-course/fall2025/schedule/AISE25Lect6.pdf#s10, https://camlab-ethz.github.io/ai4s-course/fall2025/schedule/AISE25Lect6.pdf#s15, https://camlab-ethz.github.io/ai4s-course/fall2025/schedule/AISE25Lect6.pdf#s24, https://camlab-ethz.github.io/ai4s-course/fall2025/schedule/AISE25Lect6.pdf#s25, "https://github.com/camlab-ethz/AI_Science_Engineering/blob/main/Tutorial 05 - Operator Learing - Fourier Neural Operator.ipynb", https://camlab-ethz.github.io/ai4s-course/AISE2025_Project.pdf#P2, arXiv:2010.08895, arXiv:2107.07562, arXiv:2108.08481]
---

## Statement

The move: build each layer of an operator network as **pointwise linear + nonlocal kernel integral + nonlinearity**, and make the nonlocal part a translation-invariant convolution applied **as a learned multiplier on the lowest Fourier modes**: FFT, multiply mode $k$ by a learned matrix $R(k)$ for $|k|\le k_{max}$ (zero the rest), inverse FFT. Lift the input pointwise to $d_v$ channels with $P$ and project back with $Q$. The weights live on Fourier modes, not on grid points, so the same weights run on any uniform grid.

Architecture (from paper: arXiv 2010.08895, eqs. 2-4; lifting $v_0=P(a(x))$, output $u=Q(v_T(x))$):
$$v_{t+1}(x)=\sigma\big(Wv_t(x)+(\mathcal K(a;\phi)v_t)(x)\big),\qquad (\mathcal K(\phi)v_t)(x)=\mathcal F^{-1}\big(R_\phi\cdot(\mathcal Fv_t)\big)(x),$$
$R_\phi\in\mathbb C^{k_{max}\times d_v\times d_v}$ the truncated Fourier modes of a periodic kernel, parametrised directly. Lecture form (L5#s33 "Neural Operators (Contd..)"): $(\mathcal N_\ell v)(x)=\sigma\big(\int_DK_\ell(x,y)v(y)\,dy+B_\ell(x)\big)$, and for $K(x,y)=K(x-y)$ (L5#s36 "FNO Details"):
$$\boxed{\int_DK(x-y)v(y)\,dy=\mathcal F^{-1}\big(\mathcal F(K)\,\mathcal F(v)\big)(x)}$$
with $(\mathcal Fv_j)(k)=\int v_j(x)\Psi_k(x)dx$, $\Psi_k(x)=Ce^{-2\pi i\langle k,x\rangle}$. Universal approximation (L5#s37 "Theory for FNOs"): for $\mu\in\mathrm{Prob}(L^2(D))$ and any measurable $\mathcal G$, for every $\epsilon>0$ there is an FNO $\mathcal N$ with $\hat{\mathcal E}<\epsilon$, $\hat{\mathcal E}^2=\int_X\int_U|\mathcal G(u)(y)-\mathcal N(u)(y)|^2dy\,d\mu(u)$.

Read it as: an FNO layer is a **learned Green's function restricted to constant-coefficient (translation-invariant) form**, applied the way a pseudo-spectral solver applies a differential operator: diagonal in Fourier space, $O(n\log n)$. Nonlinearity and the local path $W$ supply what a convolution cannot (variable coefficients, non-periodic boundaries, high modes).

## Why it works

1. **Kernel integral layer = learned solution operator piece.** A linear PDE's solution is $u=\int G(x,y)f(y)dy$ ([[greens-functions-distributions]]); composing kernel integrals with pointwise nonlinearities gives a nonlinear operator class (L5#s32-33 "Solution II: Learn, then Discretize"). The layer is defined on functions, so its discretisation is a separate choice (L5#s34 "Discrete Realization").
2. **Translation invariance diagonalises.** If $K(x,y)=K(x-y)$ on a periodic domain, the Fourier modes $\Psi_k$ are eigenfunctions of the convolution: $\int K(x-y)\Psi_k(y)dy=\hat K(k)\Psi_k(x)$ ([[eigenfunction-expansion]]). Hence the convolution theorem $\mathcal F(K*v)=\mathcal F(K)\mathcal F(v)$, and the operator is a multiplier: learn $\hat K(k)$ (a $d_v\times d_v$ matrix per mode, mixing channels) instead of $K(x)$.
3. **Truncate.** Keep $|k|\le k_{max}$. This is a low-pass projection in each layer (like a spectral Galerkin truncation); it fixes the parameter count independent of grid size and is the source of resolution transfer.
4. **Discretise with the FFT.** On a uniform grid of $n$ points, $\mathcal F$ becomes the DFT ([[fft-dft]]): cost $O(n\log n)$ for FFT, $O(nk_{max})$ for the truncated multiply, against $O(n^2)$ for a general kernel. The paper is explicit: "a uniform discretization is required" (from paper: arXiv 2010.08895, discussion of the discrete case).
5. **Real signals.** Using `rfft`, only nonnegative modes are stored; Hermitian symmetry $\hat v(-k)=\overline{\hat v(k)}$ makes `irfft` return a real signal (Tut05 `SpectralConv1d`).
6. **What $W$ and $\sigma$ do.** $W$ is pointwise (a $1\times1$ convolution), a "linear bias term" that tracks non-periodic boundaries; high-frequency content cut by truncation is regenerated by the activations and $Q$ (from paper: arXiv 2010.08895, Sec. 5.5).
7. **Universal approximation proof idea** (from paper: arXiv 2107.07562, Thm 2.5, eqs. 2.8, 2.12). For continuous $\mathcal G:H^s(\mathbb T^d)\to H^{s'}(\mathbb T^d)$ and compact $K\subset H^s$: project, $\mathcal G_N(a)=P_N\mathcal G(P_Na)$, and factor $\mathcal G_N=\mathcal F_N^{-1}\circ\hat{\mathcal G}_N\circ\mathcal F_N\circ P_N$. FNO layers can emulate the discrete Fourier transform and its inverse (Lemmas 2.7-2.8), and the finite-dimensional map $\hat{\mathcal G}_N$ on Fourier coefficients is an ordinary function, handled by ordinary neural-network universal approximation ([[universal-approximation-rates]]). Domain $\mathbb T^d=[0,2\pi]^d$, layer $\mathcal L_\ell(v)=\sigma(W_\ell v+b_\ell+\mathcal F^{-1}(P_\ell(k)\cdot\mathcal F(v)))$ (eq. 2.7).
8. **Efficiency where a pseudo-spectral solver is efficient** (KLM Sec. 3). Darcy: a $\Psi$-FNO of size $\lesssim\epsilon^{-d/k}\log\frac1\epsilon$, depth $\lesssim\log\frac1\epsilon$ (Thm 3.5, Rem. 3.6); Navier-Stokes: size $\le C\epsilon^{-(1+d/r)}$ (Thm 3.12, Rem. 3.13). A generic Lipschitz operator needs width $\gtrsim\epsilon^{-D}$ with $D\sim\epsilon^{-d/s}$, super-exponential (Rem. 3.1). So the rates come from emulating a classical solver, not from generic approximation.

## Variants and scaling up

- **The kernel zoo** (from paper: arXiv 2108.08481, Sec. 4; $J$ grid points): GNO (Nyström subsampling + ball truncation, $O(c_sJ^2)$), LNO (low-rank $\kappa(x,y)=\sum_{j=1}^r\varphi^{(j)}(x)\psi^{(j)}(y)$, $O(rJ)$), MGNO (multipole/multilevel $K=K_{1,1}+K_{1,2}K_{2,2}K_{2,1}+\dots$ with V-cycle passes, $O(J)$; cf. [[multigrid-two-grid]]), FNO ($O(J\log J)$, uniform grids only). Graph kernels are developed in [[graph-neural-operators]]; attention is a neural-operator layer whose kernel depends on $v$ (Prop. 6, [[operator-transformers-attention]]).
- **General neural-operator layer** (NO-JMLR eq. 10): $v_{t+1}(x)=\sigma\big(W_tv_t(\Pi_t(x))+\int_{D_t}\kappa^{(t)}(x,y)v_t(y)d\nu_t(y)+b_t(x)\big)$; FNO is the choice $\kappa^{(t)}(x,y)=\kappa^{(t)}(x-y)$ evaluated spectrally.
- **Discretisation invariance** (NO-JMLR Def. 4): a model is discretisation-invariant if there are discrete maps $\hat{\mathcal G}_L$ on refining discretisations $D_L$ whose risk against $\mathcal G$ tends to $0$ as $L\to\infty$ on every compact set. This is a *limit* statement; exact equality across resolutions is a stronger property and fails for FNO because $\sigma$ leaves the band ([[representation-equivalent-operators]]: Fourier layer is a ReNO on bandlimited periodic functions, the activation is not; L6#s24-25).
- **Zero-shot super-resolution** (arXiv 2010.08895, Sec. 5.4): FNO-3D trained on $64\times64\times20$ Navier-Stokes data evaluated at $256\times256\times80$ without retraining. Caveat: the extra resolution adds no information above $k_{max}$; see aliasing above.
- **$\Psi$-FNO** (KLM Def. 2.11, eq. 2.14): FNO acting on grid values with a pseudo-spectral projection $\mathcal I_N$ after each layer, grid $x_j=2\pi j/(2N+1)$; approximates FNO (Thm 2.14) and is itself universal (Thm 2.15). Products of trigonometric polynomials are computed exactly on a finer grid (de-aliasing, Sec. 3.1.1; the text says "$2N$" in one place and "$2N+1$" in another).
- **DeepONet relation.** A $\Psi$-FNO can be emulated by a DeepONet whose trunk approximates a trigonometric basis (KLM Thm 4.2): FNO is a nonlinear-reconstruction refinement of the encode-approximate-reconstruct picture ([[operator-learning-encode-reconstruct]]).
- **Padding for non-periodic data**: pad the domain before the FFT and crop after (the tutorial's commented-out `F.pad`), so the periodic convolution does not wrap boundaries.
- **Spectral bias, explicitly** ([[spectral-bias]]): $k_{max}$ is a hard low-pass in every layer; the network's high modes only come from $\sigma$ and $W$. In autoregressive rollouts, truncation removes the high frequencies that drive instability (U18's PBDL note).
- **Time-dependent use**: all2all lead-time conditioning (U18, [[time-conditioned-operator-learning]]), FNO as processor inside GINO, FNO-DSE for general domains (AISE L9-L10, U18).

## Recognition

- Learn a map between functions on a periodic or box domain sampled on a uniform grid, many input-output pairs available → FNO.
- Want one model to run at several resolutions, or to be evaluated at higher resolution than trained → Fourier-mode weights (with the aliasing caveat).
- Operator is roughly constant-coefficient / smooth solution operator (Darcy, Navier-Stokes at moderate Reynolds) → pseudo-spectral emulation, efficient FNO.
- Unstructured mesh, complex geometry → FFT needs a uniform grid: use GNO / graph or transformer kernels instead.
- Recognising a convolution in disguise: any $\int K(x-y)v(y)dy$ on a periodic domain is diagonal in Fourier space.

## Applications

Pointer key: `L<n>#s<k>` = slide $k$ of https://camlab-ethz.github.io/ai4s-course/fall2025/schedule/AISE25Lect<n>.pdf, title slide $=s1$ in text-extraction order (match by title; checked 2026-12-20). L6#s10-15 repeat L5#s32-37. `Tut05` = GitHub 2024 notebook (commit fd02ac9). No official project solutions.

- **Neural-operator framework** (L5#s32-34): learn then discretise; $\mathcal N_\theta=\mathcal N_L\circ\dots\circ\mathcal N_1$ with kernel-integral layers; discrete realisation.
- **Convolution theorem and FNO details** (L5#s35-36 "Fourier Neural Operators", "FNO Details").
- **Universal approximation** for measurable $\mathcal G$ in $L^2(\mu)$ (L5#s37; KLM Thm 2.5 for continuous $\mathcal G$ on compacts in Sobolev spaces).
- **Benchmarks** (arXiv 2010.08895, Tables 1, 3, 4): Burgers $s=256$: 0.0149; Darcy $s=85$: 0.0108; Navier-Stokes $\nu=10^{-3}$: FNO-3D 0.0086, FNO-2D 0.0128 vs U-Net 0.0245. Settings: 4 Fourier layers, ReLU, Adam lr $10^{-3}$ halved every 100 epochs, 500 epochs; $k_{max}=16$, $d_v=64$ in 1-D, $k_{max}=12$, $d_v=32$ in 2-D.
- **Surrogate MCMC** (arXiv 2010.08895, Sec. 5.5): 30,000 forward evaluations, 0.005 s (FNO) vs 2.2 s (solver) each; about 2.5 min vs over 18 h, plus 12 h offline data generation and training. Many-query amortisation, cf. [[bayesian-inversion-laplace]].
- **[tutorial]** Tut05 (cells 10-21): `SpectralConv1d` = `rfft`, multiply the first `modes1` modes by complex weights (`torch.einsum("bix,iox->box")`), `irfft`; `FNO1d`: lift $(u_0(x),x)\to64$ channels (grid as an input channel), three Fourier layers $\tanh(\mathcal Kv+Wv)$ with $W$ a $1\times1$ `Conv1d`, project $64\to32\to1$; Allen-Cahn data $u(\cdot,0)\mapsto u(\cdot,1)$, modes 16, width 64, 100 training samples, Adam lr $10^{-3}$ with StepLR (step 50, $\gamma=0.5$), relative $L^2$ test error in %.
- **[project]** AISE Project 2 (AISE2025_Project.pdf): FNO for $u_0\mapsto u(t=1)$ of an unknown 1-D system (1024 trajectories at 128 points); test at $s\in\{32,64,96,128\}$ (resolution transfer); all2all training with time as input and time-conditional normalisation; zero-shot and fine-tuning on 32 out-of-distribution trajectories.
- **CNO comparison** (L7#s18, s22, s24): FNO 3.93% vs CNO 3.01% on Navier-Stokes in distribution, 13.45% vs 7.06% out of distribution; Poisson 4.78% vs 0.23%; transport OOD 13.83% vs 0.47% (see [[representation-equivalent-operators]]).

Note (errata): the L5/L6 slides write the layer as $\sigma(\int Kv+B)$ with no $W$, $P$, $Q$; the full form is from Li et al. and KLM. NO-JMLR's eq. 8 has the $a$-dependent kernel $\kappa(x,y,a(x),a(y))$, eq. 10 does not. Tut05: the `FNO1d` docstring says 4 Fourier layers but the code has 3; `self.padding` and the `F.pad` lines are commented out despite the "non-periodic" comment; $R$ is initialised with `torch.rand(..., dtype=torch.cfloat)` (uniform real and imaginary parts).

## Facets

- statement
- derivation
- recognition
- applications
- lift-project
- fourier-layer-three-steps
- convolution-theorem
- fourier-modes-diagonalise-convolution
- mode-truncation-kmax
- W-local-path
- hermitian-symmetry-real-output
- nlogn-uniform-grid-only
- padding-for-nonperiodic
- grid-as-input-channel
- kernel-parametrisation-zoo
- general-neural-operator-layer
- ua-proof-sketch
- emulate-pseudospectral-rates
- generic-lipschitz-curse
- psi-fno-dealiasing
- zero-shot-superresolution
- discretisation-invariance-definition
- aliasing-caveat
- spectral-bias-kmax

## Miss notes

<!-- lg.py and Claude append short notes here about what went wrong in reviews. -->
