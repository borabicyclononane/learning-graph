---
id: representation-equivalent-operators
title: Continuous-discrete equivalence and ReNOs (aliasing in operator learning; CNO)
areas: [sciml]
prereqs: [fourier-neural-operator, fft-dft, trapezoid-aliasing-chebyshev]
confusable: [fourier-neural-operator]
shares_idea: [adjoint-method, fft-dft, operator-learning-encode-reconstruct, trapezoid-aliasing-chebyshev]
sources: [sources/sciml/aise-slides/AISE25Lect5.pdf#p40, sources/sciml/aise-slides/AISE25Lect6.pdf#p20, sources/sciml/aise-slides/AISE25Lect6.pdf#p21, sources/sciml/aise-slides/AISE25Lect6.pdf#p22, sources/sciml/aise-slides/AISE25Lect6.pdf#p23, sources/sciml/aise-slides/AISE25Lect6.pdf#p24, sources/sciml/aise-slides/AISE25Lect6.pdf#p25, sources/sciml/aise-slides/AISE25Lect6.pdf#p26, sources/sciml/aise-slides/AISE25Lect7.pdf#p2, sources/sciml/aise-slides/AISE25Lect7.pdf#p3, sources/sciml/aise-slides/AISE25Lect7.pdf#p4, sources/sciml/aise-slides/AISE25Lect7.pdf#p5, sources/sciml/aise-slides/AISE25Lect7.pdf#p6, sources/sciml/aise-slides/AISE25Lect7.pdf#p7, sources/sciml/aise-slides/AISE25Lect7.pdf#p8, sources/sciml/aise-slides/AISE25Lect7.pdf#p11, sources/sciml/aise-slides/AISE25Lect7.pdf#p12, sources/sciml/aise-slides/AISE25Lect7.pdf#p14, sources/sciml/aise-slides/AISE25Lect7.pdf#p15, sources/sciml/aise-slides/AISE25Lect7.pdf#p16, sources/sciml/aise-slides/AISE25Lect7.pdf#p17, sources/sciml/aise-slides/AISE25Lect7.pdf#p18, sources/sciml/aise-slides/AISE25Lect7.pdf#p20, sources/sciml/aise-slides/AISE25Lect7.pdf#p22, sources/sciml/aise-slides/AISE25Lect7.pdf#p24, arXiv:2305.19913]
---

## Statement

The move: an operator network that is run on grids is only really an operator between *functions* if its discrete implementation means the same thing at every resolution. Make that precise by fixing a **continuous-discrete equivalence (CDE)**: a pair "sample, reconstruct" under which a function and its samples carry the same information. Then demand that each layer **commute** with the pair. The failure to commute is the **aliasing error**; zero aliasing error means a **representation-equivalent neural operator (ReNO)**.

Lecture form (L6 p20 = L7 p3 "ReNO"; p22 for the concrete case). Let $\mathcal E$ sample (encode) and $\mathcal R$ reconstruct, $\mathcal G:\mathcal X\to\mathcal Y$ a continuous operator and $G$ its discrete counterpart ($G=\mathcal E\circ\mathcal G\circ\mathcal R$ in the lecture's diagram). The aliasing error is $\varepsilon(\mathcal G,G)=\mathcal G-\mathcal R\circ G\circ\mathcal E$; **ReNO means $\varepsilon(\mathcal G,G)\equiv0$**, checked layer by layer for $\mathcal G=\mathcal G_L\circ\dots\circ\mathcal G_1$ via $\mathcal G_\ell-\mathcal R\circ G_\ell\circ\mathcal E$.

$$\boxed{\varepsilon\equiv0\ \text{and}\ \varepsilon'\equiv0\ \Longrightarrow\ G'=\mathcal E'\circ\mathcal R\circ G\circ\mathcal E\circ\mathcal R'}\qquad(\text{L7 p4, change of representation})$$

so the operator on grid $'$ is determined by the operator on grid $1$; aliasing means the two grids disagree. The concrete case (L7 p5): inputs and outputs bandlimited, $\mathrm{supp}\,\hat u\subset[-\Omega,\Omega]$; encoding is point evaluation $\mathcal E(u)=\{u(x_j)\}_{j=1}^n$; reconstruction is the sinc basis $\mathcal R(v)(x)=\sum_{j=1}^nv_j\,\mathrm{sinc}(x-x_j)$; Nyquist-Shannon makes $\mathcal E$ a bijection onto grid values once the grid is dense enough.

Paper version (from paper: arXiv 2305.19913, Secs. 2-3): functions are represented through a frame with synthesis operator $T(\{c_i\})=\sum_ic_if_i$, analysis operator $T^*f=\{\langle f,f_i\rangle\}$, frame operator $S=TT^*$ and pseudo-inverse $T^\dagger f=\{\langle f,S^{-1}f_i\rangle\}$; reconstruction $f=TT^\dagger f$ holds iff $f$ lies in the closed span $\mathcal V$ of the frame. For an operator $U$ with discrete counterpart $u$ and frames $\Psi$ (input), $\Phi$ (output):
$$\varepsilon(U,u,\Psi,\Phi)=U-T_\Phi\circ u\circ T_\Psi^\dagger\ \ (\text{Def. 3.1}),\qquad \text{ReNO}\iff\varepsilon\equiv0\ \text{for all admissible }(\Psi,\Phi)\ \ (\text{Def. 3.4, eq. 3.1}),$$
$$u(\Psi',\Phi')=T_{\Phi'}^\dagger\circ T_\Phi\circ u(\Psi,\Phi)\circ T_\Psi^\dagger\circ T_{\Psi'}\ \ (\text{eq. 3.3}),$$
and a composition of ReNO layers is a ReNO (Prop. 3.7). The lecture's $\mathcal R,\mathcal E$ are the paper's $T$ and $T^\dagger$.

Read it as: **resolution independence is a commuting-diagram property, not a feature of the architecture**. A layer is trustworthy across grids exactly when "apply it to the function, then sample" equals "sample, then apply its discrete version". Any layer or nonlinearity that creates content outside the representable band breaks the diagram.

## Why it works

1. **Why sampling can be lossless (taught directly; classical).** If $\mathrm{supp}\,\hat u\subset[-\Omega,\Omega]$ then $u$ is recovered from samples at spacing $\Delta x\le\pi/\Omega$ (angular convention) by sinc interpolation. On that class, $\mathcal R\circ\mathcal E=\mathrm{id}$, so function and samples are equivalent: that is the CDE.
2. **Why ReNO composes (taught directly; paper Prop. 3.7).** If every layer satisfies $\mathcal G_\ell=\mathcal R_\ell\circ G_\ell\circ\mathcal E_{\ell-1}$ with the same grids chained (output grid of $\ell$ equals input grid of $\ell+1$), substituting layer by layer gives $\mathcal G=\mathcal R\circ G\circ\mathcal E$. So a network is checked one layer at a time.
3. **Where aliasing comes from: a layer must map the band to itself.** After a map $U$ with $U(f)\notin\mathcal B_\Omega$, sampling at the old grid cannot represent the output: frequencies above Nyquist fold back onto low frequencies. Sampling at spacing $h$ identifies angular frequencies $\omega$ and $\omega+2\pi k/h$, so a component at $2\omega$ lands on $0$ exactly when $h=\pi/\omega$.
4. **Why change-of-grid is a formula.** Starting from $G=\mathcal E\circ\mathcal G\circ\mathcal R$ and $G'=\mathcal E'\circ\mathcal G\circ\mathcal R'$, insert $\mathcal G=\mathcal R\circ G\circ\mathcal E$ (valid on the band when $\varepsilon\equiv0$): $G'=\mathcal E'\circ\mathcal R\circ G\circ\mathcal E\circ\mathcal R'$. If $\varepsilon\ne0$ the substitution is false and $G'$ is not determined by $G$: "aliasing $\Rightarrow$ discrepancies between resolutions" (p4).

**Worked example 1: a nonlinearity aliases (taught directly; paper Ex. 3.2 uses $U(f)=|f|^2$).** Take $f(x)=\cos(\omega x)\in\mathcal B_\omega$ and $U(f)=f^2=\tfrac12+\tfrac12\cos(2\omega x)$, whose band is $2\omega$. Sample at the coarsest legal spacing $h=\pi/\omega$: $f(jh)=(-1)^j$, so $f^2$ samples to $1$ for every $j$, and sinc reconstruction gives the constant $1$. The true $f^2$ at $x=\pi/(2\omega)$ is $\tfrac12+\tfrac12\cos\pi=0$. The error at that point is $1$: the $2\omega$ component has aliased to frequency $0$ because $2\omega$ is exactly the sampling frequency. Evaluating the product on a grid at least twice as fine and band-limiting afterwards removes it (paper Ex. 3.2: doubling the output grid).

**Worked example 2: a CNN is resolution dependent (taught directly; paper eq. 4.1 states $T_\Psi\circ k(c)\circ T_\Psi^\dagger\ne T_{\Psi'}\circ k(d)\circ T_{\Psi'}^\dagger$).** Use the stencil $k=(-1,0,1)$ on samples of a smooth $f$. On a grid of spacing $h$ it computes $f(x+h)-f(x-h)\approx2hf'(x)$. On a grid of spacing $h/2$ (finer samples of the same function) the same stencil computes $f(x+h/2)-f(x-h/2)\approx hf'(x)$. Same weights, same function, outputs differ by a factor $2$: the fixed discrete kernel has no resolution-independent meaning (L5 p29, L6 p23: $\mathcal G'\ne\mathcal E'\circ\mathcal R\circ\mathcal G\circ\mathcal E\circ\mathcal R'$).

## Variants and scaling up

- **Which standard layers are ReNO** (L6 p23-25, L7 p6-8). CNN: not a ReNO. Fourier-space convolution $\mathcal K$ (the FNO linear part): a ReNO on periodic bandlimited functions $\mathcal P_K$ (slide statement; the formula is on an image-only slide). The pointwise activation $\sigma$: breaks the band, since $\sigma(f)\notin\mathcal P_K$; the slide plots the spectra of $f$, $\mathrm{relu}(f)$ and $\mathrm{gelu}(f)$ against the Nyquist frequency, and they carry energy past it. Hence **FNO is not necessarily a ReNO** (see [[fourier-neural-operator]]).
- **CNO, the constructive answer** (L7 p11-16, "Convolutions Strike Back"). Work with operators between bandlimited functions $B_w$. Building blocks: lifting $P$, projection $Q$, continuous convolution on bandlimited functions with a discrete kernel (a ReNO, p12), and an **activation layer**
$$\Sigma_{w,\bar w}=\mathcal D_{\bar w,w}\circ\sigma\circ\mathcal U_{w,\bar w},\qquad \mathcal D_{\bar w,w}f(x)=\Big(\tfrac{\bar w}{w}\Big)^d\!\int_D\mathrm{sinc}\big(2\bar w(x-y)\big)f(y)\,dy,\qquad \mathcal U_{w,\bar w}f=f\ (w<\bar w)$$
(p14; sinc cutoff: see the errata note, the paper's filter is $\mathrm{sinc}(2w\,\cdot)$): upsample to a larger band $\bar w$, apply $\sigma$ pointwise there, then low-pass and downsample back to $w$. It is a ReNO when $\bar w\gg w$, so that $\sigma(f)$ has negligible energy outside $B_{\bar w}$ (p14; the exact approximation statement is in the paper's appendix, not read). Assembled as a modified operator U-Net for multiscale processing (p15). **CNO is a ReNO by construction, with a universal approximation theorem for continuous operators $H^r\to H^s$** (p16, via $\mathcal G\approx\mathcal G^*:B_w\to B_{w'}$).
- **Equivalence versus invariance.** The neural-operator paper's *discretisation invariance* is a limit statement along refinements (from paper: arXiv 2108.08481, Def. 4, as recorded in the unit proposal; not re-read); ReNO asks for exact consistency on the band for every admissible grid pair. ReNO is the stricter and checkable notion.
- **Approximate version and training fix** (from the unit proposal's reading of arXiv 2305.19913, App. C, not re-read): penalise the aliasing on randomly drawn resolutions during training; the paper also reports that representation-equivalence error tracks translation-equivariance error (Sec. 5.2, Table 1, read: "a nearly perfect positive linear association").
- **Bridge to optimal control** ([[adjoint-method]]): discretise-then-optimise versus optimise-then-discretise is the same commuting-diagram question as discretise-then-learn versus learn-then-discretise.

## Recognition

- "Does the trained model transfer to a different resolution?" or "why does the error change when I refine the grid?": test the layer-by-layer commutation; the guilty layer is almost always a pointwise nonlinearity or a fixed-stencil convolution.
- Any nonlinear pointwise map on band-limited data: it widens the spectrum (a degree-$m$ polynomial multiplies the band by $m$), so aliasing unless one over-samples first.
- Telling-apart from FNO: FNO's *weights* are resolution free (they live on modes), but its *function* is not, because $\sigma$ and $W$ regenerate high frequencies. The spectral-bias picture applies in reverse here: $k_{max}$ truncation is an explicit low-pass, but the nonlinearity creates modes above it (link: [[fft-dft]], [[trapezoid-aliasing-chebyshev]]).

## Applications

- **Synthetic "random assignment" test** (L5 p38, L6 p26, L7 p9, p17): the operator reassigns input values to random target positions (hand-drawn arrows between inputs and targets, noise images as input and target; no formula on the slide). The error plot has a "No Equivalence" zone at low resolution and a "Representation Equivalence" zone beyond a dashed line: CNN and FNO curves stay well above zero, CNO and SNO sit near zero in the equivalence zone.
- **Navier-Stokes** (L7 p18, p20): CNO 3.01 percent against FNO 3.93 in distribution; out of distribution 7.06 against 13.45. **Poisson** (p22): 0.23 against 4.78 in distribution, 0.27 against 8.89 out. **Transport** (p24): out of distribution 0.47 against 13.83.
- **CNN reaches shear-flow NS** (L5 p31) but is "consistent with Zhu, Zabaras 2019"; the desiderata given: inputs and outputs are functions, learn the operator and not just a discrete representation.
- **Why CDE is needed at all** (L5 p40): operators map functions to functions, but a computer only handles discrete data; "multiple discrete representations" of the same function must agree.
- DeepONet and SNO in the ReNO framework (random sensors alias, SNO consistent only if eq. 3.3 is enforced) are recorded in the unit proposal from arXiv 2305.19913 App. B; not re-read.
- [assignment] The AISE project's FNO-versus-CNO tasks are recorded in the unit proposal; no local project file.

Note (errata): L6 and L7 repeat the same ReNO slides (L6 p20-27 = L7 p3-10). The statement that the Fourier layer is a ReNO on $\mathcal P_K$ is on an image-only slide (L6 p24, L7 p7). L7 p14 writes the downsampling filter as $\mathrm{sinc}(2\bar w(x-y))$; a low-pass onto the target band $B_w$ needs cutoff $w$, and the CNO paper (arXiv 2302.01178, read in review) filters with $h_w$, i.e. $\mathrm{sinc}(2w\,\cdot)$. With cutoff $\bar w$ the filter would keep everything $\sigma$ created between $w$ and $\bar w$. Read the slide's $\bar w$ inside the sinc as $w$ (the normalising factor is as on the slide; not checked). The lecture writes aliasing with the sampler $\mathcal E$ where the paper writes the pseudo-inverse $T_\Psi^\dagger$, and defines the discrete operator as $G=\mathcal E\circ\mathcal G\circ\mathcal R$.

## Facets

- statement
- derivation
- recognition
- applications
- frame-analysis-synthesis
- cde-bandlimited
- sinc-reconstruction-shannon
- aliasing-error-definition
- renos-compose
- change-of-representation-formula
- cnn-not-reno
- fourier-layer-is-reno
- nonlinearity-breaks-band
- cno-upsample-activate-downsample
- cno-is-the-constructive-reno
- limit-invariance-vs-exact-equivalence
- discretise-then-learn-equals-learn-then-discretise

## Miss notes

<!-- lg.py and Claude append short notes here about what went wrong in reviews. -->
