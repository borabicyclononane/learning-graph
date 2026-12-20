---
id: operator-learning-encode-reconstruct
title: Operator learning by encode-approximate-reconstruct (DeepONet)
areas: [sciml]
prereqs: [universal-approximation-rates, svd-low-rank-approximation, empirical-average-estimators]
confusable: [pinn-residual-training, fourier-neural-operator]
shares_idea: [eigenfunction-expansion, fourier-neural-operator, representation-equivalent-operators, bayesian-inversion-laplace, svd-low-rank-approximation]
sources: [sources/sciml/aise-slides/AISE25Lect5.pdf#p17, sources/sciml/aise-slides/AISE25Lect5.pdf#p18, sources/sciml/aise-slides/AISE25Lect5.pdf#p19, sources/sciml/aise-slides/AISE25Lect5.pdf#p22, sources/sciml/aise-slides/AISE25Lect5.pdf#p23, sources/sciml/aise-slides/AISE25Lect5.pdf#p24, sources/sciml/aise-slides/AISE25Lect5.pdf#p26, sources/sciml/aise-slides/AISE25Lect5.pdf#p27, sources/sciml/aise-slides/AISE25Lect5.pdf#p28, sources/sciml/aise-slides/AISE25Lect5.pdf#p29, sources/sciml/aise-slides/AISE25Lect5.pdf#p31, sources/sciml/aise-slides/AISE25Lect5.pdf#p32, sources/sciml/aise-slides/AISE25Lect1.pdf#p35, sources/sciml/aise-slides/AISE25Lect1.pdf#p36, sources/sciml/aise-slides/AISE25Lect1.pdf#p38, sources/sciml/aise-slides/AISE25Lect1.pdf#p39, sources/sciml/aise-slides/AISE25Lect7.pdf#p18, sources/sciml/aise-slides/AISE25Lect7.pdf#p20, sources/sciml/aise-slides/AISE25Lect7.pdf#p22, sources/sciml/aise-slides/AISE25Lect7.pdf#p24, arXiv:1910.03193, arXiv:2102.09618]
---

## Statement

The move: to learn a solution operator $\mathcal G:X\to Y$ (both infinite-dimensional) from samples, **reduce it to finite-dimensional regression**: encode the input function into $\mathbb R^m$, learn an ordinary network $\mathbb R^m\to\mathbb R^p$, and reconstruct the output function as a combination of $p$ learned functions. Then analyse the error as three separate pieces, one per stage.

The task (L5 "Operator Learning", p19). $\mathcal G:X\to Y$ with $\dim X,\dim Y=\infty$; a data distribution $\mu\in\mathrm{Prob}(X)$; i.i.d. pairs $(a_i,\mathcal G(a_i))$ with $a_i\sim\mu$; "find an approximation to $\mathcal G_\#\mu$". Examples: Darcy $-\mathrm{div}(a\nabla u)=f$, $\mathcal G:a\mapsto u$ (p17); compressible Euler, $\mathcal G:a\mapsto u(T)$ from the initial condition $a$ (p18).

The lecture's first answer, "discretise, then learn" (p26): $\mathcal E:X\to X_\Delta\sim\mathbb R^N$ (grid values), an MLP $\mathcal L^*:\mathbb R^N\to\mathbb R^N$, interpolation $\mathcal R:\mathbb R^N\to X$, so $\mathcal G^*=\mathcal R\circ\mathcal L^*\circ\mathcal E$.

The refined three-stage form, with sensor encoding and a learned output basis (from paper: arXiv 2102.09618, eqs. 2.7-2.11):
$$\mathcal N=\mathcal R\circ\mathcal A\circ\mathcal E,\quad \mathcal E(u)=(u(x_1),\dots,u(x_m)),\quad \mathcal A:\mathbb R^m\to\mathbb R^p\ \text{a network},\quad \mathcal R(\alpha)(y)=\tau_0(y)+\sum_{k=1}^p\alpha_k\tau_k(y).$$
DeepONet is exactly this (from paper: arXiv 1910.03193, eq. 2): $\mathcal G(u)(y)\approx\sum_{k=1}^pb_k(u)\,t_k(y)+b_0$, with the **branch** net producing $b_k$ from the sensor values $u(x_j)$ and the **trunk** net producing $t_k(y)$ from the output location $y$. The risk is $\hat{\mathcal E}=\big(\int_X\int_U|\mathcal G(u)(y)-\mathcal N(u)(y)|^2dy\,d\mu(u)\big)^{1/2}$ (LMK eq. 2.11).

$$\boxed{\hat{\mathcal E}\ \le\ \mathrm{Lip}_\alpha(\mathcal G)\,\mathrm{Lip}(\mathcal R\circ\mathcal P)\,\hat{\mathcal E}_E^{\,\alpha}\;+\;\mathrm{Lip}(\mathcal R)\,\hat{\mathcal E}_A\;+\;\hat{\mathcal E}_R,\qquad \Big(\sum_{k>p}\lambda_k\Big)^{1/2}\le\hat{\mathcal E}_R}$$
(from paper: arXiv 2102.09618, Thm 3.3 and Thm 3.6.) Here $\hat{\mathcal E}_E,\hat{\mathcal E}_A,\hat{\mathcal E}_R$ are the encoding, approximation and reconstruction errors, $\mathrm{Lip}_\alpha(F)=\sup\|F(u)-F(u')\|/\|u-u'\|^\alpha$, and $\lambda_k$ are the eigenvalues of the covariance operator $\Gamma_{\mathcal G_\#\mu}$ of the output law. The square root covers the whole tail sum, not each eigenvalue.

Read it as: a three-stage pipeline, and each stage's error is passed on, multiplied by the Lipschitz constants of the stages after it. The last inequality is a **floor**: any reconstruction that is linear in $p$ fixed functions is a $p$-dimensional linear subspace of $Y$, and the best such subspace (PCA / Karhunen-Loeve of the output law) still leaves the tail $\sum_{k>p}\lambda_k$. No amount of training beats it.

## Why it works

1. **Why finite dimensions are enough (taught directly).** A function in a reasonable class is determined to accuracy $\epsilon$ by finitely many numbers (samples at enough sensors, or coefficients in a basis). Encoding to $\mathbb R^m$ is therefore a controlled approximation, and its error $\hat{\mathcal E}_E$ is a property of the *input* law $\mu$ only. Likewise the output is, for a law $\mathcal G_\#\mu$ with decaying covariance spectrum, close to a $p$-dimensional subspace.
2. **Chen-Chen universality gives the architecture (from paper: arXiv 1910.03193, Thm 1, stated there for a nonpolynomial continuous activation).** A continuous operator on a compact set of functions can be approximated by $\sum_{k=1}^{p}\big[\text{network in the sensor values }u(x_j)\big]_k\cdot\sigma(w_k\cdot y+\zeta_k)$: one factor depends on $u$, the other only on $y$. Making both factors deep nets is the branch/trunk design. The sensors $x_j$ must be the same for every input function but need not lie on a lattice; the output locations $y$ are free. *Stacked* DeepONet uses $p$ separate branch nets; *unstacked* uses one branch net with $p$ outputs, which the paper reports as best and cheaper.
3. **The three-way split (taught directly as a reading of the theorem; the proof of Thm 3.3 was not read).** Write the true output $\mathcal G(u)$ and the model output $\mathcal R(\mathcal A(\mathcal E(u)))$ and pass through intermediate objects by the triangle inequality. Each gap is one stage failing to be exact: the encoder loses information about $u$ (and $\mathcal G$ is only $\alpha$-Hoelder, hence the power $\alpha$ on $\hat{\mathcal E}_E$), the network $\mathcal A$ misses the true finite-dimensional map by $\hat{\mathcal E}_A$, and the linear span of $\tau_1..\tau_p$ misses $\mathcal G(u)$ by $\hat{\mathcal E}_R$. An error made early is amplified by the downstream Lipschitz constants; one made last is not.
4. **The floor is PCA (Eckart-Young in function space, taught directly).** For a mean-zero $L^2$-valued random variable $v=\mathcal G(u)$ with covariance eigenpairs $(\lambda_k,\phi_k)$, the best $p$-dim subspace under mean-square error is $\mathrm{span}\{\phi_1..\phi_p\}$ and the residual is $\mathbb E\|v-P_pv\|^2=\sum_{k>p}\lambda_k$. Any reconstruction $\sum_k\alpha_k\tau_k$ lies in some $p$-dim subspace, hence $\hat{\mathcal E}_R\ge(\sum_{k>p}\lambda_k)^{1/2}$ (Thm 3.6).

**Worked example (the floor, taught directly).** Suppose the output law has $\lambda_k=k^{-2}$ (slow decay, as for transport with moving fronts); total variance $\sum_k\lambda_k=\pi^2/6=1.645$. Then $\sum_{k>p}k^{-2}=1.645-\sum_{k\le p}k^{-2}$: for $p=3$ it is $1.645-1.361=0.284$, floor $0.53$; for $p=10$ it is $1.645-1.550=0.095$, floor $0.31$. So ten trunk functions still leave a root-mean-square error of $0.31$ against a total RMS size of $\sqrt{1.645}=1.28$, about 24 percent. With $\lambda_k=e^{-k}$ instead, the tail is $e^{-p}/(e-1)$ and $p=10$ gives floor $\approx5\cdot10^{-3}$. The rate of spectral decay of the *output law* decides whether a linear reconstruction can work at all.

## Variants and scaling up

- **Parametric surrogate instead of operator learning** (L5 p22-24). Restrict $\mu$ to a finite-dimensional family $y\in\mathbb R^{d_y}$ (e.g. Hicks-Henne airfoil parameters) and regress observables or fields directly: very efficient (128 samples, lift 0.78 percent and drag 1.87 percent error, evaluation $10^{-5}$ s against 2400 s per solve, p23), but the parametrisation is non-unique ($x^2$ can be re-expressed through many $(y_1,y_2)$ maps, p24) and does not generalise beyond the chosen family.
- **Discretise-then-learn with an MLP** (p26-28): a $64^2$ grid has $N=4096$ so one hidden layer already has $O(10^8)$ weights; no spatial structure; cannot be evaluated at another resolution. **With a CNN** (p29-31): small, respects locality, runs on any grid, but the discrete kernel $K_c[m]=\sum_{i=-s}^sk_ic[m-i]$ means something different at each resolution; see [[representation-equivalent-operators]].
- **Learn-then-discretise** (p32): replace the finite network by layers $\mathcal N_\ell:X\to X$ with kernel integrals; this is the neural-operator family ([[fourier-neural-operator]]). DeepONet sits between: it is a neural operator whose first layer is pointwise and whose integrals are discretised at fixed sensors, hence not discretisation-invariant (from paper: arXiv 2108.08481, Prop. 5, as recorded in the unit proposal; not re-read).
- **Curse of dimensionality for operators** (from paper: arXiv 2102.09618, Rem. 3.4, Def. 3.5; LMK's term, later called the "curse of parametric complexity" by Lanthaler-Stuart): for generic Lipschitz operators a ReLU approximator needs size $\gtrsim\epsilon^{-m(\epsilon)/2}$ with $m(\epsilon)\to\infty$, faster than any algebraic rate; the paper then shows specific PDE operators escape it. Same phenomenon as in [[universal-approximation-rates]], one level up.
- **Encoder error** (from paper: arXiv 2102.09618): for random i.i.d. sensors it is controlled by the covariance tail beyond $\sim M/(C\log M)$ modes (Thm 3.9); for a smooth Gaussian input law with a pseudo-spectral encoder it decays super-exponentially in the sensor count (Lemma 3.25, $\lambda_k=\sqrt{2\pi}\ell e^{-(\ell k)^2/2}$).

## Recognition

- "Learn the map from an input function (coefficient, initial condition, forcing) to the solution function, from data" with many queries expected: amortised surrogate.
- A fixed set of measurement locations for the input and arbitrary query points for the output: DeepONet shape.
- A question about *why a surrogate plateaus*: estimate the output-covariance spectrum; a slow decay forces large $p$ for any linear reconstruction (the standard explanation for DeepONet losing to U-Net/CNO on transport and multiscale problems).
- Telling-apart: a PINN solves *one* PDE instance with no data ([[pinn-residual-training]]); operator learning is supervised over a *distribution* of instances. Training a network on solver outputs is not "physics-informed" in the PINN sense.

## Applications

- **Many-query motivation** [lecture]: UQ by Monte Carlo needs ensembles of solves (94 GPU hours for one sample, 96256 node hours for the ensemble, L1 p35); PDE-constrained shape optimisation (p36); inversion with $O(10^3)$ evaluations, 8.5 h, 11.2 percent error (p38); Bayesian inversion needing $O(10^4)$ forward solves at 2 min each, 330 h (p39; [[bayesian-inversion-laplace]]). An operator surrogate pays its training cost once.
- **Benchmarks** (L7 p18, p20, p22, p24): Navier-Stokes DeepONet 11.64 percent against FNO 3.93 and CNO 3.01 (in distribution); out of distribution 15.05, 13.45 and 7.06. Poisson $-\Delta u=f$: 12.92 percent against 4.78 and 0.23. Transport out of distribution: DeepONet 157.22 percent, FNO 13.83, CNO 0.47.
- **Parametric airfoil surrogate** (L5 p23) as the finite-dimensional baseline.
- FNO as surrogate inside function-space MCMC, 2.5 min against 18 h plus 12 h offline (from paper: arXiv 2010.08895, Sec. 5.5, as recorded in the unit proposal; not re-read).
- DeepONet's own experiments (antiderivative, pendulum, diffusion-reaction; Lu et al. Sec. 4) were not read beyond the architecture.
- [assignment] none in the local AISE files for this concept.

Note (errata): the L1 slide footers read "AISE2024" (the deck reuses last year's slides). The lecture writes the MLP-stage loss as the discrete sum $J(\theta)=\sum_i|\mathcal L(z_i)-\mathcal L^*_\theta(z_i)|^p$ (L5 p27). DeepONet does not appear in L1-L6 except as benchmark numbers in L7; its architecture and the error theory come from the papers.

## Facets

- statement
- derivation
- recognition
- applications
- operator-learning-task
- parametric-surrogate-vs-operator
- nonunique-parametrisation
- discretise-then-learn-vs-learn-then-discretise
- encoder-approximator-reconstructor
- branch-trunk-chen-chen
- stacked-vs-unstacked
- three-part-error-split
- pca-reconstruction-floor
- curse-of-parametric-complexity
- many-query-amortisation
- deeponet-not-discretisation-invariant

## Miss notes

<!-- lg.py and Claude append short notes here about what went wrong in reviews. -->
