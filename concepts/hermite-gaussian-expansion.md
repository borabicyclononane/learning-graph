---
id: hermite-gaussian-expansion
title: Hermite expansions: Gaussian correlations become power series
areas: [18.S995, math-foundations]
prereqs: []
confusable: []
shares_idea: [eigenfunction-expansion, gaussian-quadrature-orthogonal-polynomials, integration-by-parts-trick, spectral-contraction, spectral-bias, ntk-linearization]
sources: [sources/18.S995/feature-learning.pdf#p5, sources/18.S995/feature-learning.pdf#p6, sources/18.S995/feature-learning.pdf#p7, sources/18.S995/feature-learning.pdf#p10, sources/18.S995/feature-learning.pdf#p15, sources/18.S995/feature-learning.pdf#p22, sources/18.S995/feature-learning.pdf#p23, sources/18.S995/lecture-02-standard-param.pdf#p7]
---

## Statement

The move: to compute $\mathbb E_x[\varphi(w\cdot x)\tau(v\cdot x)]$ for Gaussian $x$ (kernels, population losses, correlations with a hidden direction), **expand both one-dimensional functions in the orthonormal Hermite basis of $L^2(\mathcal N(0,1))$**. Correlated Gaussians act diagonally on that basis, so the expectation is a power series in the overlap $\rho=w\cdot v$.

Feature-learning notes: $\langle f,g\rangle=\mathbb E[f(z)g(z)]$, $z\sim\mathcal N(0,1)$. Def. 1: $h_k$ = Gram-Schmidt of $1,z,z^2,\dots$: $h_0=1$, $h_1=z$, $h_2=\frac{z^2-1}{\sqrt2}$, $h_3=\frac{z^3-3z}{\sqrt6}$. Prop. 1: $\varphi=\sum_kc_kh_k$, $c_k=\mathbb E[\varphi(z)h_k(z)]$, $\langle\varphi,\tau\rangle=\sum c_kb_k$ (Parseval). Prop. 2: if $X,Y$ are standard Gaussians with correlation $\rho$, $\mathbb E[h_j(X)h_k(Y)]=\mathbf 1_{j=k}\rho^k$. Cor. 2 ($\|w\|=\|v\|=1$, $x\sim\mathcal N(0,I_d)$):
$$\boxed{\mathbb E_x[\varphi(w\cdot x)\tau(v\cdot x)]=\sum_{k\ge0}c_kb_k(w\cdot v)^k}\quad(1)$$
Cor. 1: the best degree-$p$ approximation of $\varphi$ is $\sum_{k\le p}c_kh_k$, with error $\|P_{>p}\varphi\|^2=\sum_{k>p}c_k^2$.

Read it as: degree $k$ of the function couples to the $k$-th power of the overlap. Near $\rho=0$ (random directions in high dimension, $\rho\sim d^{-1/2}$) only low degrees matter; that single fact drives NTK staircases, information exponents and kernel lower bounds.

## Why it works

1. **Prop. 2 by conditioning (FL p6).** Write $X=\rho Y+\sqrt{1-\rho^2}Z$, $Z$ independent. Averaging $h_j(X)$ over $Z$ gives a degree-$j$ polynomial in $Y$ whose leading coefficient is $h_j$'s times $\rho^j$: $\mathbb E[h_j(X)\mid Y]=\rho^jh_j(Y)+r(Y)$, $\deg r<j$. For $j\le k$, multiply by $h_k(Y)$ and average: $r$ is killed by orthogonality ($\deg r<k$), leaving $\rho^j\mathbf 1_{j=k}$.
2. **Cor. 2.** $w\cdot x$ and $v\cdot x$ are standard Gaussians with correlation $w\cdot v$; expand both and apply Prop. 2 termwise.
3. **Cor. 1.** Parseval: $\|\varphi-\sum_{k\le p}a_kh_k\|^2=\sum_{k\le p}(c_k-a_k)^2+\sum_{k>p}c_k^2$.
4. **Coefficients by Gaussian integration by parts.** $\mathbb E[\varphi^{(q)}(G)]=\sqrt{q!}\,c_q$ (used in Heuristic 1, FL p15; repeated Stein identity $\mathbb E[zg(z)]=\mathbb E[g'(z)]$, [[integration-by-parts-trick]]).

**Worked example (FL p6, numbers checked).** ReLU: $c_0=\frac1{\sqrt{2\pi}}$, $c_1=\frac12$, $c_2=\frac1{2\sqrt\pi}$ (check: $c_2=\frac1{\sqrt2}(\mathbb E[z^3;z>0]-\mathbb E[z;z>0])=\frac1{\sqrt2}\cdot\frac1{\sqrt{2\pi}}$), $c_3=0$, $c_4=-\frac1{4\sqrt{3\pi}}$; odd $k\ge3$ vanish because $\mathrm{ReLU}(z)-z/2=|z|/2$ is even. $\mathrm{Var}=\frac12-\frac1{2\pi}\approx0.341$. Error of the best linear fit: $\frac12-c_0^2-c_1^2=\frac14-\frac1{2\pi}\approx0.091$, i.e. $0.267$ of the variance; quadratic: subtract $c_2^2=\frac1{4\pi}$, leaving $\approx0.011$, i.e. $0.033$; cubic: same $0.033$ (since $c_3=0$); quartic: $0.014$. These are the NTK plateaus, and $c_3=0$ is why there is no drop at $n=d^3$.

## Variants and scaling up

- **Dot-product kernels (taught directly, combining L02 Prop. 1 with (1)).** For $\|x\|_{RMS}=\|x'\|_{RMS}=1$ and $w\sim\mathcal N(0,I_d/d)$, $w\cdot x,w\cdot x'$ are standard Gaussians with correlation $\cos\theta$, so $\mathbb E_w[\sigma(w\cdot x)\sigma(w\cdot x')]=\sum_kc_k^2\cos^k\theta$: the arc-cosine kernel as a power series (check at $\theta=0$: $\sum c_k^2=\frac12$, matching $\frac1{2\pi}\pi$).
- **Single-index population loss (FL p10).** $L(\rho)=\sum_{k\ge1}c_k^2(1-\rho^k)$; the first nonzero $k$ is the information exponent ([[index-model-overlap-dynamics]]).
- **Kernel lower bound (FL p7).** $\langle P_{>p}f_w,P_{>p}f_v\rangle=\sum_{k>p}c_k^2(w\cdot v)^k$ makes high-degree parts nearly orthogonal, $D_{PR}=\Omega(d^{p+1})$ ([[kernel-and-query-lower-bounds]]); likelihood-ratio Hermite coefficients $\mathbb E[h_k(z)\mid y]$ define the generative exponent (FL p22-23).
- **OU / Mehler view (taught directly).** $h_k$ are eigenfunctions of the Ornstein-Uhlenbeck generator $Lf=f''-zf'$ with eigenvalue $-k$ (a Sturm-Liouville problem), and the OU semigroup $P_tf(y)=\mathbb E f(e^{-t}y+\sqrt{1-e^{-2t}}Z)$ multiplies $h_k$ by $e^{-kt}$; with $\rho=e^{-t}$ that is Prop. 2 (Mehler's formula). Links [[eigenfunction-expansion]] and [[spectral-contraction]]. Hermite polynomials are also the orthogonal family behind Gauss-Hermite quadrature ([[gaussian-quadrature-orthogonal-polynomials]]) and polynomial chaos in UQ.

## Recognition

- An expectation of a product of functions of two Gaussian projections; a kernel $K(x,x')$ depending on $x\cdot x'$; a population loss depending on $w$ only through $w\cdot w^\star$.
- "Which degree does this learner pick up first / how many samples for degree $k$": expand, look at $\rho^k$ with $\rho\sim d^{-1/2}$.
- Parity / symmetry questions about coefficients: even/odd part of $\varphi$.

## Applications

- **Hermite basis, Parseval, best degree-$p$ approximation, ReLU coefficients and plateau errors, Prop. 2, Cor. 2** (sources/18.S995/feature-learning.pdf#p5, sources/18.S995/feature-learning.pdf#p6).
- **Kernel lower bound via $(w\cdot v)^{p+1}$** (sources/18.S995/feature-learning.pdf#p7).
- **Single-index loss $L(\rho)$ and information exponent** (sources/18.S995/feature-learning.pdf#p10).
- **Boolean analogue**: Fourier-Walsh parities $\chi_S$ play the role of $h_k$; Heuristic 1 $\mathbb E[\sigma(w\cdot x)\chi_S(x)]\approx\sqrt{|S|!}\,c_{|S|}\prod_{i\in S}w_i$ via the CLT and Gaussian integration by parts (sources/18.S995/feature-learning.pdf#p15).
- **Generative exponent via $\mathbb E[h_k(z)\mid y]$** (sources/18.S995/feature-learning.pdf#p22, sources/18.S995/feature-learning.pdf#p23).
- **Arc-cosine kernel** (sources/18.S995/lecture-02-standard-param.pdf#p7).
- Quiz/pset coverage: not available.

## Facets

- statement
- derivation
- recognition
- applications
- gram-schmidt-normalization
- parseval
- truncation-is-optimal
- correlated-gaussians-diagonal
- rho-power-series
- relu-coefficients
- coefficient-parity
- stein-derivative-formula
- dot-product-kernel-series
- mehler-ou-semigroup

## Miss notes

<!-- lg.py and Claude append short notes here about what went wrong in reviews. -->
