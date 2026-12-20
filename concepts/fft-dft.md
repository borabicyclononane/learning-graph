---
id: fft-dft
title: The DFT and the FFT (Cooley-Tukey)
areas: [18.335]
prereqs: []
confusable: []
shares_idea: [eigenfunction-expansion, discrete-laplacian-spectrum, fd-stability-von-neumann, kronecker-sum-separable-operators, fourier-neural-operator, representation-equivalent-operators, trapezoid-aliasing-chebyshev, cache-blocking-cache-oblivious, preconditioning]
sources: [sources/18.335/lec38.pdf#p1-p2, sources/18.335/lec39.pdf#p1-p11, sources/18.335/lec39.pdf#p17, sources/18.335/lec39.pdf#p25-p36, sources/18.335/course-pages.txt#lec38, sources/18.335/course-pages.txt#lec39, sources/18.303/Lecture22.pdf#p1, sources/18.303/github-2023/lecture_notes/lecture_17.pdf#p3, sources/18.303/github-2023/lecture_notes/lecture_18.pdf#p5, sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh2.ipynb#cell31, sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh3.ipynb#cell37]
---

## Statement

The move: a DFT of composite size $N=N_1N_2$ is a two-dimensional DFT in disguise. Re-index input and output as $N_1\times N_2$ arrays, do the short DFTs along one axis, multiply by "twiddle factors", do the short DFTs along the other axis, and recurse. The work drops from $O(N^2)$ to $O(N\log N)$ because the inner DFTs are shared by all outputs. Separately, use the DFT as the change of basis that diagonalizes cyclic convolution (and so every circulant matrix and every constant-coefficient periodic operator).

Definitions (lec38 eqs. (1)-(2)), for complex $x_n$, $y_k$, $n,k=0,\dots,N-1$, with $\omega_N=e^{-2\pi i/N}$:
$$y_k=\sum_{n=0}^{N-1}x_n\,\omega_N^{nk}\quad\text{(DFT)},\qquad x_n=\frac1N\sum_{k=0}^{N-1}y_k\,\omega_N^{-nk}\quad\text{(inverse DFT)}.$$

Cooley-Tukey (lec38 eq. (3)): write $n=n_1+N_1n_2$ and $k=N_2k_1+k_2$ with $n_1,k_1\in[0,N_1)$, $n_2,k_2\in[0,N_2)$. Then
$$\boxed{y_{N_2k_1+k_2}=\sum_{n_1=0}^{N_1-1}\omega_{N_1}^{n_1k_1}\;\Big\{\omega_N^{n_1k_2}\Big\}\;\Big[\sum_{n_2=0}^{N_2-1}\omega_{N_2}^{n_2k_2}\,x_{n_1+N_1n_2}\Big]}$$
size-$N_1$ DFTs (outer), twiddle factors (braces), size-$N_2$ DFTs (inner, one per $n_1$).

Convolution theorem (lec38 p2): for the cyclic convolution $c_n=\sum_{m=0}^{N-1}a_mb_{n-m}$ (index $n-m$ taken mod $N$),
$$c=\mathrm{IFFT}\big(\mathrm{FFT}(a)\cdot\mathrm{FFT}(b)\big)\quad\text{(pointwise product)}.$$

Read it as: the DFT is evaluation of the polynomial $x(z)=\sum x_nz^n$ at the $N$-th roots of unity, and the FFT is a clever order of evaluation; in the Fourier basis, convolution (shift-invariance) becomes multiplication.

## Why it works

**Inverse DFT** (lec38 Problem 1; worked here, taught directly from the hint). Substitute the DFT into the inverse and swap sums:
$$\frac1N\sum_ky_k\omega_N^{-nk}=\frac1N\sum_mx_m\sum_{k=0}^{N-1}\omega_N^{(m-n)k}.$$
The inner sum is a geometric series in $q=\omega_N^{m-n}$: if $m\equiv n\pmod N$ then $q=1$ and the sum is $N$; otherwise $q\ne1$ but $q^N=1$, so the sum is $(1-q^N)/(1-q)=0$. Only $m=n$ survives, giving $x_n$. In matrix form, $F_{kn}=\omega_N^{nk}$ satisfies $F^*F=NI$, so $F/\sqrt N$ is unitary ("unitarity", course-pages L38) and Parseval holds: $\sum|y_k|^2=N\sum|x_n|^2$.

**Cooley-Tukey re-indexing** (lec38 eq. (3); lec39 p8-p9).
1. Expand the exponent: $nk=(n_1+N_1n_2)(N_2k_1+k_2)=N_2n_1k_1+n_1k_2+N_1n_2k_2+N\,n_2k_1$.
2. $\omega_N^{N n_2k_1}=1$: this is the one term that would couple $n_2$ to $k_1$, and it vanishes.
3. The rest factor: $\omega_N^{N_2n_1k_1}=\omega_{N_1}^{n_1k_1}$ and $\omega_N^{N_1n_2k_2}=\omega_{N_2}^{n_2k_2}$, which leaves the cross term $\omega_N^{n_1k_2}$, the twiddle factor.
4. The bracket does not depend on $k_1$, so it is computed once for each $(n_1,k_2)$ and reused for all $N_1$ values of $k_1$. That reuse is the entire saving.

**Operation count** (taught directly; lec38 states the $O(N\log N)$ result for bounded prime factors). One level costs $N_1$ DFTs of size $N_2$, $N$ twiddle multiplies and $N_2$ DFTs of size $N_1$. With a fixed radix $r$, $T(N)=r\,T(N/r)+O(N)$, hence $T(N)=O(N\log N)$; for $N=2^m$ there are $\log_2N$ levels of $O(N)$ work each.

**Polynomial view** (lec38 eqs. (4)-(5), p2). $y_k=x(\omega_N^k)=x(z)\bmod(z-\omega_N^k)$. Since $x\bmod u=[x\bmod uv]\bmod u$, one can reduce modulo products of the factors first, and $\prod_k(z-\omega_N^k)=z^N-1$. So any recursive factorization of $z^N-1$ into bounded-degree factors gives an $O(N\log N)$ FFT. Radix-2 Cooley-Tukey is $z^N-a=(z^{N/2}-\sqrt a)(z^{N/2}+\sqrt a)$, starting from $a=1$.

**Convolution theorem** (taught directly; stated in lec38 p2). $\hat c_k=\sum_n\sum_ma_mb_{n-m}\omega_N^{nk}=\sum_ma_m\omega_N^{mk}\sum_nb_{n-m}\omega_N^{(n-m)k}=\hat a_k\hat b_k$, where the inner sum runs over a full period of the cyclic index $n-m$, so it equals $\hat b_k$.

**Circulant diagonalization** (taught directly; the 2019 handouts state only the convolution theorem). A circulant matrix $C$ (each row the previous one shifted cyclically, first column $c$) acts as $Cx=c*x$. By the convolution theorem $C=F^{-1}\mathrm{diag}(Fc)F$: the Fourier vectors $(\omega_N^{-nk})_n$ are eigenvectors of every circulant, with eigenvalues $\hat c_k$. All circulants commute and are normal.

**Worked example** ($N=4$, $\omega_4=-i$, $x=(1,2,3,4)$). Directly: $y_0=10$, $y_1=1-2i-3+4i=-2+2i$, $y_2=1-2+3-4=-2$, $y_3=1+2i-3-4i=-2-2i$. Radix-2 with $N_1=N_2=2$: the inner size-2 DFTs are $(x_0,x_2)=(1,3)\to(4,-2)$ for $n_1=0$ and $(x_1,x_3)=(2,4)\to(6,-2)$ for $n_1=1$. The only non-trivial twiddle is $\omega_4^{1\cdot1}=-i$, which turns $-2$ into $2i$. The outer size-2 DFTs give $k_2=0$: $(4,6)\to(y_0,y_2)=(10,-2)$, and $k_2=1$: $(-2,2i)\to(y_1,y_3)=(-2+2i,-2-2i)$. Same answer, with outputs landing at $k=2k_1+k_2$ (the transpose).

## Variants and scaling up

- **Radix and order** (lec38 p1; lec39 p10). $N_1$ = radix is decimation in time (DIT), $N_2$ = radix is decimation in frequency (DIF); the size-$r$ DFTs are "butterflies"; mixed radix uses different factors at different stages. Cooley and Tukey wrongly claimed $r=3$ optimal; in fact $r\approx\sqrt N$ is optimal cache-obliviously.
- **Prime sizes** (lec38 p2; lec39 p11). Rader: a generator $g$ of the multiplicative group mod prime $N$ re-indexes $n=g^p$, $k=g^{N-1-q}$, turning $y_{k\ne0}$ into a cyclic convolution of length $N-1$ (lec38 eq. (8)), done by FFTs. Bluestein: $nk=-\frac{(k-n)^2}2+\frac{n^2}2+\frac{k^2}2$ gives a convolution of size $N$, done with zero-padded FFTs. Prime-factor algorithm: for coprime $N_1,N_2$ a CRT re-indexing with no twiddle factors.
- **Bruun FFT** (lec38 Problem 2): factor $z^N-1$ into $z^M-1$ and $z^{2M}+az^M+1$ with real $|a|\le2$, so all constants are real until the last step.
- **Real and symmetric data** (lec39 p11; course-pages L38): specialized transforms for real input and for even/odd data (DCTs and DSTs). DCT-I is the transform behind Clenshaw-Curtis and Chebyshev methods ([[trapezoid-aliasing-chebyshev]]); a DST-1 was what Danielson and Lanczos computed in 1942 (lec39 p5).
- **Zero padding** (taught directly). A linear (non-cyclic) convolution of lengths $L$ and $M$ equals a cyclic convolution of any length $\ge L+M-1$ after zero padding, so it costs $O(N\log N)$. Likewise a Toeplitz or Hankel matvec embeds in a circulant of twice the size.
- **Multidimensional DFTs** (taught directly) are tensor products of 1D DFTs, applied axis by axis, which is why the DFT diagonalizes Kronecker sums of periodic 1D operators ([[kronecker-sum-separable-operators]]).
- **Lower bound**: no proof that $\Theta(N\log N)$ is optimal is known (lec39 p12). Exact operation counts: Winograd achieves $\Theta(N)$ multiplications at the price of too many additions; split radix (Yavne 1968) saves about 20% of radix-2 flops (lec39 p13).
- **Memory, not flops** (lec39 p15-p17, p29-p33). Flop counts vary by about 20% between algorithms, speed by a factor of 10 or more. Breadth-first radix-2 makes $\log_2N$ passes over the whole array. Depth-first recursion fits in cache whatever its size (cache-oblivious; [[cache-blocking-cache-oblivious]]).

## Recognition

- A sum $\sum_mK_{n-m}x_m$ (shift-invariant kernel) on a periodic or uniform grid: use the convolution theorem, after zero padding if the convolution is not cyclic.
- A circulant matrix, or a constant-coefficient difference operator with periodic boundaries: its eigenvectors are Fourier modes and its eigenvalues are the DFT of one row or column, so solves cost $O(N\log N)$.
- A Toeplitz or Hankel matvec: embed it in a circulant.
- Evaluating or interpolating a polynomial at roots of unity, or multiplying polynomials or big integers.
- "Why does frequency $k$ look like frequency $k+N$?": aliasing on an $N$-point grid, since $\omega_N^{(k+N)n}=\omega_N^{kn}$.
- A size with a large prime factor: Rader or Bluestein, not plain Cooley-Tukey.

## Applications

- [homework in notes] Prove the inverse DFT by substituting, swapping sums and summing the geometric series (sources/18.335/lec38.pdf#p2 Problem 1). No official solution; worked above.
- [homework in notes] Bruun FFT for N a power of 2: factor $z^N-1$ into $z^M-1$ and $z^{2M}+az^M+1$ with real $|a|\le2$; write out N=8 and count real operations against split radix's 56 (sources/18.335/lec38.pdf#p2 Problem 2). No official solution.
- History and the C-T recursion: Gauss 1805 with n=12 ("3 periods of length 4"), Danielson-Lanczos 1942 doubling, Cooley-Tukey 1965, n=2048 in 1.2 s on an IBM 7094 (sources/18.335/lec39.pdf#p1-p9).
- Rader's algorithm turns a prime-size DFT into a length-$(N-1)$ cyclic convolution (sources/18.335/lec38.pdf#p2, eqs. (6)-(8)); prime-factor and Bluestein (sources/18.335/lec39.pdf#p11).
- FFTW: a planner measures candidate plans; codelets are generated by a special-purpose compiler; recursion gives locality; the unit of composition matters (sources/18.335/lec39.pdf#p25-p36). Breadth-first blocking vs depth-first (cache-oblivious) recursion (sources/18.335/lec39.pdf#p30-p33).
- Course framing: unitarity, the convolution theorem, aliasing, DCT-I as a special case, spectral methods for PDEs, signal processing, Schönhage-Strassen multiplication (sources/18.335/course-pages.txt#lec38).
- Clenshaw-Curtis: the trapezoidal sums for the cosine coefficients form a DCT computed by FFT in $O(N\log N)$ (sources/18.335/lec33_1.pdf#p8; [[trapezoid-aliasing-chebyshev]]).
- Periodic discrete Laplacian: the second-difference matrix $D$ with $-2$ on the diagonal, 1 beside it and 1 in the corners is circulant, so $e_k$ with entries $e^{2\pi inj/N}$ are eigenvectors with $\alpha_k=-2+e^{2\pi ik/N}+e^{-2\pi ik/N}=-4\sin^2(\pi k/N)$ (sources/18.303/github-2023/lecture_notes/lecture_17.pdf#p3) **[other semester of 18.303]**; [[discrete-laplacian-spectrum]].
- Upwind difference $D_1$ ($-1$ on the diagonal, 1 above it, 1 in the corner) is circulant too: a complete orthogonal eigenbasis with $\|V\|\|V^{-1}\|=1$ and eigenvalues $-1+e^{2\pi ik/n}$, a circle in the complex plane; this circle drives the stability picture for $I+\sigma D_1$ (sources/18.303/github-2023/lecture_notes/lecture_18.pdf#p5) **[other semester of 18.303]**; [[fd-stability-von-neumann]].
- Von Neumann analysis is the infinite-grid version: $u_m=e^{ikm}$ is an eigenvector of the centred second difference with $\lambda(k)=-4\sin^2(k/2)/\Delta x^2$, and $k$ and $k+2\pi$ alias (sources/18.303/Lecture22.pdf#p1).
- Kelley's H-equation: the discretized integral operator is a diagonal matrix times a Hankel matrix, so the matvec costs $O(N\log N)$ by FFT (sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh2.ipynb#cell31).
- An FFT-based fast Poisson solver (`fish2d.jl` on FFTW) preconditions the convection-diffusion Newton-Krylov example (sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh3.ipynb#cell37); [[preconditioning]], [[kronecker-sum-separable-operators]].
- Fourier neural operators parametrize a kernel integral operator by the convolution theorem, keeping only the low modes; see [[fourier-neural-operator]] and [[representation-equivalent-operators]] for the sources and the aliasing caveat.

## Facets

- statement
- derivation
- recognition
- applications
- dft-definition-and-inverse
- geometric-series-orthogonality
- unitary-normalization-parseval
- roots-of-unity-mod-N
- cooley-tukey-reindexing
- twiddle-factors
- radix-dit-dif-butterflies
- n-log-n-recursion
- polynomial-mod-view
- convolution-theorem
- circulant-diagonalization
- zero-padding-linear-convolution
- toeplitz-hankel-circulant-embedding
- aliasing
- real-symmetric-dct-dst
- multidimensional-separable-dft
- rader-bluestein-prime-factor (vocab)
- fftw-planner-codelets (vocab)
- memory-not-flops

## Miss notes

<!-- lg.py and Claude append short notes here about what went wrong in reviews. -->
