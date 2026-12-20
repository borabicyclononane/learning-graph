---
id: greens-functions-distributions
title: Green's functions as operator inverses (with delta functions and distributions)
areas: [18.303]
prereqs: [pde-operators-as-linear-algebra, eigenfunction-expansion]
confusable: []
shares_idea: [sobolev-weak-derivatives, weak-formulation-lax-milgram, adjoint-method, fourier-neural-operator, operator-learning-encode-reconstruct, gaussian-elimination-schur, markov-chain-basics, optional-stopping, riesz-map-dual-space, maximum-principle, integral-equations-born-series]
sources: [sources/18.303/Lecture14.pdf#p1, sources/18.303/Lecture15.pdf#p1, sources/18.303/Lecture16.pdf#p1, sources/18.303/Lecture17.pdf#p1, sources/18.303/green.pdf#p1, sources/18.303/green.pdf#p2, sources/18.303/green.pdf#p3, sources/18.303/green.pdf#p4, sources/18.303/green.pdf#p5, sources/18.303/green.pdf#p6, sources/18.303/green.pdf#p7, sources/18.303/green.pdf#p8, sources/18.303/Green_explicit.pdf#p1, sources/18.303/Green_explicit.pdf#p2, sources/18.303/reciprocity.pdf#p1, sources/18.303/reciprocity.pdf#p2, sources/18.303/reciprocity.pdf#p3, sources/18.303/delta_notes.pdf#p1, sources/18.303/delta_notes.pdf#p3, sources/18.303/delta_notes.pdf#p4, sources/18.303/delta_notes.pdf#p5, sources/18.303/delta_notes.pdf#p6, sources/18.303/delta_notes.pdf#p7, sources/18.303/pset4.pdf#p1, sources/18.303/pset4.pdf#p2, sources/18.303/pset4sol.pdf#p1, sources/18.303/pset4sol.pdf#p2, sources/18.303/pset4sol.pdf#p3, sources/18.303/pset4sol.pdf#p4, sources/18.303/pset5.pdf#p1, sources/18.303/pset5.pdf#p2, sources/18.303/pset5sol.pdf#p1, sources/18.303/pset5sol.pdf#p2, sources/18.303/pset5sol.pdf#p3, sources/18.303/midterm.pdf#p1, sources/18.303/midtermsol.pdf#p1, sources/18.303/waveguide.pdf#p3, sources/18.303/waveguide.pdf#p4, sources/18.303/github-2023/lecture_notes/lecture_21.pdf#p1, sources/18.303/github-2023/lecture_notes/lecture_21.pdf#p2, sources/18.303/github-2023/lecture_notes/lecture_21.pdf#p3, sources/18.303/github-2023/lecture_notes/lecture_21.pdf#p4, sources/18.303/github-2023/lecture_notes/lecture_22.pdf#p1, sources/18.303/github-2023/lecture_notes/lecture_22.pdf#p2, sources/18.303/github-2023/lecture_notes/lecture_23.pdf#p4, sources/18.303/github-2023/lecture_notes/lecture_23.pdf#p5, sources/18.303/github-2023/lecture_notes/lecture_23.pdf#p6, sources/18.303/github-2023/problem_sets/hw1_soln.pdf#p2, sources/18.303/github-2023/problem_sets/hw4.pdf#p1, sources/18.303/github-2023/problem_sets/hw4.pdf#p2, sources/C6.4/farrell-notes.pdf, sources/sciml/aise-slides/AISE25Lect5.pdf#p33, sources/sciml/aise-slides/AISE25Lect5.pdf#p35]
---

## Statement

The move: **invert a differential operator by superposing point-source responses.** Find $G$ with $\hat AG(\cdot,x')=\delta(\cdot-x')$ (plus the BCs) by solving the homogeneous equation away from $x'$ and gluing the pieces with continuity and jump conditions; in free space, use symmetry to get the form of $G$ and a test-function (distributional) calculation to fix the constant. Then $u=\int G(x,x')f(x')\,dx'$ solves $\hat Au=f$ for every $f$, and reciprocity, positivity and decay of $G$ follow from self-adjointness and definiteness of $\hat A$ without computing anything.

Key facts (sources/18.303/green.pdf#p1-p7, sources/18.303/reciprocity.pdf#p1-p2, sources/18.303/delta_notes.pdf#p3-p6):
- $G(x,x')$ is the "matrix element" $(\hat A^{-1})_{x,x'}$; the columns of a discrete $A^{-1}$ are discrete Green's functions, and $A^{-1}=\sum_jq_jq_j^*/\lambda_j$, so $G(x,x')=\sum_nu_n(x)\overline{u_n(x')}/\lambda_n$.
- Distributions make $\delta$ rigorous: a distribution is a linear functional on smooth compactly supported test functions $\phi$; $f\{\phi\}=\int f\phi$, $\delta\{\phi\}=\phi(0)$, and the derivative is $f'\{\phi\}=f\{-\phi'\}$. So a jump of size $J$ in $f$ contributes $J\delta$ to $f'$.
- For $-d^2/dx^2$ on $[0,L]$ with Dirichlet BCs:
$$\boxed{G(x,x')=\begin{cases}x\,(1-x'/L)&x<x'\\ x'\,(1-x/L)&x\ge x'\end{cases}}$$
continuous, with $\partial G/\partial x$ dropping by $1$ at $x=x'$.
- Self-adjoint under $\int w\bar uv$ $\Rightarrow$ reciprocity $w(x)G(x,x')=w(x')\overline{G(x',x)}$ (real case: $wG$ symmetric). Positive-definite and real $\Rightarrow\hat A^{-1}$ positive-definite, and typically $G>0$ (the matrix analogue: Stieltjes matrices have nonnegative inverses).

Read it as: $G(x,x')$ is the response at $x$ to a unit poke at $x'$. A second-order operator integrates $\delta$ twice, so $G$ is continuous with a kink; the kink's size is fixed by integrating the equation across $x'$.

## Why it works

1. **Superposition.** If $\hat A_xG(x,x')=\delta(x-x')$ then $\hat A\int G(x,x')f(x')dx'=\int\delta(x-x')f(x')dx'=f(x)$, and $u$ inherits the BCs from $G$. The handout avoids $\delta$ by using a box source of width $\Delta x$ and taking the limit after solving (sources/18.303/green.pdf#p4-p7); Green_explicit checks $\int Gf$ solves $-u''=f$ without differentiating a discontinuity (sources/18.303/Green_explicit.pdf#p1-p2).
2. **Construct the 1D $G$.** Away from $x'$, $-G''=0$, so $G$ is linear on each side; the BCs give $G=\alpha x$ for $x<x'$ and $G=\beta(L-x)$ for $x>x'$. Continuity at $x'$: $\alpha x'=\beta(L-x')$. Jump: integrate $-G''=\delta(x-x')$ over $(x'-\epsilon,x'+\epsilon)$: $G'(x'^-)-G'(x'^+)=1$, i.e. $\alpha+\beta=1$. Solving: $\beta=x'/L$, $\alpha=1-x'/L$, the boxed formula (sources/18.303/green.pdf#p6-p7, §2.1; in a few lines with distributions, sources/18.303/delta_notes.pdf#p6). For a general $p\,u''+\dots$ the jump in $G'$ is $1/p(x')$ (one over the leading coefficient).
3. **Reciprocity** (sources/18.303/reciprocity.pdf#p1). $(\hat A^{-1})^*=(\hat A^*)^{-1}$ (from $\langle u,v\rangle=\langle u,\hat A^{-1}\hat Av\rangle$), so $\hat A=\hat A^*$ makes $\hat A^{-1}$ self-adjoint. Write $\langle u,\hat A^{-1}v\rangle=\langle\hat A^{-1}u,v\rangle$ with the kernel and swap the names $x\leftrightarrow x'$: since it holds for all $u,v$, $w(x)G(x,x')=w(x')\overline{G(x',x)}$.
4. **Positivity** (sources/18.303/reciprocity.pdf#p2). If $\hat Au=f$, $0<\langle u,\hat Au\rangle=\langle\hat A^{-1}f,f\rangle$, so $\hat A^{-1}$ is positive-definite with eigenvalues $1/\lambda_n\downarrow0$. Pointwise $G>0$ holds "under fairly general conditions" for real second-order elliptic operators (cited, with counterexamples noted); for matrices, SPD with off-diagonals $\le0$ (Stieltjes / M-matrix) gives $A^{-1}\ge0$ entrywise.
5. **Free space by symmetry + distributions** (sources/18.303/Lecture17.pdf#p1). Translation invariance gives $G(x,x')=G(x-x',0)$, rotation invariance $g(|x-x'|)$. Solve $-\nabla^2g=0$ for $r>0$: $g=c/r$ in 3D. Fix $c$ by $(-\nabla^2g)\{\phi\}=g\{-\nabla^2\phi\}=4\pi c\,\phi(0)$, so $c=1/4\pi$: $G=1/(4\pi|x-x'|)$.

**Worked example** (computed here): $L=1$, $f=1$. $u(x)=\int_0^xx'(1-x)dx'+\int_x^1x(1-x')dx'=\frac{x^2(1-x)}2+\frac{x(1-x)^2}2=\frac{x(1-x)}2$, the same answer [[eigenfunction-expansion]] gives by dividing the sine series by $(n\pi)^2$. The peak response to a poke at the middle is $G(\frac12,\frac12)=\frac14$, and $G(x,x')=G(x',x)$ is visible in the formula.

## Variants and scaling up

- **Indefinite vs definite (telling-apart pair)**: $-\nabla^2-\omega^2$ is indefinite above the first eigenvalue: oscillatory $G$, resonances where $G$ blows up (at eigenfrequencies), outgoing-wave condition needed in free space. $-\nabla^2+\omega^2$ stays definite: positive, exponentially decaying $G$ (sinh/e$^{-\omega r}$ form).
- **Distributions toolkit** (sources/18.303/delta_notes.pdf#p1-p7): regular vs singular distributions; $S'=\delta$ for the step $S$; $|x|'=2S-1$; values at isolated points do not matter; limits and derivatives commute; no products ($\delta^2$ undefined); weak form of a PDE $\langle\phi,\hat Au\rangle=\langle\phi,f\rangle$ for all test $\phi$ ([[weak-formulation-lax-milgram]], [[sobolev-weak-derivatives]]).
- **Method of images**: half-space $z>0$ Dirichlet: $G=(1/|x-x'|-1/|x-x''|)/4\pi$ with $x''$ the mirror point; general principle: $G$ in a complicated domain = free-space $G$ plus induced boundary sources ([[integral-equations-born-series]]).
- **Translation-invariant $G$ is a convolution**, diagonal in Fourier: this is what FNO's kernel layer $\int K(x,y)v(y)dy$ learns, and why a translation-invariant $K$ matches constant coefficients ([[fourier-neural-operator]]; sources/sciml/aise-slides/AISE25Lect5.pdf#p33, #p35: kernel integral layer, then translation-invariant $K(x-y)$ as convolution); the solution operator $f\mapsto\int Gf$ is what operator learning approximates ([[operator-learning-encode-reconstruct]]).
- **Adjoints**: the adjoint solution for a point observation is the Green's function of the output functional (reciprocity), $\mathcal F^*d=p(\cdot,0)$ ([[adjoint-method]]; contributed by U16).
- **Probability** (taught directly): for a random walk killed at the boundary, $G(x,y)\propto$ expected visits to $y$ (fundamental matrix $(I-Q)^{-1}$), which makes reciprocity and positivity immediate; expected exit time $\mathbb E_xT=\sum_yG(x,y)$ solves a discrete Poisson problem; a Gaussian MRF with the discrete Laplacian as precision has covariance = discrete $G$ ([[optional-stopping]], [[markov-chain-basics]], [[gaussian-elimination-schur]]; exit-time bullet contributed by U01).
- **Riesz representer**: $w_t=\min(x,t)$ is the Green's function / Riesz representer of point evaluation for $\int u'v'$ on $\{v(0)=0\}$ ([[riesz-map-dual-space]]; C6.4 notes §5.1.1, sources/C6.4/farrell-notes.pdf; contributed by U13). Weak vs distributional derivative: $\mathrm{sign}(x)$ has distributional derivative $2\delta_0$ but no weak derivative (same source).
- Optional depth: LeVeque 2007 §2.11 (discrete Green's functions and max-norm stability).

## Recognition

- "Solve $\hat Au=f$ for every $f$" or "write the solution operator": find $G$.
- Point loads, point charges, point sources, impulse responses.
- A function with a kink or jump being differentiated: distributional derivative, jump $\to\delta$.
- "Is the response at $x$ to a source at $y$ the same as at $y$ to a source at $x$?": reciprocity from self-adjointness.
- A free-space, constant-coefficient operator: symmetry plus a test-function integral.
- Driven oscillator at frequency $\omega$: $-\partial_x^2-\omega^2$, watch for resonances.

## Applications

- **Columns of discrete $A^{-1}$** in 1D and 2D look like a string or drum pressed at one point; $A^{-1}=\sum q_jq_j^*/\lambda_j$ (sources/18.303/green.pdf#p1-p3).
- **Box-source construction** and slope jump by integrating across $x'$ (sources/18.303/green.pdf#p4-p7); explicit check (sources/18.303/Green_explicit.pdf#p1-p2); one-line distributional version (sources/18.303/delta_notes.pdf#p6). 2023 only: the same $G$ on $[-1,1]$ by integrating $-u_y''=\delta(x-y)$ twice, peak $G(y,y)=(1-y^2)/2$, thin-beam picture, reciprocity read physically (sources/18.303/github-2023/lecture_notes/lecture_21.pdf#p1-p4, sources/18.303/github-2023/lecture_notes/lecture_22.pdf#p1-p2).
- **Reciprocity and positivity** proofs and plots (sources/18.303/reciprocity.pdf#p1-p3, sources/18.303/Lecture15.pdf#p1).
- **Distributions** (sources/18.303/delta_notes.pdf#p1-p7, sources/18.303/Lecture15.pdf#p1, sources/18.303/Lecture16.pdf#p1).
- **3D free space** $1/(4\pi|x-x'|)$ and the method of images (sources/18.303/Lecture17.pdf#p1).
- [exam] **midterm P2**: 2D $g=c\ln r$; $g\{-\nabla^2\psi\}=-2\pi c\,\psi(0)$, so $c=-1/2\pi$; official solution (sources/18.303/midterm.pdf#p1, sources/18.303/midtermsol.pdf#p1).
- [pset] **pset 5 P2**: $-\nabla^2-\omega^2$ in 3D: general solution $(ce^{i\omega|x-x'|}+de^{-i\omega|x-x'|})/|x-x'|$ with $c+d=1/4\pi$; the outgoing-wave condition picks $e^{i\omega|x-x'|}/(4\pi|x-x'|)$; $\omega\to0$ recovers $1/4\pi r$; official solution (sources/18.303/pset5.pdf#p2, sources/18.303/pset5sol.pdf#p2-p3). The outgoing condition is what a PML imposes numerically ([[pml-complex-stretching]], per U10).
- [pset] **pset 4 P3(a,b)**: a real force $\Re[ge^{-i\omega t}]$ can be replaced by the complex force and the real part taken after (linearity, real PDE); steady state $ve^{-i\omega t}$ solves $(-\partial_x^2-\omega^2)v=g$: self-adjoint, positive-definite iff $\omega<\pi/L$, semidefinite at $\omega=\pi/L$, indefinite above; official solution (sources/18.303/pset4.pdf#p2, sources/18.303/pset4sol.pdf#p2).
- [pset] **pset 4 P3(c-e)**: Dirichlet $G=\sin(\omega x_<)\sin(\omega(L-x_>))/(\omega\sin\omega L)$; blows up at $\omega=n\pi/L$ (resonance); FD check $G\approx A\backslash d_k$ ([[discrete-laplacian-spectrum]]); $\omega\to0$ recovers the static $G$; official solution (sources/18.303/pset4.pdf#p2, sources/18.303/pset4sol.pdf#p2-p4). 2023: contrast $-u''+\omega^2u$ (sinh form) and jump conditions for a general second-order $L$ (sources/18.303/github-2023/lecture_notes/lecture_23.pdf#p4-p6).
- [pset] **pset 4 P1(a)**: $\int Gf=\sum\alpha_nu_n/\lambda_n$ in the $1/c$-weighted inner product; official solution (sources/18.303/pset4sol.pdf#p1).
- [pset] **pset 5 P1**: $\ln|x|$ is a regular distribution; its derivative is $\mathrm{PV}(1/x)\{\phi\}=\int[\phi(x)-\phi(0)]/x$ (on a symmetric interval); surface delta: $\nabla f=\delta(\partial V)(f_2-f_1)n+$ regular part for $f$ jumping across $\partial V$ (outward $n$); official solution (sources/18.303/pset5.pdf#p1-p2, sources/18.303/pset5sol.pdf#p1-p2).
- **First-order inverse** by integrating factor: $(d/dx+x)^{-1}f=e^{-x^2/2}\int_{-1}^xe^{y^2/2}f(y)dy$ ([pset] **2023 HW1 P1(c)**, official solution, sources/18.303/github-2023/problem_sets/hw1_soln.pdf#p2). [pset] **2023 HW4 P3**: $G$ for $-u''$ with $u(0)=0$, $u'(1)=0$, or $u(1)=2u'(1)$; no $G$ when $u(1)=u'(1)$, because $u=x$ is then in the nullspace (sources/18.303/github-2023/problem_sets/hw4.pdf#p1-p2; no solutions posted; the nullspace remark is taught directly).
- **Waveguide point source** (U10 range): $\delta$-source expanded in waveguide modes, continuity of $u$ and a jump in $\partial_zu$ at the source (sources/18.303/waveguide.pdf#p3-p4; contributed by U10).

Note (errata): F23 lecture_23 p4 states the jump as "magnitude 1" for $Lu=pu''+qu'+ru$ (in general it is $1/p(y)$); lecture_23 p5 writes the jump as $u_2'(y)=1+u_1'(y)$ for $-u''+\omega^2u=\delta$ (it is $u_1'(y)-1$; a compensating sign slip leaves p6's final $G$ right). F23 lecture_21 p4 and lecture_22 p1 label the peak of $G$ "$1-y^2$" and give $G(\frac14,\frac14)=15/16$ (the formula gives $(1-y^2)/2$ and $15/32$). The 2023 HW1 solution's last line of (c) writes $e^{-y^2/2}$ inside the integral (it is $e^{+y^2/2}$, as two lines above). The 2014 pset 5 statement writes the jump term $\delta(\partial V)[f_1-f_2]n$, while the solution's (correct) result with outward $n$ is $[f_2-f_1]n$. pset 5 P2 says "($\kappa>0$)" for $\omega$ and calls 2014 pset 4 P3 "problem 2 from pset 5" (its solution likewise says the operator "arose in pset 5"). sources/18.303/delta_notes.pdf#p5 lists the derivative rule as $f'\{\phi\}=f\{-\phi\}$ (prime missing on $\phi$). The pset 4 solution P3(c) quotes the identity as $\sin A\cos B+\cos B\sin A$ (should be $\sin A\cos B+\cos A\sin B$).

## Facets

- statement
- derivation
- recognition
- applications
- inverse-as-integral-kernel
- columns-of-A-inverse
- matching-continuity-and-jump
- jump-is-one-over-leading-coefficient
- box-source-limit
- eigen-expansion-of-G
- reciprocity-from-self-adjointness
- positivity-from-definiteness
- stieltjes-nonnegative-inverse
- test-functions
- regular-vs-singular-distributions
- distributional-derivative
- jump-gives-delta
- no-products-of-distributions
- free-space-by-symmetry
- distributional-constant-fixing
- method-of-images
- outgoing-radiation-condition
- resonance-blowup
- definite-vs-indefinite-helmholtz
- principal-value
- surface-delta
- no-green-when-nullspace
- convolution-kernel-fourier-diagonal
- random-walk-expected-visits

## Miss notes

<!-- lg.py and Claude append short notes here about what went wrong in reviews. -->
