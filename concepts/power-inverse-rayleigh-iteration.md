---
id: power-inverse-rayleigh-iteration
title: Power, inverse and Rayleigh-quotient iteration
areas: [18.335]
prereqs: [min-max-rayleigh, lu-cholesky-pivoting]
confusable: []
shares_idea: [spectral-contraction, gd-quadratic-stability, krylov-polynomial-argument, arnoldi-lanczos, eigenvalue-algorithms-qr-iteration, newton-local-convergence, edge-of-stability-central-flows]
sources: [sources/18.335/lec16_reading.pdf#p1-p2, sources/18.335/course-pages.txt#lec16, sources/18.335/course-pages.txt#lec17, sources/18.335/course-pages.txt#lec19, sources/18.335/pset4.pdf#p1, sources/18.335/pset4sol.pdf#p1-p2, sources/18.335/exam10sol.pdf#p2, sources/18.335/exam11sol.pdf#p1, sources/18.335/github-fall2025/notes/Fall_18.335_Lecture12.pdf#p1-p7, sources/18.335/github-fall2025/psets/pset3.pdf#p1]
---

## Statement

The move: to get one eigenpair, repeatedly apply a matrix that amplifies the eigencomponent you want, normalize, and read the eigenvalue off the Rayleigh quotient. The choice of matrix is the whole method:
- $A$ itself, for the eigenvalue of largest $|\lambda|$ (power iteration);
- $(A-\mu I)^{-1}$, for the eigenvalue closest to a fixed shift $\mu$ (inverse iteration; factor $A-\mu I$ once);
- $(A-\lambda^{(k-1)}I)^{-1}$ with the latest Rayleigh quotient as the shift (Rayleigh quotient iteration, RQI).

Persson's slides (lec16_reading p1-p2) treat real symmetric $A$ with orthonormal eigenvectors $q_j$ and Rayleigh quotient $r(x)=\frac{x^TAx}{x^Tx}$. If $|\lambda_1|>|\lambda_2|\ge\dots$ and $q_1^Tv^{(0)}\ne0$:
$$\boxed{\|v^{(k)}-(\pm q_1)\|=O\Big(\Big|\frac{\lambda_2}{\lambda_1}\Big|^k\Big),\qquad|\lambda^{(k)}-\lambda_1|=O\Big(\Big|\frac{\lambda_2}{\lambda_1}\Big|^{2k}\Big).}$$
Inverse iteration does the same with $\big|\frac{\mu-\lambda_J}{\mu-\lambda_K}\big|$ ($\lambda_J$ closest to $\mu$, $\lambda_K$ second closest). RQI converges cubically: $\|v^{(k+1)}-(\pm q_J)\|=O(\|v^{(k)}-(\pm q_J)\|^3)$.

Read it as: the iteration is a fixed polynomial (or rational function) of A applied to a vector; each step multiplies the unwanted eigencomponents by the ratio of eigenvalue magnitudes. The Rayleigh quotient doubles the exponent because it is stationary at eigenvectors.

## Why it works

**Eigen-expansion** (lec16_reading p1). Write $v^{(0)}=\sum_ja_jq_j$. Then
$$A^kv^{(0)}=\lambda_1^k\Big(a_1q_1+\sum_{j\ge2}a_j\Big(\frac{\lambda_j}{\lambda_1}\Big)^kq_j\Big),$$
and after normalizing, the components off $q_1$ are $O(|\lambda_2/\lambda_1|^k)$. Normalization only fixes the scale (and the sign $\pm$).

**Rayleigh quotient is quadratically accurate** (lec16_reading p1). For any x, $r(x)$ is the $\alpha$ minimizing $\|Ax-\alpha x\|_2$, and $\nabla r(x)=\frac2{x^Tx}(Ax-r(x)x)$ vanishes exactly at eigenvectors. Since $r$ is smooth with $\nabla r(q_J)=0$, a Taylor expansion has no linear term: $r(x)-\lambda_J=O(\|x-q_J\|^2)$. This is what doubles the exponent for the eigenvalue.

**Inverse iteration** (lec16_reading p1-p2). $(A-\mu I)^{-1}$ has the same eigenvectors and eigenvalues $(\lambda_j-\mu)^{-1}$, so power iteration on it picks out the $\lambda_J$ nearest $\mu$ at rate $|\mu-\lambda_J|/|\mu-\lambda_K|$. Each step is one solve with a matrix factored once ([[lu-cholesky-pivoting]]).

**RQI is cubic** (lec16_reading p2). If $\|v^{(k)}-q_J\|\le\epsilon$, the shift $\lambda^{(k)}=r(v^{(k)})$ has error $O(\epsilon^2)$. One inverse-iteration step with that shift has contraction factor $O(|\lambda^{(k)}-\lambda_J|)=O(\epsilon^2)$, so the new error is $O(\epsilon^2\cdot\epsilon)=O(\epsilon^3)$. For non-symmetric A the Rayleigh quotient is only first-order accurate, and RQI is locally quadratic; for normal A it is cubic and globally convergent (stated in F25 Lecture12 p7 with proofs deferred to TB and Parlett 1974) **[F25 only]**.

**Worked example.** $A=\begin{psmallmatrix}2&1\\1&2\end{psmallmatrix}$ has $\lambda=3,1$ with $q_1=(1,1)/\sqrt2$, $q_2=(1,-1)/\sqrt2$. From $v^{(0)}=(1,0)$: $Av^{(0)}=(2,1)$, $A^2v^{(0)}=(5,4)$. The ratio of $q_2$ to $q_1$ components is $(a-b)/(a+b)$: $1,\ \tfrac13,\ \tfrac19$, shrinking by $|\lambda_2/\lambda_1|=\tfrac13$ per step. The Rayleigh quotients are $r(2,1)=\frac{(2,1)\cdot(5,4)}5=2.8$ and $r(5,4)=\frac{(5,4)\cdot(14,13)}{41}=\frac{122}{41}\approx2.976$; in general $r=3-\frac2{9^k+1}$, so the eigenvalue error shrinks by $\tfrac19=(\lambda_2/\lambda_1)^2$ per step.

## Variants and scaling up

- **Equal moduli.** $|\lambda_1|=|\lambda_2|$ with $\lambda_1\ne\lambda_2$ (e.g. $\lambda_2=e^{i\phi}\lambda_1$ or $\lambda_2=-\lambda_1$) breaks power iteration: the $q_2$ component keeps its size and rotates. If $\lambda_1=\lambda_2$ there is no problem; you get some vector in the eigenspace. Fix: a $2\times2$ Rayleigh-Ritz on two successive iterates (pset4 P2).
- **Roundoff in inverse iteration is harmless**: the solve with nearly singular $A-\mu I$ has a large error, but the error $\delta w=-(A+\delta A)^{-1}\delta A\,w$ is amplified along the same eigenvector (pset4 P3).
- **Deflation**: for Hermitian A, orthogonalize against eigenvectors already found to get the next ones (course-pages L16).
- **Simultaneous iteration** (power iteration on a block of vectors, re-orthonormalized) is the unshifted QR algorithm; shifting it gives the practical QR algorithm ([[eigenvalue-algorithms-qr-iteration]]).
- **Krylov methods** keep all the iterates $v,Av,\dots,A^{k-1}v$ and choose the best polynomial instead of the fixed $z^k$; restarted Arnoldi with $k=1$ is essentially the power method (course-pages L19; [[arnoldi-lanczos]], [[krylov-polynomial-argument]]).
- **Normalization**: dividing by the max entry still gives the rate $|\lambda_2/\lambda_1|^k$; the Rayleigh quotient doubles the exponent for normal A (F25 Lecture12 p2, p5-p6) **[F25 only]**.
- **The same mechanism elsewhere**: GD on a quadratic is power iteration on $I-\eta H$ ([[gd-quadratic-stability]]); a Markov chain $\mu P^t$ converging at rate $\lambda_\star$ is power iteration on mean-zero functions ([[spectral-contraction]]); sharpness (top Hessian eigenvalue) in edge-of-stability work is estimated by power iteration on Hessian-vector products ([[edge-of-stability-central-flows]]).

## Recognition

- Only one or a few extreme eigenpairs are needed, and only matrix-vector products (or one factorization) are affordable.
- An eigenvalue near a known target $\mu$ (an interior eigenvalue, a resonance, a buckling load): shift-invert.
- An iteration $x_{k+1}=Mx_k$ whose convergence you must explain: it is power iteration on M, so the rate is the ratio of the top two $|\lambda|$.
- A good eigenvector guess already exists: RQI, for cubic convergence.
- Iterates that oscillate or never settle: suspect equal-modulus eigenvalues.

## Applications

- Power iteration, inverse iteration and RQI algorithms with their rates and the RQI proof idea (sources/18.335/lec16_reading.pdf#p1-p2; sources/18.335/course-pages.txt#lec16, #lec17).
- [pset] If $|\lambda_1|=|\lambda_2|$ but $\lambda_1\ne\lambda_2$, power iteration does not converge; recover $\lambda_{1,2}$ and $v_{1,2}$ from two successive iterates by a $2\times2$ Rayleigh-Ritz, equivalently by solving $AX=XS$ (sources/18.335/pset4.pdf#p1 P2; sources/18.335/pset4sol.pdf#p1-p2). Official solution. The identical exam problem (sources/18.335/exam11.pdf#p1 P1; sources/18.335/exam11sol.pdf#p1). Official solution.
- [exam] $|\lambda_1|=|\lambda_2|$ matters only when $\lambda_1\ne\lambda_2$: for $\lambda_2=e^{i\phi}\lambda_1$ the $q_2$ term rotates by $\phi$ each step (sources/18.335/exam10.pdf#p1 P3a; sources/18.335/exam10sol.pdf#p2). Official solution.
- [exam] Interior eigenvalue nearest $\mu$ of a large sparse Hermitian A: Lanczos on $(A-\mu I)^2$ (cheap steps, but squares the conditioning and slows convergence) vs on $(A-\mu I)^{-1}$ (fast, but each step is a solve: sparse-direct factor once, or an inner iterative solve) (sources/18.335/exam10.pdf#p1 P3b; sources/18.335/exam10sol.pdf#p2). Official solution.
- [pset] Inverse iteration's large roundoff error lies along the wanted eigenvector, so it does no harm (TB 27.5) (sources/18.335/pset4.pdf#p1 P3; sources/18.335/pset4sol.pdf#p2). Official solution.
- [pset F25] Newton's method on $(Ax-\lambda x,\ x^Tx-1)=0$, compared with RQI (sources/18.335/github-fall2025/psets/pset3.pdf#p1 P2) **[F25 only]**; [[newton-local-convergence]]. No posted solution.
- RQI rates for general and normal matrices, and max-entry normalization (sources/18.335/github-fall2025/notes/Fall_18.335_Lecture12.pdf#p2, #p5-p7) **[F25 only]**.

## Facets

- statement
- derivation
- recognition
- applications
- eigen-expansion-ratio
- rayleigh-quotient-stationary
- rayleigh-quotient-least-squares-alpha
- quadratic-eigenvalue-accuracy
- inverse-iteration-shift
- factor-once
- rqi-cubic-hermitian
- rqi-quadratic-general
- equal-modulus-failure
- ritz-from-two-iterates
- deflation
- roundoff-along-eigenvector
- shift-invert-vs-squared-operator
- normalization-choices
- iteration-as-power-method

## Miss notes

<!-- lg.py and Claude append short notes here about what went wrong in reviews. -->
