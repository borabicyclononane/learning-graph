---
id: eigenvalue-perturbation-hellmann-feynman
title: First-order eigenvalue perturbation and Hellmann-Feynman
areas: [18.303]
prereqs: [pde-operators-as-linear-algebra, min-max-rayleigh]
confusable: []
shares_idea: [adjoint-method, edge-of-stability-central-flows, dispersion-group-velocity, eigenvalue-perturbation-nonnormality]
sources: [sources/18.303/Lecture33.pdf#p1, sources/18.303/midtermsol.pdf#p1, sources/18.303/slow_wave.pdf#p3, sources/18.303/waveguide.pdf#p1, sources/18.335/github-spring19/notes/adjoint/eigenvalue-adjoint.pdf#p1, sources/18.335/github-spring19/notes/adjoint/eigenvalue-adjoint.pdf#p2]
---

## Statement

The move: for a self-adjoint eigenproblem $\hat Au=\lambda u$ that is perturbed, or depends on a parameter $p$, get the change of the eigenvalue **from the unperturbed eigenvector alone**:
$$\boxed{\delta\lambda\approx\frac{\langle u,\delta\hat A\,u\rangle}{\langle u,u\rangle},\qquad\frac{d\lambda}{dp}=\frac{\langle u,\frac{\partial\hat A}{\partial p}u\rangle}{\langle u,u\rangle}\ \ (\text{Hellmann-Feynman})}$$
The change in $u$ drops out because $\hat A-\lambda$ is self-adjoint and annihilates $u$: the Rayleigh quotient is stationary at eigenvectors. 18.303 (ses33) uses it for losses in slightly non-Hermitian (dissipative) wave problems and to show that group velocity $d\omega/dk$ is a ratio of energy flux to energy density, an "energy velocity" (sources/18.303/Lecture33.pdf#p1, a three-sentence summary; there is no handout).

Read it as: to first order, an eigenvalue moves by the perturbation averaged over its own mode.

Builds on: [[min-max-rayleigh]] (stationarity of $R\{u\}=\langle u,\hat Au\rangle/\langle u,u\rangle$ at eigenvectors) and [[pde-operators-as-linear-algebra]] (self-adjointness lets $\hat A-\lambda$ move across the inner product). It is the self-adjoint special case of the [[adjoint-method]]: the adjoint solution is the eigenvector itself, so no adjoint solve is needed.

## Why it works

Derivation (taught directly; the course gives only the summary). Differentiate $\hat Au=\lambda u$ in $p$: $\partial_p\hat A\,u+\hat A\,\partial_pu=\partial_p\lambda\,u+\lambda\,\partial_pu$. Pair with $u$:
$$\langle u,\partial_p\hat A\,u\rangle+\langle u,(\hat A-\lambda)\partial_pu\rangle=\partial_p\lambda\,\langle u,u\rangle,$$
and $\langle u,(\hat A-\lambda)\partial_pu\rangle=\langle(\hat A-\lambda)u,\partial_pu\rangle=0$ since $\hat A$ is self-adjoint and $\lambda$ real. Equivalently, $R\{u+\delta u\}=\lambda+O(\|\delta u\|^2)$, so a first-order error in $u$ costs only second order in $\lambda$. Generalized problems $A x=\lambda Bx$ ($A,B$ self-adjoint, $B>0$): $\frac{d\lambda}{dp}=\frac{x\cdot(\partial_pA-\lambda\,\partial_pB)x}{x\cdot Bx}$ (sources/18.335/github-spring19/notes/adjoint/eigenvalue-adjoint.pdf#p2, eq. (3) with $K=1$).

**Worked example** (taught directly): group velocity of a waveguide mode. In the slow-wave convention $\hat A_k=c^2(-\partial_x^2+k^2)$, $\langle u,v\rangle=\int\bar uv/c^2$, $\hat A_ku_k=\omega^2u_k$ (sources/18.303/slow_wave.pdf#p3), $\partial_k\hat A_k=2kc^2$, so
$$\frac{d\omega^2}{dk}=\frac{\int\bar u_k\,2kc^2u_k/c^2}{\int|u_k|^2/c^2}\ \Rightarrow\ v_g=\frac{d\omega}{dk}=\frac k\omega\,\frac{\int|u_k|^2dx}{\int|u_k|^2/c^2\,dx}.$$
Check on the hollow tube ($c=1$, $\omega=\sqrt{(n\pi/L)^2+k^2}$, sources/18.303/waveguide.pdf#p1): $v_g=k/\omega$, exactly $d\omega/dk$. For a guided mode the second factor is a mode-weighted average of $c^2$, so $v_g$ is set by where the mode's energy sits.

## Variants and scaling up

- **Loss rate** (taught directly, ses33's first application): perturb the Hermitian $i\hat D$ of a wave equation ([[wave-equation-energy]]) by a small absorption, $\hat D\to\hat D-\sigma$. Then $\delta\omega=\langle W,-i\sigma W\rangle/\langle W,W\rangle$, so $\mathrm{Im}\,\omega\approx-\langle W,\sigma W\rangle/\langle W,W\rangle$: the decay rate is the absorption averaged over the mode.
- **Exact cousin** (midterm P3(b) [exam, official solution]): for the lossy $\hat D_\sigma=\hat D-\sigma$, $\mathrm{Re}\,\lambda_n=-(\mathbf w_n,\sigma\mathbf w_n)/(\mathbf w_n,\mathbf w_n)$ exactly, by pairing the eigen-equation with $\mathbf w_n$ (sources/18.303/midtermsol.pdf#p1).
- **Energy velocity**: the identity $v_g$ = (energy flux)/(energy density) is stated in ses33 (Lecture33.pdf#p1); the full computation is not in the local sources (optional depth: Joannopoulos, Johnson, Winn & Meade, *Photonic Crystals*, perturbation-theory chapter; not local). The worked example above is the scalar-wave version of the $d\omega/dk$ half.
- **Degenerate eigenvalues** (vocab): for a $K$-fold $\lambda$ the gradient is undefined; the directional derivatives are the eigenvalues of the $K\times K$ Hermitian matrix $C_{kk'}=x^{(k)}\cdot(\frac{dA}{d\epsilon}-\lambda\frac{dB}{d\epsilon})x^{(k')}$ (degenerate perturbation theory) (sources/18.335/github-spring19/notes/adjoint/eigenvalue-adjoint.pdf#p1-p2).
- **Non-self-adjoint** $\hat A$: the formula needs left and right eigenvectors, $\delta\lambda=\langle\ell,\delta\hat A\,u\rangle/\langle\ell,u\rangle$, and can be badly conditioned ([[eigenvalue-perturbation-nonnormality]]; taught directly).

## Recognition

- "How does this eigenvalue / frequency / energy level change if I tweak the medium / parameter?" with a self-adjoint operator: average the perturbation over the mode.
- A derivative of an eigenvalue in an optimization loop (sharpness, band edges, eigenfrequency design): Hellmann-Feynman, or the adjoint method if not self-adjoint.
- "Compute $d\omega/dk$" without solving for $\omega(k)$ explicitly.

## Applications

- **Losses in slightly dissipative wave problems** and **group velocity as energy velocity** (sources/18.303/Lecture33.pdf#p1).
- **Midterm P3(b)** exact Rayleigh-type formula for $\mathrm{Re}\,\lambda_n$ (sources/18.303/midtermsol.pdf#p1).
- **Sharpness gradient** in edge-of-stability and central-flow analyses: $\nabla_\theta\lambda_{max}(\nabla^2L)=\nabla^3L[v,v]$ for the top Hessian eigenvector $v$ ([[edge-of-stability-central-flows]]; taught directly).
- **Eigenvalue adjoints in 18.335**: the same formula, and the degenerate $K\times K$ generalization for max-min eigenvalue design (sources/18.335/github-spring19/notes/adjoint/eigenvalue-adjoint.pdf#p1-p2; [[adjoint-method]]).

## Facets

- statement
- derivation
- recognition
- applications
- first-order-shift
- hellmann-feynman
- rayleigh-stationarity
- generalized-eigenproblem-form
- loss-rate-from-perturbation
- group-velocity-as-energy-velocity
- degenerate-case-vocab

## Miss notes

<!-- lg.py and Claude append short notes here about what went wrong in reviews. -->
