---
id: newton-krylov-jfnk
title: Newton-Krylov (Jacobian-free Newton-Krylov)
areas: [nonlinear-solvers]
prereqs: [inexact-newton-forcing, gmres, preconditioning, krylov-polynomial-argument]
confusable: [anderson-acceleration]
shares_idea: [approximate-jacobian-newton, adjoint-method, adjoint-hessian-action, conjugate-gradient, multigrid-two-grid, fft-dft]
sources: [sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh1.ipynb#cell23, sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh1.ipynb#cell32, sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh3.ipynb#cell5, sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh3.ipynb#cell7, sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh3.ipynb#cell8, sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh3.ipynb#cell10, sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh3.ipynb#cell12, sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh3.ipynb#cell14, sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh3.ipynb#cell17, sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh3.ipynb#cell20, sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh3.ipynb#cell21, sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh3.ipynb#cell25, sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh3.ipynb#cell29, sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh3.ipynb#cell31, sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh3.ipynb#cell37, sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh3.ipynb#cell40, sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh3.ipynb#cell43, sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh3.ipynb#cell45, sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh3.ipynb#cell48, sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh3.ipynb#cell52, sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh3s.ipynb#cell18, sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh3s.ipynb#cell20, sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh3s.ipynb#cell28, sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh3s.ipynb#cell36, sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh3s.ipynb#cell49, sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh3s.ipynb#cell54, sources/nonlinear-solvers/SIAMFANLEquations/src/Tools/NewtonKrylov_Tools.jl#dirder, sources/nonlinear-solvers/SIAMFANLEquations/src/Solvers/nsoli.jl, sources/nonlinear-solvers/SIAMFANLEquations/src/Solvers/ptcsoli.jl, arXiv:2507.11746]
---

## Statement

The move: **compute the inexact Newton step with a Krylov solver and never form the Jacobian.** Run GMRES on $F'(x)s=-F(x)$ from $s=0$ and stop it by the inexact Newton condition. Each GMRES iteration needs one Jacobian-vector product, and that product is one extra evaluation of $F$ by a scaled forward difference. Precondition from the right (ideally with a fast solver for the highest-order term of the PDE) so the inner iteration counts stay small, and the residual GMRES sees is still the one the nonlinear theory needs.

Kelley's Newton-GMRES (`nsoli`), §3.1-3.4:
- **Inner iteration** = GMRES on $F'(x_n)s=-F(x_n)$ with $s_0=0$; stop when $\|F'(x_n)s+F(x_n)\|\le\eta_n\|F(x_n)\|$ ([[inexact-newton-forcing]]). The $k$-th GMRES iterate minimises $\|b-As\|$ over $\mathcal K_k=\mathrm{span}(r_0,Ar_0,\dots,A^{k-1}r_0)$, so $\|r_k\|=\min_{p\in\mathcal P_k}\|p(A)r_0\|$, $\mathcal P_k$ = residual polynomials ($p(0)=1$).
- **Theorem 3.1.** If $A=V\Lambda V^{-1}$ is nonsingular and diagonalizable, then for every $\bar p_k\in\mathcal P_k$: $\|r_k\|/\|r_0\|\le\kappa_2(V)\max_{z\in\sigma(A)}|\bar p_k(z)|$.
- **Jacobian-vector product** (§3.4.1):
$$\boxed{D_hF(x:w)=\|w\|\,\frac{F(x+h\,w/\|w\|)-F(x)}{h}=F'(x)w+O(h\|w\|)+O\!\Big(\frac{\epsilon_F}{h}\|w\|\Big),\qquad h\approx\sqrt{\epsilon_F}}$$
($D_hF(x:0)=0$; the error orders are taught directly.)
- **Right preconditioning**: solve $F'(x)Py=-F(x)$ by GMRES, set $s=Py$. The residual GMRES minimises is $F'(x)s+F(x)$, the unpreconditioned linear residual, so the inexact Newton condition and Theorem 1.4 apply unchanged.

Read it as: GMRES's objective *is* the inexact Newton residual, so "stop GMRES" and "accept the inexact step" are the same test. Everything the method needs from the Jacobian is its action on Krylov vectors, and a finite difference of $F$ supplies that action with an error that is just more inexactness.

## Why it works

1. **Why $s_0=0$** (§3.2): no prior knowledge of the direction, and in the local phase the step is small.
2. **GMRES = inexact Newton condition.** With $A=F'(x)$, $b=-F(x)$, $s_0=0$: $r_0=-F(x)$ and $r_k=b-As_k=-(F'(x)s_k+F(x))$, so $\|r_k\|\le\eta\|r_0\|$ is literally the inexact Newton condition. GMRES gives $\|r_k\|$ for free from its least-squares problem, so the test costs nothing extra.
3. **Theorem 3.1 proof.** $r_k=p_k(A)r_0$ with $p_k$ optimal, so $\|r_k\|\le\|\bar p_k(A)r_0\|\le\|V\|\|\bar p_k(\Lambda)\|\|V^{-1}\|\|r_0\|=\kappa_2(V)\max_{z\in\sigma(A)}|\bar p_k(z)|\,\|r_0\|$ ([[krylov-polynomial-argument]]). Clustered eigenvalues make some low-degree $\bar p_k$ small on the whole spectrum.
4. **The difference product** (taught directly). Let $v=w/\|w\|$. Taylor with Lipschitz $F'$: $F(x+hv)=F(x)+hF'(x)v+O(\gamma h^2)$. If $F$ is computed with absolute error $\epsilon_F$, the quotient picks up $O(\epsilon_F/h)$. Multiply by $\|w\|$. Balancing $h$ against $\epsilon_F/h$ gives $h\sim\sqrt{\epsilon_F}$ and a relative error $O(\sqrt{\epsilon_F})$ in each product. Scaling $w$ to unit length first is what makes one fixed $h$ perturb the right bits whatever the size of the Krylov vector.
5. **That error is harmless.** Each product is $F'(x)w$ plus a relative $O(\sqrt{\epsilon_F})$ error, i.e. GMRES runs on a perturbed Jacobian $F'+\Delta$ with $\|\Delta\|=O(\sqrt{\epsilon_F})$. By Theorem 1.2 / Corollary 1.3 of [[approximate-jacobian-newton]] that changes nothing visible until stagnation. Kelley: there is rarely any gain from an analytic Jacobian-vector product; if the iteration stagnates, first reduce the forcing term (§3.2).
6. **Right vs left preconditioning** (taught directly from §3.4.2's argument). Right: $F'(x)P y+F(x)$ is the true residual of $s=Py$ (identity). Left: GMRES stops when $\|P(F's+F)\|\le\eta\|PF\|$. Since $\|F's+F\|\le\|P^{-1}\|\|P(F's+F)\|\le\|P^{-1}\|\eta\|P\|\|F\|$, you only get the unpreconditioned condition with forcing term $\kappa(P)\eta$, which may exceed 1. So the step can fail the condition the convergence theory and the line search rely on.
7. **Nonlinear preconditioning** (§3.4.2). Left: apply Newton to $F_P(x)=PF(x)$; the Newton equation is $PF'(x)d=-PF(x)$ (the left-preconditioned linear system), and the line search now works on $\|PF\|$, so it is self-consistent. Right: $x=Py$, $F_P(y)=F(Py)$, Newton equation $F'(Py)P\tilde d=-F(Py)$, exactly the right-preconditioned linear system: the same iteration as linear right preconditioning.
8. **Cost model.** One outer iteration costs (number of GMRES iterations) Jacobian-vector products, each one $F$-evaluation, plus orthogonalization $O(k^2N)$ for $k$ GMRES iterations. Storage is $k+1$ vectors (GMRES($m$): $m+1$).

**Worked example (Kelley's, §3.2.1).** $A$ diagonalizable with $\kappa(V)=100$ and all eigenvalues in the disk of radius $0.1$ about $1$. Take $\bar p_k(z)=(1-z)^k$: $|\bar p_k|\le0.1^k$ on the spectrum, so $\|r_k\|/\|r_0\|\le100\cdot0.1^k=0.1^{k-2}$. Forcing term $\eta=0.1$ needs at most $k=3$ inner iterations; a reduction of $10^{-5}$ needs $k=7$. A difference product by hand (computed here): $F(x)=(x_1^2,\ x_1x_2)$ at $x=(1,2)$, $w=e_1$: $F'(x)w=(2,2)$, and $D_hF(x:w)=\big(((1+h)^2-1)/h,\ (2(1+h)-2)/h\big)=(2+h,\ 2)$, error $h$, as predicted.

## Variants and scaling up

- **Preconditioners** (§3.3.1): a fast solver for the high-order term with the correct boundary conditions (FFT Poisson solver, one multigrid cycle, [[multigrid-two-grid]], [[fft-dft]]); domain decomposition (mesh-independent conditioning when done well); algebraic (ILU, AMG); a banded approximation built from Jacobian-vector products and sparse differencing (BH86). Physics-based preconditioning is the JFNK community's name for the first family.
- **Low-storage inner solvers** (§3.2.2, §3.7.4): GMRES($m$) restarts (storage $m+1$ vectors, no convergence theory, failure shows up as stagnation); BiCGSTAB has fixed storage but two products per iteration and can break down (division by zero, intrinsic to the method); CGNR/CGNE need transpose products, which have no matrix-free difference approximation, and square the condition number.
- **Loss of orthogonality** (§3.6.2): GMRES's free residual estimate can be falsely small, so the inner solver reports success on a useless step; cure: classical Gram-Schmidt twice (also what Trilinos does). **Inner failure** (§3.6.1): if the limit on linear iterations is hit, return the step with a warning; the outer iteration usually still progresses.
- **Mesh independence** (§3.9 project): nonlinear iteration counts are usually mesh-independent for good discretizations (ABPR86); linear counts are mesh-independent only if the preconditioner turns the operator into identity plus compact (an integral equation). See [[affine-invariant-newton]] for why the nonlinear part holds.
- **Ψtc with Krylov**: the product becomes $(\delta^{-1}V+F'(x))v$, right preconditioning only, small forcing early ([[pseudo-transient-continuation]]).
- **Krylov directions recycled across outer steps** (nlTGCR, Saad's review §7) and the "local inverse" $B=V_j(JV_j)^\dagger$ that one GMRES solve defines (Saad eq. 122): an inexact Newton step forgets its Krylov information, while quasi-Newton / Anderson methods carry it forward (from paper).
- **Optimization twin: Newton-CG** with Hessian-vector products; in PDE-constrained optimization each product is an incremental forward plus adjoint solve ([[adjoint-hessian-action]]). **No matrix-free transpose from differences**: reverse-mode AD / adjoints supply $F'(x)^Tv$, and the same Krylov machinery then solves adjoint systems ([[adjoint-method]]).
- The name "Jacobian-free Newton-Krylov" is Knoll and Keyes's (J. Comput. Phys. 193, 2004); Kelley writes Newton-Krylov / Newton-GMRES (taught directly). Production codes: PETSc SNES, Trilinos NOX, KINSOL, NITSOL (§1.8).

## Recognition

- Large sparse or matrix-free $F$ (discretized PDE, integral equation, a simulator you can only call): Newton-Krylov is the default, Kelley calls it the solver of choice for large problems.
- "I can evaluate $F$ but not $F'$" with a good preconditioner available: Newton-Krylov; without derivatives or a preconditioner: consider [[anderson-acceleration]].
- An elliptic PDE whose highest-order term is linear with a fast solver: precondition with that solver, from the right.
- Line search struggles only when you switched to left preconditioning: the inexact condition is not being enforced on the true residual.
- Iteration counts reported as Jacobian-vector products (or $F$-evaluations), not outer iterations.

## Applications

- **Newton iterative methods, inner / outer iteration** (sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh3.ipynb#cell5).
- **Krylov subspaces, $s_0=0$, GMRES as minimal residual, residual polynomials, Theorem 3.1 and the $0.1^{k-2}$ example** (sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh3.ipynb#cell7, sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh3.ipynb#cell8; [[gmres]]).
- **CG, CGNR/CGNE, BiCGSTAB breakdown, GMRES($m$) first choice** (sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh3.ipynb#cell10; [[conjugate-gradient]]).
- **Left, right, two-sided preconditioning; preconditioner families** (sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh3.ipynb#cell12, sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh3.ipynb#cell14; [[preconditioning]]).
- **Forward-difference directional derivative $D_hF(x:w)$** (sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh3.ipynb#cell17); in code `dirder` uses increment $dx/\|v\|$ with $dx=10^{-7}$ (sources/nonlinear-solvers/SIAMFANLEquations/src/Tools/NewtonKrylov_Tools.jl#dirder).
- **Left vs right, nonlinear left / right preconditioning** (sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh3.ipynb#cell20, sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh3.ipynb#cell21); experiment, Fig 3.3: EW with $\eta_{max}=0.9$ and linear left preconditioning sits in the line search early, nonlinear left preconditioning ("Left-NL", `hardleft!`) converges fast (sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh3.ipynb#cell40, sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh3s.ipynb#cell36).
- **Convection-diffusion $-\nabla^2u+20u(u_x+u_y)=f$, $31^2$ grid, FFT fast Poisson preconditioner `fish2d`**: unpreconditioned Newton-GMRES almost twice as fast as sparse-direct `nsol`, right preconditioning almost twice again (sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh3.ipynb#cell37, sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh3s.ipynb#cell28).
- **H-equation (identity plus compact): Newton-GMRES over 40 times faster than the best direct variant**; about one GMRES iteration per Newton step, so single-precision Krylov storage gains nothing (orthogonalization $k^2N$ vs $O(kN\log N)$ for $F$) (sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh3s.ipynb#cell18, sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh3s.ipynb#cell20).
- **Low-storage experiment**: GMRES(2) on unpreconditioned convection-diffusion misses the inexact Newton condition five times and costs extra iterations (sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh3.ipynb#cell48, sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh3.ipynb#cell52).
- **Failure modes: inner iteration limit, loss of orthogonality, CGS twice** (sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh3.ipynb#cell29, sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh3.ipynb#cell31).
- **Ψtc with Krylov: $\delta$-aware preconditioner $(D_2+\delta^{-1}I)^{-1}$ vs $D_2^{-1}$; left preconditioning lands on the wrong stable state** (sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh3.ipynb#cell25, sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh3.ipynb#cell43, sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh3.ipynb#cell45); on the 1-D beam the Krylov version costs over twice the direct one, because the preconditioner is itself a tridiagonal solve (sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh3s.ipynb#cell49; `ptcsoli`: sources/nonlinear-solvers/SIAMFANLEquations/src/Solvers/ptcsoli.jl).
- **Mesh-independence project** (sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh3s.ipynb#cell54) [project, no official solution].
- **Choosing a solver** (direct + difference Jacobian for small $N$; Newton-Krylov or Anderson when only products are available) and production libraries (sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh1.ipynb#cell32); natural-direction differencing is why Newton-Krylov is robust far from a root (sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh1.ipynb#cell23).
- **GMRES as a local inverse and nlTGCR** (arXiv:2507.11746 §5.1, §7) (from paper).

Note (errata): §3.2 writes the Krylov iterate as $x_0+\sum_{j=0}^{k-1}\gamma_kA^kr_0$; it should be $\gamma_jA^j$. The proof of Theorem 3.1 writes $\|F\|$ for $\|V\|$. §3.2.1 says "see section 3.2" for preconditioning (it is §3.3); §3.4.2 says left preconditioning is revisited "in section 3.6" (it is §3.7.2) and Ψtc preconditioning "in section 3.4" (it is §3.5). The heading "Section 3.6.4 Low Storage Methods" is §3.7.4. §3.3 writes "$AP$ or $AP$" for "$PA$ or $AP$".

## Facets

- statement
- derivation
- recognition
- applications
- matrix-free
- jvp-forward-difference
- increment-scaling-unit-direction
- fd-error-as-inexactness
- zero-initial-step
- inner-stop-equals-inexact-condition
- gmres-residual-polynomial-bound
- right-vs-left-preconditioning
- left-preconditioning-kappa-P-loss
- nonlinear-preconditioning
- high-order-term-preconditioner
- preconditioner-families (vocab)
- mesh-independence
- restart-storage
- bicgstab-breakdown
- no-matrix-free-transpose
- loss-of-orthogonality-cgs2
- cost-in-jvps
- inner-failure-handling
- ptc-krylov
- newton-cg-optimization-twin (vocab)

## Miss notes

<!-- lg.py and Claude append short notes here about what went wrong in reviews. -->
