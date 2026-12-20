---
id: aubin-nitsche-duality
title: Duality arguments: Aubin-Nitsche and error in a weaker norm
areas: [C6.4]
prereqs: [galerkin-cea-quasioptimality, fe-interpolation-error-estimates]
confusable: [fe-interpolation-error-estimates]
shares_idea: [adjoint-method, riesz-map-dual-space]
sources: [sources/C6.4/farrell-notes.pdf#p88, sources/C6.4/farrell-notes.pdf#p89, sources/C6.4/farrell-notes.pdf#p90, sources/C6.4/farrell-notes.pdf#p91, sources/C6.4/farrell-notes.pdf#p20, sources/18.303/Lecture36.pdf#p1]
---

## Statement

The move: **to get a better rate in a weaker norm ($L^2$, or a functional of interest), pose the dual problem whose data is the error itself, and test it with the error.** The error functional $e^*(v)=(u-u_h,v)_{L^2}$ is an element of $H^{-1}=(H^1_0)^*$, so it is legitimate data for an auxiliary problem. Galerkin orthogonality then lets you replace the dual solution $w$ by $w-I_hw$, and the regularity of $w$ pays one extra power of $h$.

Setting (Farrell §11.5, p88-90): $a(u,v)=\int_\Omega\nabla u\cdot\nabla v$ on $H^1_0(\Omega)$, $\Omega$ $C^\infty$-smooth, linear Lagrange elements. Let $e=u-u_h$. The energy estimate is $\|u-u_h\|_{H^1}\le CD\alpha^{-1}h|u|_{H^2}$ (11.5.4). The dual problem is
$$\text{find } w\in H^1_0:\quad a(w,v)=e^*(v)=(e,v)_{L^2}\quad\forall v\in H^1_0\qquad(11.5.5\text{-}6),$$
i.e. $w$ is the $H^1_0$-Riesz representative of $e^*$ (see [[riesz-map-dual-space]]). Elliptic regularity (Thm 11.4.1) gives $|w|_{H^2}\le c\|e\|_{L^2}$ (11.5.7). Then
$$\boxed{\|u-u_h\|^2_{L^2}=a(w,e)=a(e,\,w-I_hw)\ \Rightarrow\ \|u-u_h\|_{L^2}\le C'h^2|u|_{H^2}}\quad(11.5.8)$$
and in general ($u\in H^{p+1}$, degree-$p$ Lagrange): $O(h^p)$ in $H^1$ and $O(h^{p+1})$ in $L^2$ (p90). "The weaker the norm, the better the convergence" (p91).

Read it as: the interpolant gets $h^{p+1}$ in $L^2$ for free (Thm 11.5.1), but the Galerkin solution is only known to be the best approximation in the *energy* norm; the dual problem converts "small energy error" into "small $L^2$ error" by writing $\|e\|^2$ as the energy pairing of $e$ with something smooth.

## Why it works

Step by step (the chain of p90, with each justification).
1. $\|e\|^2_{L^2}=(e,e)=e^*(e)$: this is the definition (11.5.5) with $v=e$.
2. $e^*(e)=a(w,e)$: take $v=e\in H^1_0$ in the dual problem (11.5.6).
3. $a(w,e)=a(e,w)$: **symmetry** of $a$ (the notes use it here; for nonsymmetric $a$ see Variants).
4. $a(e,w)=a(e,w-I_hw)$: Galerkin orthogonality ([[galerkin-cea-quasioptimality]]) says $a(e,w_h)=0$ for every $w_h\in V_h$, in particular $w_h=I_hw$. This is the step that makes the discrete space invisible: we may subtract any $V_h$ element from $w$.
5. $\le C\|e\|_{H^1}\|w-I_hw\|_{H^1}$: continuity of $a$.
6. $\le C\|e\|_{H^1}\,Dh\,|w|_{H^2}$: interpolation estimate (11.3.1) with $p=1$ ([[fe-interpolation-error-estimates]]).
7. $\le C\|e\|_{H^1}\,Dh\,c\,\|e\|_{L^2}$: dual regularity (11.5.7).
8. Divide by $\|e\|_{L^2}$: $\|e\|_{L^2}\le CDc\,h\,\|e\|_{H^1}$. Insert the energy estimate (11.5.4): $\|e\|_{L^2}\le C'h^2|u|_{H^2}$.

Where the extra $h$ comes from, in one line: step 6 gives one power of $h$ from interpolating $w$, and the other power was already inside $\|e\|_{H^1}$. Both factors in $a(e,w-I_hw)$ are small, which is why the energy norm of the *product* is second order. The loss mode is step 7: it needs the dual solution to be in $H^2$.

**Worked example** (taught directly). 1D, $-u''=f$ on $(0,1)$, $u(0)=u(1)=0$, P1 elements. The Green's function $G(x,\xi)$ is piecewise linear in $x$ with a kink only at $\xi$, so for a node $\xi=x_i$ it lies in $V_h$, and $u(x_i)-u_h(x_i)=a(u-u_h,G(\cdot,x_i))=0$: the Galerkin solution is nodally exact, $u_h=I_hu$. Hence $\|u-u_h\|_{L^2}=\|u-I_hu\|_{L^2}\le(h/\pi)^2\|u''\|$, which is $O(h^2)$: the duality argument is sharp here and the $L^2$ rate is one better than the $H^1$ rate $O(h)$ of $|u-I_hu|_{H^1}\le(h/\pi)|u|_{H^2}$.

## Variants and scaling up

- **Nonsymmetric $a$** (taught directly): replace step 3. Define the dual by swapping the slots, $a(v,w)=(e,v)\ \forall v$ (the adjoint problem: for $-u''+bu'+cu=f$ it is $-w''-(bw)'+cw=e$). Then $\|e\|^2=a(e,w)$ directly, and Galerkin orthogonality (which is in the *first* slot being the error, any $w_h$ in the second) gives $a(e,w-I_hw)$ as before. The needed regularity is for the adjoint problem.
- **Goal-oriented / output functionals** (taught directly): for a linear output $J(u)=(g,u)$ take dual data $g$. Then $J(u)-J(u_h)=a(e,z-I_hz)$, bounded by $C\|e\|_{H^1}\|z-I_hz\|_{H^1}=O(h^{2p})$: outputs converge at twice the energy rate when the dual solution is regular. Eigenvalues of Galerkin eigenproblems converge at $h^{2p}$ by the same trick (Farrell A.2 only cites Boffi).
- **A posteriori by duality** (taught directly; the idea behind dual-weighted residuals): with $R(u_h)=f+u_h''$ the elementwise residual, $\|e\|^2=\sum_K\int_KR(u_h)(w-I_hw)$ once $w$ is the dual solution, so $\|e\|\le K_0(\sum_Kh_K^4\|R(u_h)\|^2_{L^2(K)})^{1/2}$ in 1D P1; equidistributing the terms drives adaptive refinement. This is exactly the adjoint-equation machinery of [[adjoint-method]]: a dual PDE with the error (or output) functional as data.
- **Fails with re-entrant corners:** step 7 needs $H^2$-regularity of the dual solution; on the L-shape the $L^2$ gain is lost or reduced ([[fe-interpolation-error-estimates]], elliptic regularity).
- **Same structure, other fields:** the dual problem is a Riesz representer of an error functional ([[riesz-map-dual-space]]), which is why a $V^*$-norm residual is equivalent to the error while a pointwise strong-form residual is not.

## Recognition

- You have an $H^1$ (energy) estimate and need an $L^2$ (or point, or output) estimate that is one order better.
- The quantity of interest is a linear functional of the solution: make it the data of the dual problem.
- "Why is the observed $L^2$ rate $h^2$ when the a priori bound says $h$?" (the 18.303 observation: bounding by the interpolant gives only first order for first-order elements though the error is "typically second-order").
- A bound has the form $a(e,\text{something})$ and Galerkin orthogonality is available to subtract an element of $V_h$.

## Applications

- **P1 Poisson in $L^2$**: $\|u-u_h\|_{L^2}\le C'h^2|u|_{H^2}$ (11.5.8); general degree: $O(h^p)$ in $H^1$, $O(h^{p+1})$ in $L^2$ (sources/C6.4/farrell-notes.pdf#p89, sources/C6.4/farrell-notes.pdf#p90).
- **Interpolant vs Galerkin**: Thm 11.5.1 ($\|u-I_hu\|_{L^2}\le Dh^{p+1}|u|_{H^{p+1}}$) concerns only interpolation, "this gap may be addressed using the Aubin-Nitsche duality argument" (sources/C6.4/farrell-notes.pdf#p89).
- **Dual data is an $H^{-1}$ element**: $e^*\in H^{-1}=(H^1_0)^*$ and $w$ is its Riesz representative (sources/C6.4/farrell-notes.pdf#p89, sources/C6.4/farrell-notes.pdf#p20).
- **18.303**: the first-order bound for first-order elements versus the "typically second-order" error is the motivation (sources/18.303/Lecture36.pdf#p1).
- **1D nodal exactness** (taught directly), above.
- **Output and eigenvalue superconvergence, DWR a posteriori estimates, parabolic Ritz-projection $L^2$ bounds** (taught directly; the last two are from Suli's notes, not local).
- **Adjoint methods** ([[adjoint-method]]): the dual PDE with output data is the adjoint solve; for self-adjoint problems the adjoint equals the forward one.

## Facets

- statement
- derivation
- recognition
- applications
- dual-problem-with-error-data
- test-dual-with-error
- orthogonality-subtract-interpolant
- dual-regularity
- extra-power-of-h
- adjoint-form-if-nonsymmetric
- error-representation-dwr
- adaptive-equidistribution
- output-superconvergence
- nodal-exactness-1d

## Miss notes

<!-- lg.py and Claude append short notes here about what went wrong in reviews. -->
