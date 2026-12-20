---
id: galerkin-cea-quasioptimality
title: Galerkin orthogonality and Cea's lemma
areas: [C6.4]
prereqs: [weak-formulation-lax-milgram]
confusable: [inf-sup-babuska-brezzi, fe-interpolation-error-estimates]
shares_idea: [conjugate-gradient, qr-least-squares, kl-decomposition, tangent-normal-cone-optimality, min-max-rayleigh]
sources: [sources/C6.4/farrell-notes.pdf#p11, sources/C6.4/farrell-notes.pdf#p12, sources/C6.4/farrell-notes.pdf#p14, sources/C6.4/farrell-notes.pdf#p15, sources/C6.4/farrell-notes.pdf#p48, sources/C6.4/farrell-notes.pdf#p49, sources/C6.4/farrell-notes.pdf#p53, sources/C6.4/farrell-notes.pdf#p54, sources/C6.4/farrell-notes.pdf#p55, sources/C6.4/farrell-notes.pdf#p56, sources/C6.4/farrell-notes.pdf#p57, sources/C6.4/farrell-notes.pdf#p59, sources/C6.4/farrell-notes.pdf#p60, sources/C6.4/farrell-notes.pdf#p72, sources/C6.4/farrell-notes.pdf#p76, sources/C6.4/farrell-notes.pdf#p85, sources/C6.4/farrell-notes.pdf#p114, sources/C6.4/farrell-notes.pdf#p115, sources/C6.4/farrell-notes.pdf#p116, sources/18.303/Lecture34.pdf#p1, sources/18.303/Lecture34.pdf#p2, sources/18.303/Lecture36.pdf#p1, sources/18.303/github-2023/lecture_notes/lecture_9.pdf#p2, sources/18.303/github-2023/lecture_notes/lecture_9.pdf#p3]
---

## Statement

The move: **discretise by restricting trial and test functions to a subspace $V_h\subset V$**, then subtract the discrete equation from the continuous one. The error is $a$-orthogonal to $V_h$ (Galerkin orthogonality), and three lines later the error is within the factor $C/\alpha$ of the best approximation in $V_h$ (Céa). In the symmetric case $u_h$ is exactly the $a$-orthogonal projection of $u$, optimal in the energy norm. Either way, **the FE error question becomes an approximation question**.

- **Def 1.3.1 (Galerkin approximation).** Find $u_h\in V_h$ with $a(u_h,v_h)=F(v_h)$ for all $v_h\in V_h$ (G). In a basis, $AU=b$ with $A_{ij}=a(\phi_j,\phi_i)$, $b_i=F(\phi_i)$ (1.5.11-1.5.13): the test function picks the row.
- **Cor 7.1.1.** Under Lax-Milgram's hypotheses, (G) is well-posed on any closed $V_h\subset V$ (coercivity and continuity restrict). Lemma 7.1.2: $a$ symmetric ⇒ $A$ symmetric. Lemma 7.1.3: $a$ coercive ⇒ $A$ positive definite ($c^\top Ac=a(v,v)\ge\alpha\|v\|^2>0$).
- **Galerkin orthogonality (7.2.4):** $a(u-u_h,v_h)=0$ for all $v_h\in V_h$.
- **Lemma 7.3.1 (Céa).** $\|u-u_h\|_V\le\frac C\alpha\min_{v_h\in V_h}\|u-v_h\|_V$ (min attained since $V_h$ is closed).
- **Symmetric case (7.4.3):** $\|u-u_h\|_a=\min_{v_h\in V_h}\|u-v_h\|_a$.

$$\boxed{a(u-u_h,v_h)=0\ \ \forall v_h\in V_h\quad\Longrightarrow\quad\|u-u_h\|_V\le\frac C\alpha\min_{v_h\in V_h}\|u-v_h\|_V}$$

Read it as: "the error is zero when viewed on our mesh" (p54). The discrete solution cannot see any error component in $V_h$, so what is left is what $V_h$ cannot represent, inflated at most by the condition number $C/\alpha$ of the form.

## Why it works

**Orthogonality.** $u$ satisfies $a(u,v)=F(v)$ for all $v\in V$, in particular for $v_h\in V_h\subset V$ (7.2.2) (this needs conformity). Subtract (7.2.3).

**Céa (§7.3), for any $v_h\in V_h$:**
$$\alpha\|u-u_h\|^2\le a(u-u_h,u-u_h)=a(u-u_h,u-v_h)+\underbrace{a(u-u_h,v_h-u_h)}_{=0,\ v_h-u_h\in V_h}\le C\|u-u_h\|\|u-v_h\|.$$
Coercivity, then insert $v_h$, then orthogonality, then continuity. Divide by $\alpha\|u-u_h\|$ and minimise over $v_h$.

**Symmetric case (§7.4).** $(V,a)$ is a Hilbert space (Thm 4.1.1) in which $C=\alpha=1$, so Céa reads $\|u-u_h\|_a\le\min\|u-v_h\|_a$, and since $u_h\in V_h$ equality holds: $u_h$ is the $a$-orthogonal projection (Fig. 7.1). Pythagoras: $\|u\|_a^2=\|u_h\|_a^2+\|u-u_h\|_a^2$.

**Symmetric case in the $V$ norm** (taught directly; the notes do not derive it): $\alpha\|u-u_h\|_V^2\le\|u-u_h\|_a^2\le\|u-v_h\|_a^2\le C\|u-v_h\|_V^2$, so the constant improves from $C/\alpha$ to $\sqrt{C/\alpha}$.

**Galerkin = Ritz (Thm 6.3.1).** For symmetric coercive problems, $u_h=\arg\min_{v_h\in V_h}J(v_h)$ and $J(u)\le J(u_h)\le J(v_h)$ (6.3.2): repeat the energy proof with $V_h$ in place of $V$. Since $J(v)-J(u)=\frac12\|v-u\|_a^2$, minimising energy over $V_h$ is minimising the energy-norm error: the same statement as (7.4.3).

## Variants and scaling up

- **A priori error bound** (§7.5): three ingredients, quasi-optimality (7.5.1) + interpolation $\min\|u-v_h\|\le\|u-I_hu\|$ (7.5.2) + elliptic regularity $u\in H^s$, give $\|u-u_h\|_{H^1}\le\frac C\alpha\cdot O(h^{s-1})$ (7.5.3), (11.0.1). The rate machinery is in [[fe-interpolation-error-estimates]] and [[aubin-nitsche-duality]].
- **A warning: advection domination** (§7.7): for $-\varepsilon\nabla^2u+b\cdot\nabla u=f$, $\frac C\alpha=\sqrt{1+K^2}\sqrt{1+\mathrm{Pe}^2}$ (7.7.7) with Péclet number $\mathrm{Pe}$ up to $10^6$-$10^8$, so the bound is useless until $h$ is tiny, and coarse-mesh Galerkin solutions oscillate. Fixes (SUPG, upwinding, Petrov-Galerkin) are beyond the course (Elman-Silvester-Wathen ch. 6).
- **A success: elasticity** (§7.6): symmetric and coercive (Korn), so Galerkin is energy-optimal on any mesh and minimises potential energy (7.6.16). (Locking, where $\sqrt{C/\alpha}$ grows with $\lambda/\mu$, is outside this course's notes; taught directly as vocab.)
- **Noncoercive problems** (§13.10): orthogonality still holds, but stability of the discrete problem is **not inherited**; assuming a discrete inf-sup constant $\tilde\gamma$, $\|u-u_h\|\le(1+C/\tilde\gamma)\inf\|u-v_h\|$ (13.10.5), sharpened in Hilbert spaces to $C/\tilde\gamma$ (Rem 13.10.2, Xu & Zikatanov 2003). Telling the coercive and noncoercive bounds apart is a core confusable ([[inf-sup-babuska-brezzi]]).
- **Variational crimes** (vocab, taught directly): if quadrature is inexact or $V_h\not\subset V$, the discrete forms differ from $a,F$ and Strang's lemma adds a consistency term $\sup_{w_h}|F(w_h)-F_h(w_h)|/\|w_h\|$. The notes flag the issue: an inexact quadrature perturbation "must be analysed for a comprehensive error analysis" (p72, fn 7).
- **Krylov methods are Galerkin methods**: CG minimises $\frac12y^\top Ay-b^\top y$ over $\mathcal K_m(A,b)$ (9.5.5), "another Ritz-Galerkin method" ([[conjugate-gradient]]). The residual-orthogonal-to-the-subspace picture is also least squares by projection ([[qr-least-squares]]) and the normal-cone condition for projection onto a subspace ([[tangent-normal-cone-optimality]]).
- **Spectral methods are Galerkin methods** (18.303, 2023 lecture 9): with basis $e_i$, $(A)_{ij}=\langle e_i,Le_j\rangle$, truncate to $n\times n$, $\hat f_i=\langle e_i,f\rangle$.
- **Galerkin eigenvalues** are Rayleigh-Ritz values, hence upper bounds by min-max ([[min-max-rayleigh]]).

## Recognition

- Any error analysis of a conforming Galerkin/FE/spectral/Krylov approximation: write orthogonality first.
- "Why is the FE solution good on any mesh?" (symmetric problems): energy-norm best approximation.
- "Why is the FE solution bad here?": $C/\alpha$ is huge (advection, near-incompressibility) or the problem is not coercive (then stability must be proved for the discrete pair).
- An approximation over a subspace where the residual is required to vanish against the subspace.

## Applications

- **Galerkin approximation and its linear system** (sources/C6.4/farrell-notes.pdf#p11, sources/C6.4/farrell-notes.pdf#p12, sources/C6.4/farrell-notes.pdf#p14, sources/C6.4/farrell-notes.pdf#p15).
- **Galerkin = energy minimisation** (Thm 6.3.1) (sources/C6.4/farrell-notes.pdf#p48, sources/C6.4/farrell-notes.pdf#p49).
- **Cor 7.1.1, Lemmas 7.1.2-7.1.3, orthogonality, Céa, energy optimality** (sources/C6.4/farrell-notes.pdf#p53, sources/C6.4/farrell-notes.pdf#p54, sources/C6.4/farrell-notes.pdf#p55, sources/C6.4/farrell-notes.pdf#p56).
- **A priori bound** (7.5.1-7.5.3) (sources/C6.4/farrell-notes.pdf#p56, sources/C6.4/farrell-notes.pdf#p57); restated as (11.0.1) (sources/C6.4/farrell-notes.pdf#p85).
- **Advection-dominated warning** (sources/C6.4/farrell-notes.pdf#p59, sources/C6.4/farrell-notes.pdf#p60).
- **CG as Ritz-Galerkin** (sources/C6.4/farrell-notes.pdf#p76).
- **Noncoercive quasi-optimality** (Thm 13.10.1, Rem 13.10.2) (sources/C6.4/farrell-notes.pdf#p114, sources/C6.4/farrell-notes.pdf#p115, sources/C6.4/farrell-notes.pdf#p116).
- **18.303**: Galerkin with $\phi=b_m$, $A_{mn}=\langle b_m,b_n\rangle_A$, $f_n=\langle b_n,f\rangle$, residual orthogonal to $\tilde V$, error $A$-orthogonal so $\tilde u$ minimises $\|\tilde u-u\|_A$, Hermitian/definite structure preserved (sources/18.303/Lecture34.pdf#p1, sources/18.303/Lecture34.pdf#p2); convergence sketch via coercivity, projection optimality, then a Lagrange interpolant, with the remark that this gives only first order for P1 though the observed error is "typically second-order" (sources/18.303/Lecture36.pdf#p1). Fourier-Galerkin (sources/18.303/github-2023/lecture_notes/lecture_9.pdf#p2, sources/18.303/github-2023/lecture_notes/lecture_9.pdf#p3).
- **Worked example** (taught directly): $-u''=1$ on $(0,1)$, $u(0)=u(1)=0$, so $u=\frac{x(1-x)}2$. P1 with one interior node at $x=\frac12$ ($h=\frac12$): $A=\frac2h=4$, $b=\int\phi=h=\frac12$, so $U=\frac18=u(\frac12)$: nodally exact (in 1D the Green's function $\min(x,t)(1-\max(x,t))$ for a node $t$ lies in $V_h$, so $e(t)=a(e,G_t)=0$ by orthogonality). Energies: $\|u\|_a^2=\int(\frac12-x)^2=\frac1{12}$, $\|u_h\|_a^2=2\cdot\frac12\cdot(\frac14)^2=\frac1{16}$, so by Pythagoras $\|u-u_h\|_a^2=\frac1{12}-\frac1{16}=\frac1{48}$, which matches $\frac{h^2}{12}$ at $h=\frac12$.

## Facets

- statement
- derivation
- recognition
- applications
- galerkin-definition-and-matrix
- row-is-test-function
- coercivity-inherited-by-subspace
- spd-stiffness
- galerkin-orthogonality
- cea-proof
- constant-C-over-alpha
- energy-norm-best-approximation
- pythagoras-energy
- sqrt-C-over-alpha-symmetric
- ritz-energy-minimisation
- a-priori-bound-assembly
- peclet-blows-up-constant
- noncoercive-1-plus-C-over-gamma
- strang-consistency-term
- cg-as-galerkin
- spectral-galerkin
- nodal-exactness-1d

## Miss notes

<!-- lg.py and Claude append short notes here about what went wrong in reviews. -->
