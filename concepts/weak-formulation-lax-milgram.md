---
id: weak-formulation-lax-milgram
title: Weak formulation and the Lax-Milgram theorem
areas: [C6.4]
prereqs: [sobolev-weak-derivatives, riesz-map-dual-space, contraction-mapping, pde-operators-as-linear-algebra]
confusable: [inf-sup-babuska-brezzi]
shares_idea: [integration-by-parts-trick, kl-decomposition, descent-lemma-rate-hierarchy, existence-coercivity-weierstrass, pinn-residual-training]
sources: [sources/C6.4/farrell-notes.pdf#p8, sources/C6.4/farrell-notes.pdf#p9, sources/C6.4/farrell-notes.pdf#p10, sources/C6.4/farrell-notes.pdf#p11, sources/C6.4/farrell-notes.pdf#p33, sources/C6.4/farrell-notes.pdf#p34, sources/C6.4/farrell-notes.pdf#p35, sources/C6.4/farrell-notes.pdf#p36, sources/C6.4/farrell-notes.pdf#p37, sources/C6.4/farrell-notes.pdf#p39, sources/C6.4/farrell-notes.pdf#p40, sources/C6.4/farrell-notes.pdf#p41, sources/C6.4/farrell-notes.pdf#p42, sources/C6.4/farrell-notes.pdf#p43, sources/C6.4/farrell-notes.pdf#p44, sources/C6.4/farrell-notes.pdf#p45, sources/C6.4/farrell-notes.pdf#p46, sources/C6.4/farrell-notes.pdf#p47, sources/C6.4/farrell-notes.pdf#p48, sources/C6.4/farrell-notes.pdf#p49, sources/C6.4/farrell-notes.pdf#p50, sources/C6.4/farrell-notes.pdf#p80, sources/C6.4/farrell-notes.pdf#p81, sources/C6.4/farrell-notes.pdf#p132, sources/C6.4/farrell-notes.pdf#p134, sources/C6.4/farrell-notes.pdf#p135, sources/18.303/Lecture34.pdf#p1, sources/18.303/Lecture36.pdf#p1, sources/18.303/delta_notes.pdf#p6, sources/inverse-problems/notes_ch3.pdf#p1, sources/inverse-problems/notes_ch3.pdf#p2, sources/inverse-problems/notes_ch3.pdf#p3, sources/inverse-problems/notes_ch3.pdf#p4, sources/inverse-problems/notes_ch3.pdf#p5, sources/inverse-problems/assignment3.pdf#p2, sources/inverse-problems/assignment3.pdf#p3]
---

## Statement

The move: to pose a linear PDE so it can be analysed and discretised, **multiply by a test function, integrate by parts so the derivatives are shared between $u$ and $v$, put Dirichlet data in the space and Neumann data in the right-hand side**, and read off
$$\text{(Q)}\qquad\text{find }u\in V\text{ such that }a(u,v)=F(v)\ \ \forall v\in V.$$
Then check two constants: **continuity** $|a(v,w)|\le C\|v\|_H\|w\|_H$ (4.0.1) and **coercivity** $a(v,v)\ge\alpha\|v\|^2_H$ on $V$ (4.0.2), plus $F\in V^*$. That gives a unique solution with a bound on it. If $a$ is symmetric, (Q) is exactly the minimisation of $J(v)=\frac12a(v,v)-F(v)$.

- **Thm 4.1.2 (symmetric case).** $V$ closed in $H$, $a$ symmetric, continuous and $V$-coercive, $F\in V^*$: (4.1.3) has a unique stable solution; stability constant 1 in the norm $\|v\|_a=\sqrt{a(v,v)}$.
- **Thm 4.2.1 (Lax-Milgram).** Same without symmetry: (4.2.1) has a unique stable solution.
- **Thm 4.2.5 (stability).** $\|u\|_H\le\frac1\alpha\|F\|_{V^*}$ (4.2.22).
- **Thms 6.2.1-6.2.2 (energy).** For symmetric coercive $a$, $u$ solves (6.2.1) iff $u$ is the unique minimiser of $J(v)=\frac12a(v,v)-F(v)$ over $V$; (6.2.1) is the Euler-Lagrange equation, $J'(u;v)=a(u,v)-F(v)$ (6.2.19).

$$\boxed{a(u,v)=F(v)\ \forall v\in V,\quad \alpha\text{-coercive},\ C\text{-continuous}\ \Longrightarrow\ \exists!\,u,\quad \|u\|_H\le\tfrac1\alpha\|F\|_{V^*};\qquad J(v)-J(u)=\tfrac12a(v-u,v-u)}$$

Read it as: coercivity is a quantitative "positive definite" for an operator $A:V\to V^*$; it gives invertibility with $\|A^{-1}\|\le1/\alpha$. The energy identity says the solution is the bottom of a quadratic bowl and the gap is the squared energy distance.

## Why it works

**1. Deriving the weak form (§1.2.3).** For $-\nabla^2u=f$, $u|_\Gamma=0$: multiply by $v$ with $v|_\Gamma=0$ and integrate (1.2.2). The product rule $\nabla\cdot(v\nabla u)=v\nabla^2u+\nabla u\cdot\nabla v$ (1.2.4) and the divergence theorem (1.2.3) give (IBP): $-\int_\Omega v\nabla^2u=\int_\Omega\nabla u\cdot\nabla v-\int_\Gamma v\nabla u\cdot n$. The boundary term dies because $v|_\Gamma=0$, leaving $a(u,v)=\int\nabla u\cdot\nabla v$ (1.2.9), $F(v)=\int fv$ (1.2.10). (P) implies (Q), not conversely; but if $u\in C^2\cap C$ and $f\in C$, (Q) implies (P) (p11).

**2. Symmetric case (Thm 4.1.1 then Riesz).** Symmetric + coercive makes $a$ an inner product on $V$ (coercivity gives $a(v,v)=0\Rightarrow v=0$). Completeness of $(V,\|\cdot\|_a)$: an $a$-Cauchy sequence is $H$-Cauchy by coercivity, converges in $H$, the limit is in $V$ because $V$ is closed, and $\|v-v_n\|_a\le\sqrt C\|v-v_n\|_H\to0$ by continuity (4.1.2). Then $F$ is bounded on $(V,a)$ and Riesz (Thm 2.4.1) gives $u$ with $a(u,v)=F(v)$, $\|u\|_a=\|F\|$.

**3. Nonsymmetric case (contraction).**
- Lemma 4.2.2: $Au:=a(u,\cdot)$ is in $V^*$ with $\|Au\|_{V^*}\le C\|u\|_H$ (4.2.7). So (Q) is $Au=F$ in $V^*$ (4.2.10), and with the Riesz map $R:V^*\to V$, $RAu=RF$ in $V$ (4.2.13).
- Define $Tv=v-\rho(RAv-RF)$ (4.2.18). A fixed point solves (Q). For $v=v_1-v_2$:
$$\|Tv_1-Tv_2\|^2=\|v\|^2-2\rho(RAv,v)+\rho^2\|RAv\|^2=\|v\|^2-2\rho\,a(v,v)+\rho^2a(v,RAv).$$
The middle term uses the definition of $R$: $(RAv,v)=Av(v)=a(v,v)$. Coercivity bounds it below by $\alpha\|v\|^2$; continuity and $\|RAv\|=\|Av\|_{V^*}\le C\|v\|$ bound the last term by $C^2\|v\|^2$. So $\|Tv_1-Tv_2\|^2\le(1-2\rho\alpha+\rho^2C^2)\|v_1-v_2\|^2$.
- Contraction iff $\rho(\rho C^2-2\alpha)<0$ (4.2.21), i.e. $\rho\in(0,2\alpha/C^2)$. Thm 4.2.4 ([[contraction-mapping]]) gives a unique fixed point. (Derived, not in the notes: the best $\rho=\alpha/C^2$ gives factor $\sqrt{1-\alpha^2/C^2}$, the forward-step rate for a strongly monotone, Lipschitz operator; same algebra as GD on a strongly convex smooth function, [[descent-lemma-rate-hierarchy]].)

**4. Stability (4.2.23).** $\|u\|^2_H\le\frac1\alpha a(u,u)=\frac1\alpha F(u)\le\frac1\alpha\|F\|_{V^*}\|u\|_H$; divide.

**5. Energy (Thm 6.2.1).** Using $F(v-u)=a(u,v-u)$ and symmetry,
$J(v)-J(u)=\frac12a(v,v)-\frac12a(u,u)-a(u,v-u)=\frac12\big(a(v,v)-2a(u,v)+a(u,u)\big)=\frac12a(v-u,v-u)$ (6.2.5-6.2.9) $\ge\frac\alpha2\|v-u\|^2$ (6.2.10). Uniqueness of the minimiser follows from the same inequality. Converse (Thm 6.2.2): if $u$ minimises, $\frac{J(u+\varepsilon v)-J(u)}\varepsilon=a(u,v)+\frac\varepsilon2a(v,v)-F(v)\ge0$; let $\varepsilon\to0^+$, then replace $v$ by $-v$ (6.2.13-6.2.14). Same as the Gâteaux derivative computation $J'(u;v)=a(u,v)-F(v)$ (6.2.16-6.2.19); for $J(u)=\frac12\int|\nabla u|^2$, $J'(u;v)=\int\nabla u\cdot\nabla v$ (6.1.4-6.1.6), "exactly the bilinear form".

## Variants and scaling up

- **Essential vs weakly imposed BCs** (§5.1.1): Dirichlet conditions go into $V$ ("essential, or strongly imposed"); Neumann conditions go into $F$ ("weakly imposed"). Farrell never says "natural"; 18.303 (Lecture 36) and Ghattas (notes ch. 3) do: Neumann is "natural (imposed by the weak form in the absence of an essential boundary condition)". Ghattas shows it by recovering $k\nabla u\cdot n=\sigma_0$ on $\Gamma_N$ from arbitrariness of $\hat u$ on $\Gamma_N$ (48a).
- **Inhomogeneous Dirichlet (lifting, §5.1.3):** extend $h\in H^1$, set $\hat u=u-h\in V$, solve $a(\hat u,v)=F(v)-a(h,v)$ (5.1.29). Variations stay in $H^1_0$ even when $u\notin H^1_0$ (Ghattas notes ch. 3 p3).
- **Pure Neumann (§5.2):** $u+c$ also solves, compatibility $\int_\Omega f=-\int_\Gamma g$ is needed, and $a$ is not coercive on $H^1$; restrict to mean-zero $V$ (5.2.3) and use the Poincaré-Neumann inequality ([[poincare-friedrichs-coercivity]]).
- **Nonsymmetric (§5.3):** $-u''+u'+u=f$, $u'(0)=0=u'(1)$ on $V=H^1(0,1)$: $C=2$ (5.3.7), and $a(v,v)=\frac12\int(v'^2+v^2)+\frac12\int(v'+v)^2\ge\frac12\|v\|^2_{H^1}$ (5.3.9-5.3.10).
- **Good vs bad Helmholtz (§6.4):** $-\nabla^2u+u=f$ comes from an energy and $a$ is the $H^1$ inner product, $C=\alpha=1$. $-\nabla^2u-k^2u=f$ loses coercivity for large $k$; it is well-posed only through inf-sup ([[inf-sup-babuska-brezzi]]).
- **Biharmonic (§10.2):** two integrations by parts (BIBP) give $\int\nabla^2u\nabla^2v=\int fv$ on $H^2_0$ (10.2.11), $C=\alpha=1$; conforming elements must be $C^1$.
- **When coercivity fails:** linearised Bratu (coercive + anticoercive, §12.7), Stokes and mixed problems. Mixed Poisson (taught directly): with $\sigma=\nabla u$, the form $B((\sigma,u),(\tau,v))=(\sigma,\tau)+(u,\nabla\cdot\tau)+(\nabla\cdot\sigma,v)$ has $B((0,u),(0,u))=0$, so it is not coercive on $H(\mathrm{div})\times L^2$. Lax-Milgram's conditions are sufficient, not necessary; Babuška's are both ([[inf-sup-babuska-brezzi]]).
- **Constrained energy (App. A.3):** minimising $J$ over a closed convex $K$ gives a variational inequality $J'(u;v-u)\ge0$ $\forall v\in K$ (Thm A.3.1), e.g. the obstacle problem with complementarity (A.3.19) ([[kkt-conditions]]).
- **Nonlinear energies (Ghattas notes ch. 3 §2):** $\Pi(u)=\frac12\int k(u)|\nabla u|^2-\int fu$ with $k=k_1+k_2u^2$ gives a nonlinear weak form; solved by infinite-dimensional Newton from the second variation ([[newton-kantorovich]]). Optimise-then-discretise and discretise-then-optimise coincide for Galerkin discretisations of such energies (Fig. 1, p5).
- **Existence by coercivity:** the Dirichlet principle is the Hilbert-space version of "coercive + lower semicontinuous ⇒ a minimiser exists" ([[existence-coercivity-weierstrass]]).
- **Learned solvers (bridge, taught directly):** a strong-form PINN minimises the $L^2$ residual; variational PINNs test the residual against test functions (a Petrov-Galerkin form), and the Deep Ritz method minimises $J$ over a neural-network trial set, i.e. Ritz over a nonlinear set ([[pinn-residual-training]]).

## Recognition

- Any linear elliptic PDE to be analysed or discretised: write (Q), identify $V$, $a$, $F$, then $C$ and $\alpha$.
- "Is this problem well-posed / stable?" for a symmetric positive operator: coercivity plus continuity.
- A minimisation of a quadratic functional on a function space: its Euler-Lagrange equation is a weak form, and conversely for symmetric $a$.
- A boundary condition to impose: Dirichlet into the space, Neumann into $F$.
- $a(v,v)$ can vanish or be negative on part of $V$ (kernel, saddle point, indefinite): Lax-Milgram does not apply; go to inf-sup.

## Applications

- **Poisson derivation**, (P) ⇒ (Q), definition of (Q) (sources/C6.4/farrell-notes.pdf#p9, sources/C6.4/farrell-notes.pdf#p10, sources/C6.4/farrell-notes.pdf#p11); motivation (sources/C6.4/farrell-notes.pdf#p8).
- **Definitions, Thm 4.1.1-4.1.2, Ex 4.1.3** (sources/C6.4/farrell-notes.pdf#p33, sources/C6.4/farrell-notes.pdf#p34); **Lax-Milgram proof, stability** (sources/C6.4/farrell-notes.pdf#p35, sources/C6.4/farrell-notes.pdf#p36, sources/C6.4/farrell-notes.pdf#p37).
- **1D mixed BC** $-u''=f$, $u(0)=0$, $u'(1)=g$: $V=\{v\in H^1:v(0)=0\}$, $F(v)=\int fv+gv(1)$ (5.1.9), $C=1$, $\alpha=2/3$; explicit solution $u=\int_0^x\int_t^1f\,ds\,dt+gx$ (5.1.3) (sources/C6.4/farrell-notes.pdf#p39, sources/C6.4/farrell-notes.pdf#p40, sources/C6.4/farrell-notes.pdf#p41).
- **Mixed Dirichlet/Neumann in nD** (5.1.22), lifting (5.1.27-5.1.29) (sources/C6.4/farrell-notes.pdf#p42, sources/C6.4/farrell-notes.pdf#p43); **pure Neumann** (sources/C6.4/farrell-notes.pdf#p43); **nonsymmetric example** (sources/C6.4/farrell-notes.pdf#p44).
- **Differentiation in Banach spaces, energy minimisation, Galerkin = energy minimisation in $V_h$** (sources/C6.4/farrell-notes.pdf#p45, sources/C6.4/farrell-notes.pdf#p46, sources/C6.4/farrell-notes.pdf#p47, sources/C6.4/farrell-notes.pdf#p48, sources/C6.4/farrell-notes.pdf#p49); **good/bad Helmholtz** (sources/C6.4/farrell-notes.pdf#p49, sources/C6.4/farrell-notes.pdf#p50).
- **Biharmonic weak form** (sources/C6.4/farrell-notes.pdf#p80, sources/C6.4/farrell-notes.pdf#p81).
- **Obstacle problem / variational inequality** (sources/C6.4/farrell-notes.pdf#p132, sources/C6.4/farrell-notes.pdf#p134, sources/C6.4/farrell-notes.pdf#p135).
- **18.303 view**: weak sense $\langle\phi,\hat Au\rangle=\langle\phi,f\rangle$, bilinear form $\langle\phi,u\rangle_A$ integrated by parts so half the derivatives fall on $\phi$ (e.g. $\langle\nabla\phi,\nabla u\rangle$), avoiding explicit delta functions (sources/18.303/Lecture34.pdf#p1); essential vs natural BCs (sources/18.303/Lecture36.pdf#p1); weak form of a PDE (sources/18.303/delta_notes.pdf#p6).
- **Ghattas calculus of variations**: $\Pi(u)=\frac12\int k\nabla u\cdot\nabla u-\int fu-\int_{\Gamma_N}\sigma_0u$ (43) → Euler-Lagrange (45) → weak form (46) → strong form with natural BC (48a-c) (sources/inverse-problems/notes_ch3.pdf#p1, sources/inverse-problems/notes_ch3.pdf#p2); nonlinear model and Newton (sources/inverse-problems/notes_ch3.pdf#p3, sources/inverse-problems/notes_ch3.pdf#p4); OTD vs DTO (sources/inverse-problems/notes_ch3.pdf#p4, sources/inverse-problems/notes_ch3.pdf#p5).
- [assignment] **Anisotropic Poisson** $-\nabla\cdot(A\nabla u)=f$ on the unit disc: derive the weak form and the energy, solve with P2 elements for $A_1=10I$ vs $A_2=\begin{pmatrix}1&-5\\-5&100\end{pmatrix}$ (Ghattas A3 P2; no official solution) (sources/inverse-problems/assignment3.pdf#p2, sources/inverse-problems/assignment3.pdf#p3).
- **Worked example** (taught directly, from (5.1.3)): $f=1$, $g=0$ gives $u=x-\frac{x^2}2$. Check (Q): $\int_0^1u'v'=\int_0^1(1-x)v'=[(1-x)v]_0^1+\int_0^1v=\int_0^1v$, since $(1-1)v(1)=0$ and $v(0)=0$. Energy: $J(u)=\frac12\int(1-x)^2-\int(x-\frac{x^2}2)=\frac16-\frac13=-\frac16$, and $J(u+w)-J(u)=\frac12\int w'^2$ for every $w\in V$.

Note (errata): App. A.3, p135: "the Laplace equation must hold, i.e. $-\nabla u=f$" should read $-\nabla^2u=f$, and "where $u=g$" should read "where $u=\psi$". Ghattas notes ch. 3 (50)-(51): since $\Pi=\frac12\int k(u)|\nabla u|^2$, the $k'(u)$ term carries a factor $\frac12$, so the strong form is $-\nabla\cdot(k(u)\nabla u)+k_2u|\nabla u|^2=f$, not $+2k_2u\nabla u\cdot\nabla u$.

## Facets

- statement
- derivation
- recognition
- applications
- test-function-ibp-derivation
- strong-implies-weak-not-converse
- essential-vs-weak-bc
- natural-bc-vocab
- lifting-inhomogeneous-dirichlet
- neumann-compatibility-mean-zero
- continuity-and-coercivity-constants
- symmetric-case-energy-inner-product
- operator-form-Au-equals-F
- nonsymmetric-contraction-proof
- rho-range-2alpha-over-C2
- stability-F-over-alpha
- energy-minimisation-equivalence
- energy-gap-identity
- gateaux-euler-lagrange
- good-vs-bad-helmholtz
- biharmonic-h20
- mixed-poisson-not-coercive
- variational-inequality-vocab
- otd-vs-dto-galerkin

## Miss notes

<!-- lg.py and Claude append short notes here about what went wrong in reviews. -->
