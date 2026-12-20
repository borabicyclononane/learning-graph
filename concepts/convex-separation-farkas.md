---
id: convex-separation-farkas
title: Projection, separation and Farkas: certificates of non-membership
areas: [6.7220]
prereqs: [existence-coercivity-weierstrass]
confusable: []
shares_idea: [convex-conjugate-duality, lagrangian-duality, extreme-points-representations, tangent-normal-cone-optimality, subgradient-method]
sources: [sources/6.7220/lec06-polar-cone-farkas-and-kkt.pdf#p1, sources/6.7220/lec06-polar-cone-farkas-and-kkt.pdf#p2, sources/6.7220/lec06-polar-cone-farkas-and-kkt.pdf#p3, sources/6.7220/lec06-polar-cone-farkas-and-kkt.pdf#p4, sources/6.7220/lec06-polar-cone-farkas-and-kkt.pdf#p7, sources/6.7220/lec06-polar-cone-farkas-and-kkt.pdf#p8, sources/6.7220/lec08-saddle-points-strong-duality-and-duality-tower.pdf#p6, sources/6.7220/lec08-saddle-points-strong-duality-and-duality-tower.pdf#p7, sources/6.7220/lec08-saddle-points-strong-duality-and-duality-tower.pdf#p8, sources/6.7220/lec09-polarity-conjugacy-and-value-function.pdf#p2, sources/6.7220/lec09-polarity-conjugacy-and-value-function.pdf#p3, sources/6.7220/lec02-a-primer-on-convexity-1-convex-sets.pdf#p3, sources/6.7220/lec02-a-primer-on-convexity-1-convex-sets.pdf#p4, sources/6.7220/lec04-geometric-optimality-condition.pdf#p6, sources/6.7220/lec04-geometric-optimality-condition.pdf#p7, sources/6.7220/pset2.pdf#p3, sources/6.7220/pset2-sol.pdf#p3, sources/6.7220/pset2-sol.pdf#p9, sources/6.7220/midterm-2026-sol.pdf#p2, sources/6.7220/lec12-midterm-review.pdf#p20, sources/6.7220/lec18-nonsmooth-optimization-and-subgradient-method.pdf#p2, sources/6.7220/lec18-nonsmooth-optimization-and-subgradient-method.pdf#p4, sources/6.7220/pset5-sol.pdf#p4, sources/6.7220/lec14-sdp-relaxation-duality-relations-and-conic-optimization.pdf#p4]
---

## Statement

The move: to prove that a point is **not** in a closed convex set, or that a linear system has **no** solution, **exhibit a separating hyperplane** (equivalently, a solution of the alternative system). To compute the polar or normal cone of a polyhedral cone, convert its H-representation to a V-representation: $C=\{d:Gd\le0\}\Rightarrow C^\circ=\{G^\top\lambda:\lambda\ge0\}$.

The chain, in the order to learn it (the course uses separation in lec06 and proves it in lec08 §5):
1. **Projection** (lec08 Thm 5.1). For closed convex $\Omega$ and any $x_0$, $\inf_{x\in\Omega}\|x-x_0\|$ has a unique solution $x^*$, characterized by the obtuse-angle variational inequality $\langle x_0-x^*,x-x^*\rangle\le0$ for all $x\in\Omega$ (16).
2. **Strong separation** (lec08 Thm 5.4). If $x_0\notin\Omega$ (nonempty closed convex), there is $q\ne0$ with $\sup_{x\in\Omega}\langle q,x\rangle<\langle q,x_0\rangle$ (18). Equivalently (Thm 5.5), every closed convex set is the intersection of the closed halfspaces containing it (H-representation).
3. **Polar cone formula** (lec06 Thm 2.2). For $C=\{d:a_i^\top d\le0,\ i=1..k\}$, $C^\circ:=\{y:\langle y,d\rangle\le0\ \forall d\in C\}=\mathrm{cone}(a_1,\dots,a_k)$.
4. **Farkas** (lec06 Thm 3.1), equivalent to 3 (Thm 3.3): for $G\in\mathbb R^{m\times n}$, $v\in\mathbb R^n$,
$$\boxed{\text{exactly one holds:}\quad\exists d:\ Gd\le0,\ v^\top d>0\qquad\text{or}\qquad\exists\lambda\ge0:\ v=G^\top\lambda}$$

Read it as: membership in a closed convex set is certified from outside by a test that the set passes and the point fails. Farkas says the tests for "$v$ is a nonnegative combination of the rows of $G$" are exactly the directions $d$ in the cone $\{Gd\le0\}$.

## Why it works

1. **Projection.** Existence: restrict to the compact set $\Omega\cap B(x_0,\|x_0-y\|)$ for any $y\in\Omega$ and apply Weierstrass ([[existence-coercivity-weierstrass]]). The VI and uniqueness are left as lec08 Ex 5.2 (make the plane geometry rigorous). Filled in (taught directly): for $x\in\Omega$ and $t\in(0,1]$, $x^*+t(x-x^*)\in\Omega$, so $0\le\|x_0-x^*-t(x-x^*)\|^2-\|x_0-x^*\|^2=-2t\langle x_0-x^*,x-x^*\rangle+t^2\|x-x^*\|^2$; divide by $t$ and let $t\to0$. Conversely the VI gives $\|x_0-x\|^2=\|x_0-x^*\|^2-2\langle x_0-x^*,x-x^*\rangle+\|x-x^*\|^2\ge\|x_0-x^*\|^2+\|x-x^*\|^2$, which also gives uniqueness.
2. **Strong separation from projection** (the notes give it as a figure, lec08 Fig 4; written out, taught directly). Let $q=x_0-x^*\ne0$. The VI says $\langle q,x\rangle\le\langle q,x^*\rangle$ on $\Omega$, and $\langle q,x^*\rangle=\langle q,x_0\rangle-\|q\|^2$. So $\sup_\Omega\langle q,x\rangle\le\langle q,x_0\rangle-\|q\|^2<\langle q,x_0\rangle$.
3. **Cones separate through the origin.** For a cone $K$, $\sup_{x\in K}\langle q,x\rangle$ is $0$ or $+\infty$ (scale $x$). A finite sup must be $0$, so the separating hyperplane is $\{\langle p,x\rangle=0\}$ with $\langle p,y\rangle\le0$ on $K$ and $\langle p,y_0\rangle>0$ (the statement used in lec06 p3).
4. **Polar cone formula** (lec06 p2-3). $\mathrm{cone}(a_i)\subseteq C^\circ$: $\langle\sum\lambda_ia_i,d\rangle=\sum\lambda_i\langle a_i,d\rangle\le0$ for $d\in C$. Reverse: if $y_0\in C^\circ\setminus\mathrm{cone}(a_i)$, separate $y_0$ from the cone by $p$. Then $\langle p,a_i\rangle\le0$ for all $i$, so $p\in C$; and $\langle p,y_0\rangle>0$ contradicts $y_0\in C^\circ$.
5. **The gap in step 4: $\mathrm{cone}(a_1,\dots,a_k)$ must be closed** for separation to apply. The notes never prove this. Filled in (taught directly): by conic Carathéodory every $y\in\mathrm{cone}(a_i)$ is a nonnegative combination of a linearly independent subset (if the $a_i$ used are dependent, $\sum\mu_ia_i=0$ with some $\mu_i>0$; subtract $t\mu$ from the coefficients with the largest $t$ keeping them $\ge0$, which zeroes one). For a linearly independent subset, the cone is the image of $\mathbb R^r_+$ under an injective linear map, hence closed. $\mathrm{cone}(a_i)$ is a finite union of such closed cones.
6. **Farkas ⇔ polar formula** (lec06 Thm 3.1, 3.3): alternative 1 says $v\notin C^\circ$ for $C=\{Gd\le0\}$; alternative 2 says $v\in\mathrm{cone}(G_1,\dots,G_m)$. The polar formula says these sets are equal, so exactly one holds.
7. **Bipolar for polyhedral cones** (lec06 Thm 3.4): $(C^\circ)^\circ=\{d:(G^\top\lambda)^\top d\le0\ \forall\lambda\ge0\}=\{d:Gd\le0\}=C$.

## Variants and scaling up

- **Generalized Farkas with equalities** (pset2 P3.1): write $a_i^\top d=0$ as $a_i^\top d\le0$, $-a_i^\top d\le0$; in the polar, $\alpha_ia_i+\beta_i(-a_i)=(\alpha_i-\beta_i)a_i$, so equality multipliers $\mu_i=\alpha_i-\beta_i$ are **free**. This proves that the normal cone of $\{Ax=b\}$ is $\mathrm{range}(A^\top)$, which lec04 Ex 3.13 left "to prove later".
- **Polar vs dual cone sign**: the polar uses $\le0$; conic duality uses the dual cone $K^*=\{y:\langle x,y\rangle\ge0\ \forall x\in K\}=-K^\circ$ (lec14 Def 2.10; [[sdp-relaxation]]).
- **General closed convex cones** (lec09 §2): $K^{\circ\circ}=K$, read as "$K^\circ$ is the list of tests $K$ passes, and no impostor passes all of them". Strong duality of cones ⇔ bipolarity ⇔ H-representation (lec09 p3).
- **Up the duality tower**: applied to $\mathrm{epi}f$ in $\mathbb R^{n+1}$, strong separation gives the biconjugate theorem $f=f^{**}$ ([[convex-conjugate-duality]]), and from there strong Lagrangian duality ([[value-function-perturbation]]).
- **Any polar cone is closed and convex** (intersection of halfspaces), even when the cone it comes from is not (lec04 Ex 3.9).

## Recognition

- "Show this system has no solution" or "prove $v$ is not a nonnegative combination of ...": produce the Farkas certificate $d$.
- Computing a normal cone of a polyhedral set, or the polar of the linearized cone: H-rep → V-rep.
- An argument that needs "a point outside a closed convex set can be cut off": projection, then $q=x_0-P_\Omega(x_0)$.
- Subgradients of a max of affine functions, support functions, $\arg\max$ characterizations: the hard inclusion is a separation argument.

## Applications

- **Polar of the linearized cone** (lec06 Cor 2.3): $[F_\Omega(x^*)]^\circ=\mathrm{cone}\{\nabla g_i(x^*):i\in I(x^*)\}$, the key step of [[kkt-conditions]] (sources/6.7220/lec06-polar-cone-farkas-and-kkt.pdf#p3).
- **Farkas ⇔ polar formula; bipolar** (lec06 Thm 3.1-3.4, sources/6.7220/lec06-polar-cone-farkas-and-kkt.pdf#p4).
- **[pset] pset2 P3.1, generalized Farkas** (official solution): free equality multipliers and the mutual-exclusivity check $0<v^\top d=\sum\mu_i(a_i^\top d)+\sum\lambda_i(b_i^\top d)\le0$ (sources/6.7220/pset2-sol.pdf#p9).
- **[pset] pset2 P1.2(c)** (official solution): compute $N$ from $T$ by the polar formula (sources/6.7220/pset2-sol.pdf#p3).
- **[exam] midterm P1.4** (5 pt, official solution): any polar cone is convex since it is an intersection of halfspaces (sources/6.7220/midterm-2026-sol.pdf#p2; lec04 Ex 3.9, sources/6.7220/lec04-geometric-optimality-condition.pdf#p6).
- **H-representation and why convexity is needed** (donut and bitten pie, lec02 Thm 4.1 and Fig 2, sources/6.7220/lec02-a-primer-on-convexity-1-convex-sets.pdf#p3, sources/6.7220/lec02-a-primer-on-convexity-1-convex-sets.pdf#p4; finished in lec08 Thm 5.5, sources/6.7220/lec08-saddle-points-strong-duality-and-duality-tower.pdf#p8).
- **Projection theorem and strong separation** (lec08 Thm 5.1, Ex 5.2, Thm 5.4-5.6, sources/6.7220/lec08-saddle-points-strong-duality-and-duality-tower.pdf#p7, sources/6.7220/lec08-saddle-points-strong-duality-and-duality-tower.pdf#p8); the duality-tower foundation (sources/6.7220/lec08-saddle-points-strong-duality-and-duality-tower.pdf#p6).
- **LP duality from KKT multipliers** obtained via Farkas: $\min\{c^\top x:Ax\le b\}=\max\{\lambda^\top b:A^\top\lambda=c,\lambda\le0\}$ (lec06 Ex 4.11, sources/6.7220/lec06-polar-cone-farkas-and-kkt.pdf#p7, sources/6.7220/lec06-polar-cone-farkas-and-kkt.pdf#p8).
- **Polarity as tests; bipolar for closed convex cones** (lec09 §2, sources/6.7220/lec09-polarity-conjugacy-and-value-function.pdf#p2, sources/6.7220/lec09-polarity-conjugacy-and-value-function.pdf#p3).
- **Subdifferential of a max of affine functions** (lec18 Ex 1.4): $\partial f(x_0)=\mathrm{conv}\{a_k:k\in I(x_0)\}$; the inclusion $\subseteq$ is by strong separation, left for the reader (sources/6.7220/lec18-nonsmooth-optimization-and-subgradient-method.pdf#p2; [[subgradient-method]]).
- **Subgradient = supporting hyperplane of the level set; localization** (lec18 Thm 3.1, sources/6.7220/lec18-nonsmooth-optimization-and-subgradient-method.pdf#p4).
- **[pset] pset5 P1.3(a), support function** (official solution): $y^*\in\partial f(x)$ with $f(x)=\max_{y\in S}\langle x,y\rangle$ must lie in $S$, else strict separation gives $p$ with $\langle y^*,p\rangle>f(p)$, contradicting $f\ge\langle y^*,\cdot\rangle$ (sources/6.7220/pset5-sol.pdf#p4; [[convex-conjugate-duality]]).
- Midterm review slide on polars and Farkas (sources/6.7220/lec12-midterm-review.pdf#p20).

Note (errata): lec06 Cor 2.3 (10) writes "$\lambda_j\ge0,\ \forall i\in I(x^*)$" (mixed indices). lec06 states separation of a point from a closed convex cone without proof and applies it to $\mathrm{cone}(a_1,\dots,a_k)$ without showing that this cone is closed (step 5 above fills it).

## Facets

- statement
- derivation
- recognition
- applications
- projection-existence-uniqueness
- projection-obtuse-angle-vi
- strong-separation
- separation-from-cone-through-origin
- h-representation
- supporting-hyperplane
- polar-cone-formula
- finitely-generated-cone-is-closed
- farkas-alternative
- farkas-iff-polar-formula
- bipolar-polyhedral
- generalized-farkas-free-multipliers
- theorem-of-alternatives-as-certificate
- polar-vs-dual-cone-sign

## Miss notes

<!-- lg.py and Claude append short notes here about what went wrong in reviews. -->
