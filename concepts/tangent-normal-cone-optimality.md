---
id: tangent-normal-cone-optimality
title: Geometric first-order optimality: tangent and normal cones
areas: [6.7220]
prereqs: [convex-function-characterizations]
confusable: [kkt-conditions]
shares_idea: [convex-separation-farkas, proximal-point-resolvent, galerkin-cea-quasioptimality, qr-least-squares]
sources: [sources/6.7220/lec04-geometric-optimality-condition.pdf#p1, sources/6.7220/lec04-geometric-optimality-condition.pdf#p2, sources/6.7220/lec04-geometric-optimality-condition.pdf#p3, sources/6.7220/lec04-geometric-optimality-condition.pdf#p4, sources/6.7220/lec04-geometric-optimality-condition.pdf#p5, sources/6.7220/lec04-geometric-optimality-condition.pdf#p6, sources/6.7220/lec04-geometric-optimality-condition.pdf#p7, sources/6.7220/lec05-constraint-qualifications.pdf#p1, sources/6.7220/lec05-constraint-qualifications.pdf#p2, sources/6.7220/rec02.pdf#p2, sources/6.7220/rec02.pdf#p3, sources/6.7220/rec02-sol.pdf#p4, sources/6.7220/rec02-sol.pdf#p5, sources/6.7220/rec02-sol.pdf#p6, sources/6.7220/rec02-sol.pdf#p7, sources/6.7220/rec03-sol.pdf#p3, sources/6.7220/pset2.pdf#p1, sources/6.7220/pset2-sol.pdf#p1, sources/6.7220/pset2-sol.pdf#p2, sources/6.7220/pset2-sol.pdf#p3, sources/6.7220/midterm-2026-sol.pdf#p1, sources/6.7220/midterm-2026-sol.pdf#p2, sources/6.7220/lec12-midterm-review.pdf#p14, sources/6.7220/lec12-midterm-review.pdf#p17, sources/6.7220/lec08-saddle-points-strong-duality-and-duality-tower.pdf#p7]
---

## Statement

The move: at a candidate $x^*$ for $\min_{x\in\Omega}f(x)$, compute the **tangent cone** $T_\Omega(x^*)$ and its polar, the **normal cone** $N_\Omega(x^*)$. The first-order necessary condition is that no tangent direction is a descent direction. For convex $f$ and convex $\Omega$ it is also sufficient for a global minimum.

Definitions (lec04 Def 3.1, 3.4, 3.8).
- Cone of feasible directions: $K_\Omega(x)=\{d:x+\tau d\in\Omega\text{ for some }\tau>0\}$.
- Tangent cone: $d\in T_\Omega(x)$ iff there are $x^k\in\Omega$, $\tau_k\downarrow0$ with $(x^k-x)/\tau_k\to d$.
- Normal cone: $N_\Omega(x)=[T_\Omega(x)]^\circ=\{v:\langle v,d\rangle\le0\ \forall d\in T_\Omega(x)\}$.

lec04 Thm 3.12 (necessary, any $\Omega$, $f$ differentiable at $x^*$) and lec05 Thm 2.3 (sufficient, convex $f$ and $\Omega$):
$$\boxed{x^*\ \text{local min}\ \Longrightarrow\ \langle\nabla f(x^*),d\rangle\ge0\ \ \forall d\in T_\Omega(x^*)\iff-\nabla f(x^*)\in N_\Omega(x^*)}$$

Read it as: moving from $x^*$ along any direction you can actually approach inside $\Omega$ does not decrease $f$ to first order. Equivalently, $-\nabla f$ points "out of" the set.

## Why it works

1. **Necessity** (lec04 (23)-(25)). Take $d\in T_\Omega(x^*)$ with $x^k\in\Omega$, $\tau_k\downarrow0$, $(x^k-x^*)/\tau_k\to d$; then $x^k\to x^*$, so eventually $x^k$ is in the ball where $x^*$ is minimal. Peano Taylor: $0\le f(x^k)-f(x^*)=\langle\nabla f(x^*),x^k-x^*\rangle+h(x^k)\|x^k-x^*\|$ with $h\to0$. Divide by $\tau_k$:
   $$0\le\Big\langle\nabla f(x^*),\tfrac{x^k-x^*}{\tau_k}\Big\rangle+h(x^k)\tfrac{\|x^k-x^*\|}{\tau_k}\ \longrightarrow\ \langle\nabla f(x^*),d\rangle,$$
   since $\|x^k-x^*\|/\tau_k\to\|d\|$ stays bounded and $h(x^k)\to0$.
2. **Polarity.** "$\langle\nabla f,d\rangle\ge0$ for all $d\in T$" is literally "$-\nabla f\in T^\circ=N$".
3. **Unconstrained case.** $T=\mathbb R^n$, so $d=-\nabla f(x^*)$ gives $-\|\nabla f\|^2\ge0$, i.e. $\nabla f(x^*)=0$ (lec04 Thm 2.1).
4. **Sufficiency for convex problems** (lec05 Lemma 2.1, Thm 2.3). For convex $\Omega$, $K_\Omega\subseteq T_\Omega$: for $y\in\Omega$, $x^k=(1-\frac1k)x+\frac1ky\in\Omega$ and $(x^k-x)/(1/k)=y-x$. So every $y-x^*$ is a tested direction, and the gradient inequality gives $f(y)\ge f(x^*)+\langle\nabla f(x^*),y-x^*\rangle\ge f(x^*)$. In fact $T_\Omega=\mathrm{cl}\,K_\Omega$ for convex $\Omega$ (lec05 Remark 2.2).
5. **Why not $K_\Omega$?** For $\Omega=\{-1,0\}$, $\min x$, $x^*=0$ is a local min, but $K_\Omega(0)=(-\infty,0]$ contains the "phantom" direction $d=-1$ pointing at the isolated point $-1$, and $\nabla f\cdot d=-1<0$. The tangent cone is $T_\Omega(0)=\{0\}$, which is the correct local geometry (lec04 Ex 3.3, 3.6).

## Variants and scaling up

- **First order cannot tell a min from a max** for nonconvex problems; for convex ones it certifies a global min (lec05 Remark 2.4).
- **Cone properties** (lec12 p14, p17): $K,T,N$ are cones; $T$ is always closed (stated, not proved); $N$ is always closed and convex (intersection of halfspaces, lec04 Ex 3.9); $T$ need not be convex for nonconvex $\Omega$; for convex $\Omega$ all are convex.
- **Algebraic version.** $T$ is hard to compute; replacing it by the linearized cone $F_\Omega$ requires a constraint qualification ([[constraint-qualifications]]), and computing $F_\Omega^\circ$ by the polar cone formula turns the condition into multipliers ([[kkt-conditions]]). The geometric condition holds with no CQ; KKT is what can be "lost in translation".
- **Projection.** With $f=\frac12\|x-x_0\|^2$ and convex $\Omega$ the condition is the obtuse-angle VI $\langle x_0-x^*,x-x^*\rangle\le0$ of the projection theorem (lec08 Thm 5.1; [[convex-separation-farkas]]).
- **Algorithms (cross-unit).** Fixed points of projected gradient descent satisfy $x=P_\Omega(x-\eta\nabla f(x))\iff-\nabla f(x)\in N_\Omega(x)$; the resolvent of $N_\Omega$ is $P_\Omega$ ([[proximal-point-resolvent]]).
- **Subspaces (cross-course).** Projecting onto a subspace or affine set: the residual lies in the normal cone, the orthogonal complement. Least squares: residual $\perp$ range ([[qr-least-squares]]). Galerkin orthogonality $a(u-u_h,v_h)=0$ is the same condition in the energy inner product ([[galerkin-cea-quasioptimality]]).

## Recognition

- A constrained problem with a nonsmooth or nonconvex feasible set (corners, cusps, unions of pieces) where KKT may fail: compute $T$ by sequences and $N$ by polarity.
- "Is $x^*$ a local min?" with a picture: check whether $-\nabla f(x^*)$ lies in $N_\Omega(x^*)$; if not, a tangent descent direction exists.
- Projection onto a set: write the normal-cone condition for $\frac12\|x-z\|^2$.
- A convex problem: the same condition is necessary and sufficient, no CQ needed.

## Applications

- **Phantom directions** (lec04 Ex 3.3, 3.6; sources/6.7220/lec04-geometric-optimality-condition.pdf#p4, sources/6.7220/lec04-geometric-optimality-condition.pdf#p5).
- **Projection onto $\{Ax=b\}$** (lec04 Ex 3.13): $T=\mathrm{null}(A)$, $N=\mathrm{range}(A^\top)$, $-2(x^*-z)=A^\top\mu$, so $x^*=z+A^\top(AA^\top)^{-1}(b-Az)$ (sources/6.7220/lec04-geometric-optimality-condition.pdf#p7); [rec] same in rec03-sol Ex 3.1 (official solution, sources/6.7220/rec03-sol.pdf#p3). Hyperplane case $x^*=z+\frac{b-a^\top z}{\|a\|^2}a$ [rec] (rec02-sol Ex 2.6-2.7, official solution, sources/6.7220/rec02-sol.pdf#p6, sources/6.7220/rec02-sol.pdf#p7).
- **[rec] rec02 Ex 2.4-2.5** (official solution): sphere $x_1^2+x_2^2=2$ at $(-1,-1)$: $T=\{x^{*\top}d=0\}$, $N=\mathrm{span}(x^*)$, $-\nabla f\in N$; quarter disk at the origin: $T=\{d_1\le0,d_2\ge0\}$, $N=\{v_1\ge0,v_2\le0\}$, $-\nabla f=(-1,-1)\notin N$, so the origin is not a local min (sources/6.7220/rec02-sol.pdf#p4, sources/6.7220/rec02-sol.pdf#p5).
- **[pset] pset2 P1.1-1.3** (official solution): project $(1,0)$ onto the nonconvex $\Omega=\{-x-y^2\le0,\ x\le0\}$. $K=\{x\le0,y\ne0\}\cup\{0\}$ is not convex. $T$ is the $y$-axis, proved via $|b_k|\le M\tau_k\Rightarrow0\le-a_k/\tau_k\le M^2\tau_k\to0$. $N$ is the $x$-axis and $-\nabla f(0)=(2,0)\in N$ (sources/6.7220/pset2-sol.pdf#p1, sources/6.7220/pset2-sol.pdf#p2, sources/6.7220/pset2-sol.pdf#p3).
- **[exam] midterm P1** (40 pt, official solution): $\Omega$ = nonnegative $x$-axis ∪ $y$-axis. $T=\Omega$ (not convex), $N=\{(v_1,0):v_1\le0\}$, $-\nabla f(0)=(-2,0)\in N$ for $f=(x+1)^2+y^2$; global optimality checked directly on each piece (sources/6.7220/midterm-2026-sol.pdf#p1, sources/6.7220/midterm-2026-sol.pdf#p2).
- **Cone catalogue** (lec04 Ex 3.10): a point, a hyperplane, a halfspace, a polyhedron at an interior point and at a vertex (sources/6.7220/lec04-geometric-optimality-condition.pdf#p6); properties tables (sources/6.7220/lec12-midterm-review.pdf#p14, sources/6.7220/lec12-midterm-review.pdf#p17).
- **Projection VI** (lec08 Thm 5.1, sources/6.7220/lec08-saddle-points-strong-duality-and-duality-tower.pdf#p7).

Note (errata): lec04 Thm 3.12 (p6) says "Let $T_\Omega(x^*)$ be the normal cone"; it is the tangent cone. lec04 Ex 3.3 (p4) writes "$d\ge0$ for all $d\in(-\infty,d]$" for $(-\infty,0]$, and its "Fundamental Issue" bullets name $d=1$ and $x=1$, but $K_\Omega(0)=(-\infty,0]$, so the phantom direction is $d=-1$ toward $x=-1$. lec04 Ex 3.13 and rec02-sol Ex 2.7 silently rescale $\mu$ ($-2(x^*-z)=A^\top\mu$ becomes $x^*-z=A^\top\mu$), and rec02-sol writes $\mu\in\mathbb R^m$ for a scalar.

## Facets

- statement
- derivation
- recognition
- applications
- optimality-template
- feasible-direction-cone-phantoms
- tangent-cone-via-sequences
- tangent-cone-closed
- normal-cone-polar-closed-convex
- T-equals-closure-of-K-for-convex
- convex-sufficiency
- first-order-cannot-tell-min-from-max
- unconstrained-special-case
- projection-onto-affine-subspace
- cones-at-nonsmooth-boundary-points

## Miss notes

<!-- lg.py and Claude append short notes here about what went wrong in reviews. -->
