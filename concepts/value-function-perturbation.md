---
id: value-function-perturbation
title: Perturbation and the value function: levels of strong duality, Slater, shadow prices
areas: [6.7220]
prereqs: [lagrangian-duality, convex-conjugate-duality]
confusable: [convex-conjugate-duality]
shares_idea: [constraint-qualifications, existence-coercivity-weierstrass, optimal-power-flow, adjoint-method, implicit-differentiation, tikhonov-regularization]
sources: [sources/6.7220/lec08-saddle-points-strong-duality-and-duality-tower.pdf#p1, sources/6.7220/lec08-saddle-points-strong-duality-and-duality-tower.pdf#p4, sources/6.7220/lec08-saddle-points-strong-duality-and-duality-tower.pdf#p5, sources/6.7220/lec08-saddle-points-strong-duality-and-duality-tower.pdf#p6, sources/6.7220/lec08-saddle-points-strong-duality-and-duality-tower.pdf#p7, sources/6.7220/lec09-polarity-conjugacy-and-value-function.pdf#p1, sources/6.7220/lec09-polarity-conjugacy-and-value-function.pdf#p8, sources/6.7220/lec09-polarity-conjugacy-and-value-function.pdf#p9, sources/6.7220/lec09-polarity-conjugacy-and-value-function.pdf#p10, sources/6.7220/lec10-value-function-subdifferential-and-strong-duality.pdf#p1, sources/6.7220/lec10-value-function-subdifferential-and-strong-duality.pdf#p2, sources/6.7220/lec10-value-function-subdifferential-and-strong-duality.pdf#p3, sources/6.7220/lec10-value-function-subdifferential-and-strong-duality.pdf#p4, sources/6.7220/lec10-value-function-subdifferential-and-strong-duality.pdf#p5, sources/6.7220/lec10-value-function-subdifferential-and-strong-duality.pdf#p6, sources/6.7220/lec10-value-function-subdifferential-and-strong-duality.pdf#p7, sources/6.7220/lec10-value-function-subdifferential-and-strong-duality.pdf#p8, sources/6.7220/lec10-value-function-subdifferential-and-strong-duality.pdf#p9, sources/6.7220/lec11-optimal-power-flow-qcqp-and-sdp.pdf#p2, sources/6.7220/lec12-midterm-review.pdf#p30, sources/6.7220/lec12-midterm-review.pdf#p31, sources/6.7220/lec12-midterm-review.pdf#p32, sources/6.7220/rec05.pdf#p2, sources/6.7220/rec05.pdf#p6, sources/6.7220/rec05-sol.pdf#p3, sources/6.7220/rec06.pdf#p1, sources/6.7220/rec06-sol.pdf#p1, sources/6.7220/rec06-sol.pdf#p2, sources/6.7220/rec06-sol.pdf#p3, sources/6.7220/pset3-sol.pdf#p8, sources/6.7220/pset3-sol.pdf#p9, sources/6.7220/pset4-sol.pdf#p2, sources/6.7220/pset4-sol.pdf#p3, sources/6.7220/midterm-2026-sol.pdf#p3, sources/6.7220/midterm-2026-sol.pdf#p4, sources/6.7220/midterm-statistics.pdf#p1]
---

## Statement

The move: to decide whether strong duality holds, whether the dual attains, or what a multiplier means, **embed the problem in its perturbation family** and read everything off the regularity of the value function at $0$:
$$\phi(b)=\inf\{f(x):g_i(x)\le b_i,\ i\in[m]\},\qquad p^*=\phi(0).$$
$\phi$ is nonincreasing, and convex when $f,g_i$ are convex (lec10 §1.1). The dual is the best affine minorant of $\phi$ at $0$; multipliers are negative subgradients (shadow prices); Slater means $0\in\mathrm{int}\,\mathrm{dom}\,\phi$.

Key identities and the three levels (lec08 §1 table; lec09 (25)-(29); lec10 Thm 2.1, 3.4):
$$\boxed{d^*=\phi^{**}(0)\le\phi(0)=p^*,\qquad -\partial\phi(0)=\{\lambda\ge0:\ L_D(\lambda)=p^*\}}$$
- **Level 1** ($p^*=d^*$) $\iff\phi(0)=\phi^{**}(0)$, i.e. $\phi$ is closed (lower semicontinuous) at $0$ $\Leftarrow$ $\phi$ continuous at $0$.
- **Level 2** (Level 1 + a dual optimum) $\iff\partial\phi(0)\ne\emptyset$ $\Leftarrow$ $\phi$ differentiable at $0$.
- **Level 3** (Level 2 + a primal optimum) $\iff$ a saddle point of $L$ exists ([[lagrangian-duality]]). The extra ingredient is primal attainment, a Weierstrass fact, not a duality fact ([[existence-coercivity-weierstrass]]).
- **Slater** ($g(\hat x)<0$) ⇒ $0\in\mathrm{int}\,\mathrm{dom}\,\phi$ ⇒ (convex case) $\phi$ continuous and subdifferentiable at $0$ ⇒ Levels 1 and 2 (lec10 §4.1).

Read it as: the dual sees $\phi$ only through its supporting lines at $0$. Strong duality fails when $\phi$ jumps up at $0$ (no line reaches $\phi(0)$), dual attainment fails when the best line is vertical, and Slater rules out both by putting $0$ strictly inside the region where the perturbed problems are feasible.

## Why it works

1. **Every $\lambda\ge0$ gives an affine minorant** (lec10 (18)-(22)). For $g(x)\le b$: $f(x)\ge f(x)+\lambda^\top(g(x)-b)\ge\inf_z\{f(z)+\lambda^\top g(z)\}-\lambda^\top b=L_D(\lambda)-\lambda^\top b$. Take $\inf$ over $\{g(x)\le b\}$: $\phi(b)\ge L_D(\lambda)-\lambda^\top b$, a line with slope $-\lambda$ and intercept $L_D(\lambda)$ (lec10 Fig 2). The dual maximizes the intercept.
2. **Exactly: $\phi^*$ is minus the dual function** (lec10 (6)-(11)). For $\lambda\ge0$,
   $$\phi^*(-\lambda)=\sup_b\{-\lambda^\top b-\phi(b)\}=\sup_{x,b:\,g(x)\le b}\{-\lambda^\top b-f(x)\}=\sup_x\{-f(x)-\lambda^\top g(x)\}=-L_D(\lambda),$$
   taking $b=g(x)$ in the inner sup (the smallest allowed $b$, since $-\lambda^\top b$ decreases in $b$). For $\lambda$ with a negative component, $\phi^*(-\lambda)=+\infty$ because $\phi$ is nonincreasing (send that $b_i\to+\infty$; lec09 (16)-(23)).
3. **Dual = biconjugate at 0** (lec10 (14)-(16)): $\phi^{**}(0)=\sup_\nu\{-\phi^*(\nu)\}=\sup_{\lambda\ge0}L_D(\lambda)=d^*$. Weak duality is $\phi^{**}\le\phi$ ([[convex-conjugate-duality]]). For convex $\phi$, $\phi^{**}=\mathrm{cl}\,\phi$, so Level 1 is closedness at $0$ (lec10 Remark 2.2).
4. **Level 2 ⇔ $\partial\phi(0)\ne\emptyset$** (lec10 Thm 3.4).
   - (⇒, proved in the notes) For each $u$, weak duality for the problem perturbed to $b=u$ gives $\phi(u)\ge\sup_{\lambda\ge0}\{L_D(\lambda)-\lambda^\top u\}\ge L_D(\lambda^*)-\lambda^{*\top}u=\phi(0)+(-\lambda^*)^\top u$. So $-\lambda^*\in\partial\phi(0)$.
   - (⇐, filled in; taught directly) Let $s\in\partial\phi(0)$. Monotonicity forces $\lambda:=-s\ge0$ (if $s_i>0$, increasing $b_i$ would have to increase $\phi$). For any $x$ with $g(x)$ in $\mathrm{dom}\,\phi$: $f(x)\ge\phi(g(x))\ge\phi(0)-\lambda^\top g(x)$, so $L_D(\lambda)=\inf_x\{f(x)+\lambda^\top g(x)\}\ge p^*\ge d^*$. Hence $\lambda$ is dual optimal and $p^*=d^*$.
5. **Slater chain** (lec10 §4.1). $g(\hat x)<0$ means $\hat x$ stays feasible for all $b$ near $0$, so $\phi<+\infty$ on a neighbourhood: $0\in\mathrm{int}\,\mathrm{dom}\,\phi$. A convex function is continuous and subdifferentiable at interior points of its domain (stated facts), giving Levels 1 and 2.
6. **Shadow prices** (lec09 §4.4, lec10 §3.2.1). From $-\lambda^*\in\partial\phi(0)$: $\phi(\delta)\ge\phi(0)-\lambda^{*\top}\delta$, and $\phi(\delta)\approx\phi(0)-\lambda^{*\top}\delta$ when $\phi$ is differentiable. Relaxing constraint $i$ by $\delta_i$ improves the optimum by about $\lambda_i^*\delta_i$.

## Variants and scaling up

- **Duality gap = Fenchel-Young gap** (lec09 §4.5; lec10 Remark 2.2(4)): with a dual optimum $\lambda^*$, $p^*-d^*=\phi(0)+\phi^*(-\lambda^*)-0^\top(-\lambda^*)=\Delta_\phi(0,-\lambda^*)$.
- **Nonconvex problems**: $\phi^{**}=\mathrm{cl}\,\mathrm{conv}\,\phi$, so a gap comes from non-closedness or non-convexity of $\phi$ at $0$ (lec09 Remark 4.2(3)).
- **What Slater does not give** (lec10 §4.2): Level 3 (needs primal attainment), and it is not necessary (Levels 1-2 can hold without it, e.g. linear constraints).
- **Slater holds at all $b$ near 0**, so strong duality holds for every nearby perturbed problem (lec09 Remark 4.2(1)).
- **Reformulation changes $\phi$**: $\{x^2\le0\}$ and $\{x\le0,-x\le0\}$ describe the same set but have different value functions and different levels (rec06 Ex 1.4).
- **Sign conventions** (confusable traps): lec09 (25) writes $\phi^*(\lambda)=-L_D(-\lambda)$ on $\lambda\le0$, lec10 (5) writes $\phi^*(-\lambda)=-L_D(\lambda)$; lec09 §4.4 calls $\lambda_i^*$ the shadow price, lec10 §3.2.1 calls $-\lambda_i^*$ the shadow price (same content, different sign of "change"); rec05 perturbs by tightening ($x_1+x_2\ge1+b$, i.e. $g\le-b$), so there $\phi'(0)=+\lambda^*$.
- **Duality tower** (lec08 §4, Table 1, Fig 2): sets (polar, $K=K^{\circ\circ}$) → functions (conjugate, $f=f^{**}$) → optimization ($p^*=d^*$ in three levels), resting on projection → strong separation → H-representation ([[convex-separation-farkas]]). This concept is the top floor.
- **Cross-course (not in the 6.7220 notes; taught directly)**: the derivative of an optimal value with respect to constraint data equals the multiplier, which is the adjoint/sensitivity statement behind [[adjoint-method]] and [[implicit-differentiation]]; for a norm budget $t$, $\lambda^*(t)$ is the Tikhonov parameter matching the penalized problem ([[tikhonov-regularization]]); locational marginal prices are $\partial\phi$ with respect to demand ([[optimal-power-flow]]).

## Recognition

- "Does strong duality hold? Is the dual attained?" for a problem where Slater fails or the feasible set is degenerate: compute $\phi(b)$ for small $b$ and look at $0$.
- "What does the multiplier mean?" / sensitivity of the optimal value to a constraint level: $-\lambda^*\in\partial\phi(0)$.
- A dual optimum exists but the values differ, or the values agree but no multiplier exists: distinguish closedness (Level 1) from subdifferentiability (Level 2).
- A problem posed as a family ($\phi(t)=\min\{\dots:\ \dots\le t\}$): read levels and multipliers off the graph.

## Applications

- **Strong duality without a saddle point** (lec08 Ex 3.1; lec10 §5): $\inf\{x:x^2\le0\}$ has $\phi(b)=-\sqrt b$ for $b\ge0$, $+\infty$ for $b<0$. $L_D(\lambda)=-\frac1{4\lambda}$, $d^*=0=p^*$ (Level 1, $\phi$ continuous from the right at $0$) but no finite $\lambda$ attains it (Level 2 fails: vertical tangent $\phi'(0^+)=-\infty$); Slater fails since $0$ is on the boundary of $\mathrm{dom}\,\phi$ (sources/6.7220/lec08-saddle-points-strong-duality-and-duality-tower.pdf#p4, sources/6.7220/lec08-saddle-points-strong-duality-and-duality-tower.pdf#p5, sources/6.7220/lec10-value-function-subdifferential-and-strong-duality.pdf#p8, sources/6.7220/lec10-value-function-subdifferential-and-strong-duality.pdf#p9).
- **[rec] rec06 Ex 1.1-1.4** (official solution): the same problem perturbed, $d^*(b)=\sup_{\lambda>0}\{-\frac1{4\lambda}-\lambda b\}=-\sqrt b$ with $\lambda^*(b)=\frac1{2\sqrt b}\to\infty$ as $b\to0^+$ (the shadow price blows up at the edge of the domain); level table for $b>0$, $b=0$, $b<0$; rewriting as $x\le0,-x\le0$ restores all three levels with $\lambda^*=(0,1)$ (sources/6.7220/rec06-sol.pdf#p1, sources/6.7220/rec06-sol.pdf#p2, sources/6.7220/rec06-sol.pdf#p3).
- **[pset] pset3 P3, a gap from a jump** (25 pt, official solution): $\inf\{e^{-x}:x^2/y\le0\}$ on $y>0$ has $\phi=+\infty,1,0$ on $b<0,=0,>0$; $\phi^*(\lambda)=0$ for $\lambda\le0$, $+\infty$ otherwise; $\phi^{**}(0)=0$, so the gap is $1$. Every $\lambda\ge0$ is dual optimal ($L_D\equiv0$) yet $\partial\phi(0)=\emptyset$: dual attainment with a gap is not Level 2 (sources/6.7220/pset3-sol.pdf#p8, sources/6.7220/pset3-sol.pdf#p9); same shape as lec10 Fig 3 (sources/6.7220/lec10-value-function-subdifferential-and-strong-duality.pdf#p5).
- **[rec] Shadow price check** (rec05 Ex 0.2(e)-(f), official solution): $\phi(b)=\frac{(1+b)^2}2$ for $b\ge-1$; $\phi'(0)=1=\lambda^*$ (tightening convention) (sources/6.7220/rec05-sol.pdf#p3).
- **[exam] midterm P2.5** (20 pt, official solution, mean 81%): $\phi(t)=\min\{(x-2)^2+(y-2)^2:x+y\le t\}=\frac{(t-4)^2}2$ for $t\le4$, $0$ for $t>4$. At $t=4$: $4\in\mathrm{int}\,\mathrm{dom}\,\phi$ gives Levels 1-2, and $0\in\partial\phi(4)$, so $\lambda^*=0$ (sources/6.7220/midterm-2026-sol.pdf#p3, sources/6.7220/midterm-2026-sol.pdf#p4, sources/6.7220/midterm-statistics.pdf#p1). Worked check (computed here from the given $\phi$): at the original level $t=1$, $\phi'(1)=1-4=-3$, so $\lambda^*=-\phi'(1)=3$, matching the KKT multiplier of P2.2 ([[kkt-conditions]]).
- **LMPs as shadow prices** (lec11 §1.4, sources/6.7220/lec11-optimal-power-flow-qcqp-and-sdp.pdf#p2; [[optimal-power-flow]]).
- **[pset] pset4 P1.5** (official solution): Slater for the SDP relaxation puts $0$ in the interior of the domain of its value function, so $\phi$ is continuous there and $d_L=\phi^{**}(0)=\phi(0)=p^*_{SDP}$ (sources/6.7220/pset4-sol.pdf#p2, sources/6.7220/pset4-sol.pdf#p3; [[sdp-relaxation]]).
- **Gap = Fenchel-Young gap; nonconvex sources of a gap** (lec09 §4.5, Remark 4.2, sources/6.7220/lec09-polarity-conjugacy-and-value-function.pdf#p9, sources/6.7220/lec09-polarity-conjugacy-and-value-function.pdf#p10).
- **Slater revisited and its limits** (lec10 §4, sources/6.7220/lec10-value-function-subdifferential-and-strong-duality.pdf#p7, sources/6.7220/lec10-value-function-subdifferential-and-strong-duality.pdf#p8); review checklist (sources/6.7220/lec12-midterm-review.pdf#p32).

Note (errata): lec09 (16)-(17) write "$y_i>0$" for $\lambda_i>0$. lec09 Fig 6's caption labels the plot $\phi(b)=-\sqrt b$ although the figure (gap 1) is the jump example; lec10 Fig 3 corrects it with $\phi(0)=1$. lec10 §1.1 asserts $\phi$ is convex without assuming $f,g_i$ convex (its Ex 1.1 needs that). lec10 Thm 3.4 states "if and only if" but proves only Level 2 ⇒ $\partial\phi(0)\ne\emptyset$ (converse filled in above).

## Facets

- statement
- derivation
- recognition
- applications
- perturbation-family
- phi-nonincreasing-and-convex
- affine-minorant-picture
- conjugate-of-phi-is-minus-dual
- dual-is-biconjugate-at-0
- level1-closedness
- level2-subdifferentiability
- level3-needs-attainment
- slater-is-interior-of-domain
- what-slater-does-not-give
- shadow-price
- multiplier-blowup-at-boundary
- gap-is-fenchel-young-gap
- gap-sources-nonclosed-or-nonconvex
- dual-attains-but-gap
- reformulation-changes-phi
- duality-tower-map

## Miss notes

<!-- lg.py and Claude append short notes here about what went wrong in reviews. -->
