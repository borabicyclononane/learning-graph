---
id: existence-coercivity-weierstrass
title: Existence of minimizers: cut down to a compact set (Weierstrass)
areas: [6.7220, math-foundations]
prereqs: []
confusable: []
shares_idea: [lagrangian-derivation, convex-separation-farkas, weak-formulation-lax-milgram]
sources: [sources/6.7220/lec01-introduction.pdf#p2, sources/6.7220/lec01-introduction.pdf#p3, sources/6.7220/lec01-introduction.pdf#p4, sources/6.7220/rec01.pdf#p1, sources/6.7220/rec01-sol.pdf#p4, sources/6.7220/rec01-sol.pdf#p5, sources/6.7220/rec01-sol.pdf#p6, sources/6.7220/rec01-sol.pdf#p7, sources/6.7220/rec01-sol.pdf#p8, sources/6.7220/rec02-sol.pdf#p6, sources/6.7220/rec02-sol.pdf#p7, sources/6.7220/pset1.pdf#p1, sources/6.7220/pset1.pdf#p2, sources/6.7220/pset1-sol.pdf#p2, sources/6.7220/pset1-sol.pdf#p3, sources/6.7220/lec04-geometric-optimality-condition.pdf#p7, sources/6.7220/lec06-polar-cone-farkas-and-kkt.pdf#p7, sources/6.7220/lec07-lagrangian-dual-strong-duality-and-kkt.pdf#p3, sources/6.7220/lec08-saddle-points-strong-duality-and-duality-tower.pdf#p7]
---

## Statement

The move: to show a minimizer exists when the feasible set is unbounded or not closed, **shrink the problem to a compact set that must contain every minimizer** and apply Weierstrass there. The usual compact sets are a lower level set $L_{\le f(x_0)}(f)$ of a feasible point $x_0$, a ball around a feasible point, or the closure of the feasible set after extending $f$ continuously to it. If you extended to the closure, finish by showing the minimizer cannot sit on the added boundary.

Engine (lec01 Thm 1.5, Weierstrass EVT): for $V^*=\min\{f(x):x\in X\}$,
$$\boxed{f\ \text{continuous},\ X\ne\emptyset\ \text{compact}\ \Longrightarrow\ \text{a global minimizer exists and } V^*\text{ is finite}}$$
The level-set reduction: every minimizer lies in $L_{\le\alpha}(f)=\{x:f(x)\le\alpha\}=f^{-1}((-\infty,\alpha])$ for $\alpha=f(x_0)$. This set is closed because $f$ is continuous, so it is compact as soon as the objective bounds it, e.g. ridge regression (lec01 Ex 1.7):
$$\mu\|w\|^2\le f(w)=\|Xw-y\|^2+\mu\|w\|^2\le\alpha\ \Longrightarrow\ L_{\le\alpha}(f)\subseteq B\big(0,\sqrt{\alpha/\mu}\big).$$

Read it as: Weierstrass needs three things (continuity, closedness, boundedness). When the problem lacks boundedness, the objective usually supplies it through its level sets. When it lacks closedness, extend $f$ to the closure and then push the minimizer back inside.

## Why it works

1. **Minimizers live in any nonempty level set.** If $x_0$ is feasible and $\alpha=f(x_0)$, then any $x\notin L_{\le\alpha}$ has $f(x)>\alpha=f(x_0)$, so it cannot be a minimizer. A minimizer over $L_{\le\alpha}\cap X$ is therefore a minimizer over $X$ (rec01-sol Ex 1(d), Step 5, p7).
2. **Closedness is free.** For continuous $f$, $L_{\le\alpha}$ is the preimage of the closed set $(-\infty,\alpha]$, so it is closed (lec01 p4). Intersect with a closed $X$ and it stays closed.
3. **Boundedness comes from the objective.** Either a term like $\mu\|w\|^2$ dominates $f$ (ridge), or $f(x)\ge\|x\|^2$ (rec01-sol Ex 1(d): $\|x\|^2\le\|x\|^2+\|x-e_1\|^2\le1$). For projection, restrict to $B(z,\|x_0-z\|)\cap H$: anything outside the ball is farther from $z$ than $x_0$ (rec02-sol Ex 2.7, p6-7).
4. **Extend-then-push (pset1 P1.3).** The entropy-regularized problem $\min\sum_ic_ip_i+\mu\sum_ip_i\log p_i$ over the *open* simplex is continuous on a bounded but not closed set, so Weierstrass fails as stated.
   - Extend $\phi(x)=x\log x$ by $\phi(0)=0$. It is continuous at $0^+$: with $t=1/x$, $x\log x=-\ln t/t\to0$ (pset1-sol p2).
   - Apply Weierstrass to the extension $\tilde f$ on the closed simplex $\Delta^{n-1}$ (pset1-sol P1.3(c)).
   - Push off the boundary: if $x^*_i=0$, pick $j$ with $x^*_j>0$ and move mass $\epsilon$ from $j$ to $i$. Then
     $$\frac{\tilde f(x^*)-\tilde f(x^*+\epsilon e_i-\epsilon e_j)}{\epsilon}=c_j-c_i+\mu\big(\log(x^*_j-\epsilon)-\log\epsilon\big)+\mu x^*_j\frac{\log(x^*_j-\epsilon)-\log x^*_j}{-\epsilon}\ \xrightarrow{\epsilon\to0}\ +\infty,$$
     because $-\log\epsilon\to+\infty$, $\log(x^*_j-\epsilon)\to\log x^*_j$ stays bounded, and the last term tends to $\mu x^*_j\cdot\frac1{x^*_j}=\mu$. So a small move strictly improves $\tilde f$, which contradicts optimality. The minimizer is interior, and there $\tilde f=f$ (pset1-sol P1.3(d), p3).

## Variants and scaling up

- **Sufficient, not necessary.** $\min\{1/x:x\in(0,1]\}$ is attained at $x=1$ although $(0,1]$ is not closed (rec01-sol Ex 1(b), p4-5).
- **$\inf$ vs $\min$.** Write $\min$ only when attainment is known; otherwise $\inf$, which may be $\pm\infty$ (lec07 Remark 1.12, p3).
- **Bolzano-Weierstrass** (lec01 Thm 1.8, p4): every bounded sequence has a convergent subsequence. It is stated for later use on limit points of iterates.
- **In duality** the same existence step is what separates Level 2 from Level 3 strong duality: primal attainment is a Weierstrass statement, not a duality statement (lec08 p7; [[value-function-perturbation]]).
- **Infinite dimensions** (cross-course, not in 6.7220): the direct method of the calculus of variations replaces compactness by weak compactness plus weak lower semicontinuity and coercivity. This is the existence half of the Dirichlet principle behind [[weak-formulation-lax-milgram]].

## Recognition

- "Show the problem has a global minimum" or "is well defined" with an unbounded domain ($\mathbb R^n$, a halfspace, an affine set): find a feasible point and bound the level set or a ball.
- An open domain (open simplex, $x>0$) with a function that extends continuously to the boundary: extend, apply Weierstrass, then push off the boundary.
- A KKT or duality argument that starts with "let $x^*$ be optimal": existence has to be proved first (e.g. lec06 Ex 4.10 uses compactness before invoking KKT).

## Applications

- **The three failure modes** (lec01 Ex 1.6, p3): discontinuity ($1-x$ on $[0,1)$ with $f(1)=1$), non-closed set ($\min x$ on $(0,1)$), unbounded set ($e^{-x}$ on $x\ge0$, infimum $0$ not attained) (sources/6.7220/lec01-introduction.pdf#p3).
- **Ridge regression** (lec01 Ex 1.7): the regularizer bounds level sets; without it they can be unbounded when $d>n$ or the features are collinear (sources/6.7220/lec01-introduction.pdf#p3, sources/6.7220/lec01-introduction.pdf#p4).
- **[rec] rec01 Ex 1(a)-(d)** (official solution): (b) $1/x$ on $(0,1]$ attains its min although Weierstrass does not apply; (c) $e^{-x}$ on $[0,\infty)$ does not; (d) $\|x\|^2+\|x-e_1\|^2$: level set inside the unit ball, minimizer $e_1/2$ (sources/6.7220/rec01-sol.pdf#p4, sources/6.7220/rec01-sol.pdf#p5, sources/6.7220/rec01-sol.pdf#p6, sources/6.7220/rec01-sol.pdf#p7).
- **[rec] Projection onto a hyperplane exists** (rec02 Ex 2.7, official solution): restrict to $B(z,\|x_0-z\|)\cap H$ (sources/6.7220/rec02-sol.pdf#p6, sources/6.7220/rec02-sol.pdf#p7). Same for an affine set (lec04 Ex 3.13 "try it", sources/6.7220/lec04-geometric-optimality-condition.pdf#p7).
- **[pset] pset1 P1.3, entropy regularization on the open simplex** (official solution): extend, Weierstrass on $\Delta^{n-1}$, push off the boundary (sources/6.7220/pset1-sol.pdf#p2, sources/6.7220/pset1-sol.pdf#p3).
- **Before KKT**: $\min c^\top x$ s.t. $\frac12\|x\|^2\le\frac12$ has a minimizer by compactness, then KKT applies (lec06 Ex 4.10, sources/6.7220/lec06-polar-cone-farkas-and-kkt.pdf#p7; [[kkt-conditions]]).
- **Existence of the Euclidean projection onto a closed convex set** is exactly this step (lec08 Thm 5.1, Remark 5.3), the floor of the duality tower ([[convex-separation-farkas]]) (sources/6.7220/lec08-saddle-points-strong-duality-and-duality-tower.pdf#p7).
- **Link to 6.7810**: the push-off-the-boundary step is the rigorous form of "entropy forces an interior solution" in [[lagrangian-derivation]].

Note (errata): pset1-sol P1.3(d) eq. (5) has $-\mu\log(x^*_j-\epsilon)$; expanding $-(x^*_j-\epsilon)\log(x^*_j-\epsilon)$ gives $+\mu\epsilon\log(x^*_j-\epsilon)$, so the sign is $+$ (the term is bounded either way, so the conclusion stands).

## Facets

- statement
- derivation
- recognition
- applications
- weierstrass-three-hypotheses
- min-vs-inf
- level-set-restriction
- ball-around-feasible-point
- extend-to-closure-then-push-off-boundary
- sufficient-not-necessary
- bolzano-weierstrass

## Miss notes

<!-- lg.py and Claude append short notes here about what went wrong in reviews. -->
