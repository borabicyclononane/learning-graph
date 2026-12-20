---
id: convexity-calculus
title: Certifying convexity by construction: epigraphs and convexity-preserving operations
areas: [6.7220]
prereqs: []
confusable: [convex-function-characterizations]
shares_idea: [convex-conjugate-duality, lagrangian-duality, variational-representation-logz]
sources: [sources/6.7220/lec02-a-primer-on-convexity-1-convex-sets.pdf#p2, sources/6.7220/lec02-a-primer-on-convexity-1-convex-sets.pdf#p5, sources/6.7220/lec03-a-primer-on-convexity-2-convex-functions.pdf#p1, sources/6.7220/lec03-a-primer-on-convexity-2-convex-functions.pdf#p2, sources/6.7220/lec03-a-primer-on-convexity-2-convex-functions.pdf#p8, sources/6.7220/lec03-a-primer-on-convexity-2-convex-functions.pdf#p9, sources/6.7220/lec03-a-primer-on-convexity-2-convex-functions.pdf#p10, sources/6.7220/rec01-sol.pdf#p1, sources/6.7220/rec01-sol.pdf#p2, sources/6.7220/rec01-sol.pdf#p3, sources/6.7220/rec01-sol.pdf#p8, sources/6.7220/rec01-sol.pdf#p9, sources/6.7220/rec01-sol.pdf#p10, sources/6.7220/rec02-sol.pdf#p1, sources/6.7220/rec02-sol.pdf#p2, sources/6.7220/pset1-sol.pdf#p4, sources/6.7220/pset1-sol.pdf#p5, sources/6.7220/pset1-sol.pdf#p12, sources/6.7220/pset1-sol.pdf#p13, sources/6.7220/pset1-sol.pdf#p14, sources/6.7220/lec07-lagrangian-dual-strong-duality-and-kkt.pdf#p3, sources/6.7220/lec09-polarity-conjugacy-and-value-function.pdf#p4, sources/6.7220/pset3-sol.pdf#p8, sources/6.7220/lec14-sdp-relaxation-duality-relations-and-conic-optimization.pdf#p4]
---

## Statement

The move: to prove a set or function is convex, **don't check Jensen directly. Build it from known convex pieces with operations that preserve convexity**, and move between functions and sets through the epigraph.

Epigraph rule (lec03 Thm 1.3): for convex $\Omega$ and $f:\Omega\to\mathbb R$ with $\mathrm{epi}(f)=\{(x,t)\in\Omega\times\mathbb R:f(x)\le t\}$,
$$\boxed{f\ \text{convex}\iff\mathrm{epi}(f)\ \text{convex},\qquad \mathrm{epi}\big(\max_if_i\big)=\bigcap_i\mathrm{epi}(f_i)}$$

Operations that preserve convexity of functions (lec03 Thm 5.1):
1. nonnegative weighted sums $\sum_iw_if_i$, $w_i\ge0$;
2. pointwise maximum (and, by the same epigraph argument, pointwise supremum over any index set);
3. composition with an affine map, $g(x)=f(Ax+b)$;
4. partial minimization $g(x)=\inf_{y\in\Omega}f(x,y)$ for jointly convex $f$, convex nonempty $\Omega$, and $f(x,\cdot)$ bounded below.

Operations that preserve convexity of sets: arbitrary intersections, Minkowski sums, linear images (projections). $\mathrm{conv}(S)$ is the smallest convex set containing $S$, and $S$ is convex iff $S=\mathrm{conv}(S)$ (lec02 Prop 5.4-5.5).

Read it as: "max of functions = intersection of epigraphs" and "min over a variable = projection of the epigraph". Most convexity proofs in the course are one line once the object is written as a sup of affine functions, an affine composition, or a partial minimum.

## Why it works

1. **Epigraph rule.** (⇒) for $(x_i,t_i)\in\mathrm{epi}f$: $f(\lambda x_1+(1-\lambda)x_2)\le\lambda f(x_1)+(1-\lambda)f(x_2)\le\lambda t_1+(1-\lambda)t_2$. (⇐) $(x_i,f(x_i))\in\mathrm{epi}f$, and a convex combination of them stays in $\mathrm{epi}f$, which is Jensen (lec03 p1).
2. **Pointwise max** (lec03 (35)-(37)): $\max_if_i(x)\le t\iff f_i(x)\le t\ \forall i$, so $\mathrm{epi}(\max_if_i)=\bigcap_i\mathrm{epi}(f_i)$, an intersection of convex sets. Nothing uses finiteness of the index set, which is why a supremum of affine functions is convex.
3. **Partial minimization, $\epsilon$-argument** (lec03 (38)-(41)): choose $y_i\in\Omega$ with $f(x_i,y_i)\le g(x_i)+\epsilon$ (possible because $g(x_i)>-\infty$). Then
   $$g(\lambda x_1+(1-\lambda)x_2)\le f(\lambda x_1+(1-\lambda)x_2,\ \lambda y_1+(1-\lambda)y_2)\le\lambda f(x_1,y_1)+(1-\lambda)f(x_2,y_2)\le\lambda g(x_1)+(1-\lambda)g(x_2)+\epsilon.$$
   The first step uses that $\lambda y_1+(1-\lambda)y_2\in\Omega$ (convex $\Omega$); the second is joint convexity. Let $\epsilon\to0$.
4. **Partial minimization, epigraph picture** (rec02-sol Remark 1.4): when the inf is attained, $\mathrm{epi}\,g$ is the projection of $\mathrm{epi}\,f$ onto $(x,t)$, a linear image of a convex set. When it is not attained, rec02-sol says $\mathrm{epi}\,g$ is the closure of that projection; precisely, with $P$ the projection, $P\subseteq\mathrm{epi}\,g=\{(x,t):(x,t+\epsilon)\in P\ \forall\epsilon>0\}\subseteq\mathrm{cl}\,P$, an intersection of shifted copies of the convex set $P$, hence convex (equality with $\mathrm{cl}\,P$ needs $g$ lower semicontinuous) (taught directly).
5. **Convex hull** (lec02 Prop 5.4): the intersection $C$ of all convex supersets of $S$ contains every convex combination of points of $S$, and $\mathrm{conv}(S)$ is itself such a superset, so $C=\mathrm{conv}(S)$. That $\mathrm{conv}(S)$ is convex (finite combinations of finite combinations) is proved by induction (rec01-sol p1-3).

## Variants and scaling up

- **Level sets.** Lower level sets of a convex $f$ are convex (lec03 Prop 1.5). The converse is false: $f$ with all lower level sets convex is only quasiconvex (lec03 Ex 1.7), e.g. $\sqrt{|x|}$ (taught directly).
- **Norms**: convex by the triangle inequality and homogeneity; the norm ball is a lower level set and the norm cone $\{(x,t):\|x\|\le t\}$ is the epigraph (lec03 Prop 4.2, Ex 4.5).
- **Perspective**: $x^2/y$ on $y>0$ is the perspective of $x^2$, hence convex (pset3-sol P3.1, p8). (The perspective rule is cited there, not proved in the notes.)
- **Duality uses this constantly**: the Lagrangian dual function is concave as an infimum of functions affine in $\lambda$ (lec07 Lemma 1.8; [[lagrangian-duality]]); a conjugate $f^*(y)=\sup_x\{y^\top x-f(x)\}$ is convex as a supremum of affine functions of $y$ (lec09 Prop 3.5; [[convex-conjugate-duality]]); $\mathbb S^n_+=\bigcap_v\{M:\langle M,vv^\top\rangle\ge0\}$ is closed convex as an intersection of halfspaces (lec14 Prop 2.11).
- **Cross-course (6.7810)**: $\log Z(\theta)=\sup_q\{\theta^\top\mathbb E_q\phi+H(q)\}$ is a supremum of functions affine in $\theta$, so $\log Z$ is convex by rule 2 ([[variational-representation-logz]]).
- **Contrast with [[convex-function-characterizations]]**: those test convexity by derivatives along lines; this concept builds convexity without derivatives, which is the only option for nonsmooth or extended-valued functions.

## Recognition

- A function defined by a max/sup over a family (eigenvalues, support functions, dual functions, conjugates): pointwise-sup rule.
- A function defined by "inf over some variables" (distance to a set, value functions, marginalized objectives): partial minimization, and check joint convexity first.
- A set defined by a parameterized family of linear inequalities ($v^\top Xv\ge0\ \forall v$): intersection of halfspaces.
- A sum of sets or the image of a set: Minkowski sum, linear image.
- When derivatives are unavailable or messy, prefer this to Hessian tests.

## Applications

- **$\lambda_{\max}(X)=\max_{\|v\|=1}v^\top Xv$** is a supremum of linear functions of $X$, hence convex (lec03 Ex 5.2, sources/6.7220/lec03-a-primer-on-convexity-2-convex-functions.pdf#p9); extending the max rule to infinitely many functions is lec03 Ex 5.3 (sources/6.7220/lec03-a-primer-on-convexity-2-convex-functions.pdf#p10).
- **[rec] Partial minimization two ways** (rec02 Ex 1.3, official solution): the $\epsilon$-proof via the epigraph and the example $\inf_y x^2+y^2=x^2$ (sources/6.7220/rec02-sol.pdf#p1, sources/6.7220/rec02-sol.pdf#p2).
- **[pset] pset1 P4.2, distance to a set** (official solution): $\mathrm{dist}(x,S)=\min_{y\in S}\|x-y\|$ is convex for convex $S$, by (a) partial minimization of the jointly convex $\|x-y\|$ and (b) the epigraph as the projection of $\{(x,y,t):y\in S,\|x-y\|\le t\}$; (c) for a ball, $\max(\|x-c\|-r,0)$; (d) for $S=\{(\pm1,0)\}$ it is not convex: $0$ at both points, $1$ at the midpoint (sources/6.7220/pset1-sol.pdf#p12, sources/6.7220/pset1-sol.pdf#p13, sources/6.7220/pset1-sol.pdf#p14).
- **[pset] pset1 P2, sets** (official solution): Minkowski sums $B_2(0,1)+B_2((0,2),2)=B_2((0,2),3)$ and segment + segment = unit square; $\mathbb R^n_+$ and the copositive cone $\{X\in\mathbb S^n:v^\top Xv\ge0\ \forall v\ge0\}$ are convex cones (sources/6.7220/pset1-sol.pdf#p4, sources/6.7220/pset1-sol.pdf#p5).
- **[rec] rec01, sets** (official solution): conv(S) is minimal and the finite-combination lemma by induction; polyhedra are intersections of halfspaces (sources/6.7220/rec01-sol.pdf#p1, sources/6.7220/rec01-sol.pdf#p2, sources/6.7220/rec01-sol.pdf#p3, sources/6.7220/rec01-sol.pdf#p8, sources/6.7220/rec01-sol.pdf#p9, sources/6.7220/rec01-sol.pdf#p10).
- **Norm balls and norm cones** (lec03 Prop 4.2, Ex 4.5, sources/6.7220/lec03-a-primer-on-convexity-2-convex-functions.pdf#p8); lower level sets convex but converse false (lec03 Prop 1.5, Ex 1.6-1.7, sources/6.7220/lec03-a-primer-on-convexity-2-convex-functions.pdf#p2).
- **Dual function concave** (lec07 Lemma 1.8, sources/6.7220/lec07-lagrangian-dual-strong-duality-and-kkt.pdf#p3) and **conjugate convex** (lec09 Prop 3.5, sources/6.7220/lec09-polarity-conjugacy-and-value-function.pdf#p4).
- **PSD cone closed convex** as an intersection of halfspaces $\langle M,vv^\top\rangle\ge0$ (lec14 Prop 2.11, sources/6.7220/lec14-sdp-relaxation-duality-relations-and-conic-optimization.pdf#p4).
- **Quadratic-over-linear** $x^2/y$ as a perspective (pset3-sol P3.1, sources/6.7220/pset3-sol.pdf#p8).

Note (errata): lec03 Thm 5.1(3) writes $A\in\mathbb R^{n\times m}$, $b\in\mathbb R^m$ for $g(x)=f(Ax+b)$ with $f:\mathbb R^n\to\mathbb R$; it should be $b\in\mathbb R^n$. pset1-sol P2.1(a) writes $z_1=x_1+y_2$ for $z_1=x_1+y_1$.

## Facets

- statement
- derivation
- recognition
- applications
- epigraph-rule
- pointwise-sup-is-intersection-of-epigraphs
- partial-minimization
- affine-composition
- nonnegative-sum
- intersection-of-convex-sets
- minkowski-sum
- linear-image-projection
- convex-hull-minimality
- finite-convex-combinations-induction
- level-sets-convex-converse-false
- norm-ball-and-norm-cone

## Miss notes

<!-- lg.py and Claude append short notes here about what went wrong in reviews. -->
