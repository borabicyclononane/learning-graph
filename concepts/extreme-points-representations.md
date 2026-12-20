---
id: extreme-points-representations
title: Inner vs outer descriptions: extreme points, Krein-Milman, exposed faces
areas: [6.7220]
prereqs: [convexity-calculus, convex-separation-farkas]
confusable: []
shares_idea: [wasserstein-distance, tree-reparameterization, sdp-relaxation]
sources: [sources/6.7220/lec02-a-primer-on-convexity-1-convex-sets.pdf#p5, sources/6.7220/lec02-a-primer-on-convexity-1-convex-sets.pdf#p6, sources/6.7220/lec02-a-primer-on-convexity-1-convex-sets.pdf#p7, sources/6.7220/lec02-a-primer-on-convexity-1-convex-sets.pdf#p8, sources/6.7220/rec01.pdf#p3, sources/6.7220/pset1.pdf#p4, sources/6.7220/pset1-sol.pdf#p1, sources/6.7220/pset1-sol.pdf#p2, sources/6.7220/pset1-sol.pdf#p6, sources/6.7220/pset1-sol.pdf#p7, sources/6.7220/pset1-sol.pdf#p8, sources/6.7220/pset1-sol.pdf#p9, sources/6.7220/lec06-polar-cone-farkas-and-kkt.pdf#p4, sources/6.7220/lec01-introduction.pdf#p7, sources/6.7220/pset4-sol.pdf#p1, sources/6.7220/pset4-sol.pdf#p2]
---

## Statement

The move: describe a convex set **from inside by its extreme points** (V-representation) rather than from outside by halfspaces (H-representation). To optimize a **linear** function over a compact convex set, look only at extreme points and exposed faces.

Definitions (lec02 Def 6.1; pset1 P3.2). $x\in S$ is **extreme** if $x=\lambda a+(1-\lambda)b$ with $\lambda\in(0,1)$, $a,b\in S$ forces $a=b=x$. A **supporting hyperplane** $H$ of $S$ has $S$ in one closed halfspace and meets the boundary of $S$; $H\cap S$ is an **exposed face**.

Three facts:
- (i) lec02 Thm 6.3: if $\min\{c^\top x:x\in S\}$ over a nonempty closed convex $S$ has a **unique** minimizer $x^*$, then $x^*$ is extreme.
- (ii) Krein-Milman (lec02 Thm 7.1):
$$\boxed{S\subseteq\mathbb R^n\ \text{compact convex}\ \Longrightarrow\ S=\mathrm{conv}(\mathrm{ext}\,S)}$$
- (iii) pset1 P3.3(b): the exposed faces of $S$ are exactly the sets $\arg\min_{x\in S}c^\top x$ as $c$ ranges over all directions (for which the min is attained).

Read it as: a linear objective "sees" a convex set only through its extreme points. A unique optimum is always a corner; a non-unique optimum is a whole exposed face; and the set is recoverable from its corners.

## Why it works

1. **Unique linear minimizer is extreme.** If $x^*=\lambda a+(1-\lambda)b$, linearity gives $c^\top x^*=\lambda c^\top a+(1-\lambda)c^\top b$. Both $c^\top a,c^\top b\ge c^\top x^*$, so both equal $c^\top x^*$; uniqueness gives $a=b=x^*$ (lec02 p6).
2. **Krein-Milman by induction on dimension** (lec02 p7). Reduce to full dimension (else work in the affine hull).
   - A boundary point $x$ has a supporting hyperplane $H$ (supporting hyperplane theorem, proved later in lec08 §5; see [[convex-separation-farkas]]). The face $F=H\cap S$ is compact convex of lower dimension, so by induction $x\in\mathrm{conv}(\mathrm{ext}\,F)$.
   - Extreme points of $F$ are extreme in $S$ (left as an exercise in the notes). Filled in (taught directly): if $e\in\mathrm{ext}\,F$ and $e=\lambda a+(1-\lambda)b$ with $a,b\in S$, then $c^\top a,c^\top b\ge\delta=c^\top e$ with a convex combination equal to $\delta$, so $a,b\in H\cap S=F$, and extremality in $F$ gives $a=b=e$.
   - An interior point lies on a chord $[a,b]$ through it with $a,b$ on the boundary, so it is a convex combination of boundary points, each already handled.
3. **Exposed face = argmin.** If $S\subseteq\{c^\top x\ge\delta\}$ and $F=\{x\in S:c^\top x=\delta\}$, then $c^\top x\ge\delta$ on $S$ with equality exactly on $F$, so $F=\arg\min_Sc^\top x$; conversely $\arg\min_Sc^\top x$ is cut out by $H=\{c^\top x=\min_Sc^\top x\}$ (pset1-sol p8-9).

## Variants and scaling up

- **Extreme but not exposed.** Fact (i) only finds extreme points that are *unique* minimizers for some $c$. A point where the boundary transitions from a flat edge to a curved arc is extreme but every supporting line there also contains the edge, so no $c$ isolates it (pset1 P3 below).
- **Representation changes complexity** (lec02 §7.3): for a polytope given by an H-rep vs a V-rep, the maximum-volume inscribed ellipsoid and the minimum-volume enclosing ellipsoid have opposite complexities. See the erratum below for which is which.
- **Polyhedral cones**: the polar cone formula turns an H-rep $\{d:Gd\le0\}$ into the V-rep $\mathrm{cone}(G_1,\dots,G_m)$ of the polar. lec06 Remark 3.5 asks whether every polyhedral cone has both representations (Minkowski-Weyl; not proved in the notes) ([[convex-separation-farkas]]).
- **Convex hulls of nonconvex sets in relaxations**: the convex hull of the rank-one set $\{\bar x\bar x^\top:\bar x_{n+1}=1\}$ is $\{\bar X\succeq0,\bar X_{n+1,n+1}=1\}$, and a linear function has the same inf over a set and its convex hull (pset4-sol P1.2-1.3). This is why SDP relaxations lose nothing for linear objectives over the hull ([[sdp-relaxation]]). The completely positive cone $\mathrm{conv}\{vv^\top:v\ge0\}$ is a V-rep of a convex but hard cone (lec01 Ex 2.3).
- **Cross-course (taught directly)**: Birkhoff: the extreme points of the doubly stochastic matrices are the permutation matrices, so a linear objective (e.g. the $W_2$ cost between two equal-size point clouds) is minimized at a permutation ([[wasserstein-distance]]). The marginal polytope is a V-rep, and the local polytope is an H-rep outer relaxation of it ([[tree-reparameterization]]).

## Recognition

- "Minimize a linear function over a convex set": candidates are extreme points; if the solution is not unique, it is an exposed face.
- "Find all extreme points / exposed faces" of a hull: parametrize supporting hyperplanes by their normal and see what each touches.
- A relaxation that replaces a nonconvex set by its convex hull under a linear objective: inf over $S$ = inf over $\mathrm{conv}\,S$.
- A complexity question that depends on how a polytope is given (vertices vs inequalities).

## Applications

- **[pset] pset1 P1.2, simplex** (official solution): $\mathrm{ext}(\Delta^{n-1})=\{e_j\}$; a non-vertex $p$ is the average of $p\pm\frac\epsilon2(e_i-e_j)$; the open simplex has no extreme points (sources/6.7220/pset1-sol.pdf#p1, sources/6.7220/pset1-sol.pdf#p2; lec02 Ex 6.2, sources/6.7220/lec02-a-primer-on-convexity-1-convex-sets.pdf#p6).
- **[pset] pset1 P3, $S=\mathrm{conv}(\{(-2,0)\}\cup B_2(0,1))$** (25 pt, official solution): tangent points $T_\pm=(-\frac12,\pm\frac{\sqrt3}2)$ from $\cos\theta(\cos\theta+2)+\sin^2\theta=0$; exposed faces are single arc points, $\{A\}$, $[A,T_+]$, $[A,T_-]$; $T_\pm$ are extreme but not exposed, so Thm 6.3 can never find them (the only supporting normal at $T_+$ is $\propto(-1,\sqrt3)$, which also supports the whole edge); exposed faces = argmin sets of linear functionals (sources/6.7220/pset1-sol.pdf#p6, sources/6.7220/pset1-sol.pdf#p7, sources/6.7220/pset1-sol.pdf#p8, sources/6.7220/pset1-sol.pdf#p9).
- **Krein-Milman proof** (sources/6.7220/lec02-a-primer-on-convexity-1-convex-sets.pdf#p7) and **Thm 6.3 proof** (sources/6.7220/lec02-a-primer-on-convexity-1-convex-sets.pdf#p6).
- **Ellipsoid containment complexity** (lec02 Table 1, sources/6.7220/lec02-a-primer-on-convexity-1-convex-sets.pdf#p8).
- **H-rep vs V-rep of polyhedral cones** (lec06 Remark 3.5, sources/6.7220/lec06-polar-cone-farkas-and-kkt.pdf#p4).
- **Completely positive cone** as a V-rep (lec01 Ex 2.3, sources/6.7220/lec01-introduction.pdf#p7).
- **[pset] pset4 P1.2-1.3** (official solution): inf of a linear function over $S$ equals that over $\mathrm{conv}\,S$; convex hull of the rank-one lifting set (sources/6.7220/pset4-sol.pdf#p1, sources/6.7220/pset4-sol.pdf#p2; [[sdp-relaxation]]).

Note (errata): lec02 Table 1 (p8) has its entries swapped. Maximum-volume inscribed ellipsoid is polynomially solvable (a convex log-det problem) for an H-polytope and hard for a V-polytope; minimum-volume enclosing ellipsoid is polynomially solvable for a V-polytope and hard for an H-polytope (from Boyd-Vandenberghe §8.4 as checked in the U03 proposal; not in a local file). The Krein-Milman proof in lec02 uses the supporting hyperplane theorem before it is proved (lec08 §5).

## Facets

- statement
- derivation
- recognition
- applications
- extreme-point-definition
- unique-linear-minimizer-is-extreme
- krein-milman-induction
- extreme-point-of-face-is-extreme
- exposed-vs-extreme
- exposed-face-equals-argmin
- h-rep-vs-v-rep
- representation-dependent-complexity
- linear-inf-over-convex-hull

## Miss notes

<!-- lg.py and Claude append short notes here about what went wrong in reviews. -->
