---
id: sdp-relaxation
title: SDP relaxation of QCQPs and conic duality
areas: [6.7220]
prereqs: [lagrangian-duality, convex-conjugate-duality]
confusable: []
shares_idea: [gaussian-elimination-schur, value-function-perturbation, extreme-points-representations, interior-point-barrier, optimal-power-flow, line-search-globalization]
sources: [sources/6.7220/lec11-optimal-power-flow-qcqp-and-sdp.pdf#p4, sources/6.7220/lec11-optimal-power-flow-qcqp-and-sdp.pdf#p5, sources/6.7220/lec11-optimal-power-flow-qcqp-and-sdp.pdf#p6, sources/6.7220/lec11-optimal-power-flow-qcqp-and-sdp.pdf#p7, sources/6.7220/lec11-optimal-power-flow-qcqp-and-sdp.pdf#p8, sources/6.7220/lec14-sdp-relaxation-duality-relations-and-conic-optimization.pdf#p1, sources/6.7220/lec14-sdp-relaxation-duality-relations-and-conic-optimization.pdf#p2, sources/6.7220/lec14-sdp-relaxation-duality-relations-and-conic-optimization.pdf#p3, sources/6.7220/lec14-sdp-relaxation-duality-relations-and-conic-optimization.pdf#p4, sources/6.7220/lec14-sdp-relaxation-duality-relations-and-conic-optimization.pdf#p5, sources/6.7220/lec14-sdp-relaxation-duality-relations-and-conic-optimization.pdf#p6, sources/6.7220/lec14-sdp-relaxation-duality-relations-and-conic-optimization.pdf#p7, sources/6.7220/lec15-conic-optimization-and-gradient-descent.pdf#p1, sources/6.7220/lec15-conic-optimization-and-gradient-descent.pdf#p2, sources/6.7220/lec26-final-review.pdf#p10, sources/6.7220/lec26-final-review.pdf#p11, sources/6.7220/rec07.pdf#p1, sources/6.7220/rec07.pdf#p2, sources/6.7220/rec07.pdf#p3, sources/6.7220/rec07-sol.pdf#p1, sources/6.7220/rec07-sol.pdf#p2, sources/6.7220/rec07-sol.pdf#p3, sources/6.7220/rec07-sol.pdf#p4, sources/6.7220/pset4-sol.pdf#p1, sources/6.7220/pset4-sol.pdf#p2, sources/6.7220/pset4-sol.pdf#p3, sources/6.7220/pset4-sol.pdf#p4, sources/6.7220/pset4-sol.pdf#p5, sources/6.7220/pset4-sol.pdf#p6, sources/6.7220/pset4-sol.pdf#p7, sources/6.7220/pset4-sol.pdf#p8, sources/6.7220/lec01-introduction.pdf#p5, sources/6.7220/lec01-introduction.pdf#p6, sources/6.7220/lec01-introduction.pdf#p7, sources/6.7220/lec01-introduction.pdf#p8, sources/6.7220/pset1-sol.pdf#p4, sources/6.7220/pset1-sol.pdf#p5]
---

## Statement

The move: for a nonconvex QCQP $p^*=\min_x x^\top A_0x+2b_0^\top x+c_0$ s.t. $x^\top A_ix+2b_i^\top x+c_i\le0$, **lift** $x\mapsto\bar X=\bar x\bar x^\top$ with $\bar x=(x,1)$. Every quadratic becomes linear, $x^\top A_ix+2b_i^\top x+c_i=\langle\bar A_i,\bar X\rangle$ with $\bar A_i=\begin{pmatrix}A_i&b_i\\b_i^\top&c_i\end{pmatrix}$, and all the nonconvexity sits in $\mathrm{rank}\,\bar X=1$. Drop the rank constraint to get an SDP lower bound. Equivalently take the Lagrangian dual, which is an LMI by the Schur complement. The two SDPs are conic duals, so the relaxation is the primal face of the Lagrangian dual; a rank-one optimum certifies exactness.

The three problems (lec14 (21)-(23)):
$$p^*_{SDP}=\min_{\bar X\in\mathbb S^{n+1}_+}\{\langle\bar A_0,\bar X\rangle:\langle\bar A_i,\bar X\rangle\le0,\ \bar X_{n+1,n+1}=1\},\qquad \boxed{d^*=\sup_{\lambda\ge0,\,t}\Big\{t:\ \bar A_0+\sum_i\lambda_i\bar A_i-tE_{n+1}\succeq0\Big\}}$$
with $p^*\ge p^*_{SDP}$ (relaxation), $p^*\ge d^*$ (weak duality), and $p^*_{SDP}=d^*$ under Slater for the relaxation (pset4 P1.5).

Conic duality (lec14 §4): for $\min\{\langle c,x\rangle:\langle a_i,x\rangle=b_i,\ x\in K\}$ with $K$ a closed convex cone, the dual is $\sup\{-\lambda^\top b:\ c+\sum_i\lambda_ia_i\in K^*\}$, because $\inf_{x\in K}\langle s,x\rangle=0$ if $s\in K^*$ and $-\infty$ otherwise. $\mathbb R^n_+$ and $\mathbb S^n_+$ are self-dual.

Read it as: the Lagrangian dual of a QCQP and the rank-dropped lifting are the same convex problem seen from two sides. Both see the nonconvex set $\{\bar x\bar x^\top\}$ only through its convex hull.

## Why it works

1. **Dual function of a quadratic: four cases** (lec11 §4.2). With $A(\lambda)=A_0+\sum\lambda_iA_i$ etc. affine in $\lambda$, $L_D(\lambda)=\inf_x\{x^\top Ax+2b^\top x+c\}$. Split $x=x_R+x_N$ over $\mathrm{range}A\oplus\mathrm{null}A$ (orthogonal since $A$ is symmetric):
   - $A\succ0$: minimizer $-A^{-1}b$, value $c-b^\top A^{-1}b$;
   - $A\succeq0$ singular, $b\in\mathrm{range}A$: value $c-b^\top A^\dagger b$, attained on the affine set $-A^\dagger b+\mathrm{null}A$ (min-norm point $-A^\dagger b$);
   - $A\succeq0$, $b\notin\mathrm{range}A$: the linear term $2b_N^\top x_N$ escapes along the null space, $-\infty$;
   - $A\not\succeq0$: along a negative eigenvector $x^\top Ax\to-\infty$.
2. **Schur complement unifies the cases** (lec11 Lemma 4.1): $\begin{pmatrix}A&b\\b^\top&d\end{pmatrix}\succeq0\iff A\succeq0,\ b\in\mathrm{range}A,\ d-b^\top A^\dagger b\ge0$. For $A\succ0$ the proof is the congruence $LML^\top=\mathrm{diag}(A,\ d-b^\top A^{-1}b)$ with $L=\begin{pmatrix}I&0\\-b^\top A^{-1}&1\end{pmatrix}$, $\det L=1$ (block Gaussian elimination, [[gaussian-elimination-schur]]); the singular case is stated. So "$\sup t$ s.t. $c(\lambda)-b^\top A^\dagger b\ge t$ and the range/PSD conditions" is the single LMI $\begin{pmatrix}A(\lambda)&b(\lambda)\\b(\lambda)^\top&c(\lambda)-t\end{pmatrix}\succeq0$ (lec11 (34)-(36)). Affinity of $A,b,c$ in $\lambda$ is what makes this a linear SDP.
3. **The dual of the relaxation is $d^*$** (lec14 (24)-(27)). Keep $\bar X\in\mathbb S_+$ as a set constraint and dualize the rest: $\inf_{\bar X\succeq0}\langle\bar A_0+\sum\lambda_i\bar A_i-tE_{n+1},\bar X\rangle+t$ is $t$ if the matrix is PSD (self-duality of $\mathbb S_+$) and $-\infty$ otherwise. This is exactly the LMI above.
4. **Why: the dual sees only the convex hull** (pset4 P1). $L_D(\lambda)=\inf_{\bar X\in R}\langle\bar A_0+\sum\lambda_i\bar A_i,\bar X\rangle$ over $R=\{\bar x\bar x^\top:\bar x_{n+1}=1\}$ (rewrite $\bar x^\top M\bar x=\langle M,\bar x\bar x^\top\rangle$). A linear function has the same inf over $S$ and $\mathrm{conv}S$ (a convex combination of values is at least their min). And $\mathrm{conv}R=\{\bar X\succeq0:\bar X_{n+1,n+1}=1\}$: for $\bar X=\begin{pmatrix}A&b\\b^\top&1\end{pmatrix}\succeq0$, $C=A-bb^\top\succeq0$ (Schur) $=\sum_{j\le r}\lambda_jv_jv_j^\top$, and with $\bar x_0=(b,1)$, $\bar x_j^\pm=(b\pm\sqrt{\lambda_j/(2\alpha)}v_j,1)$, $\alpha\in(0,\frac1{2r})$: $\bar X=(1-2r\alpha)\bar x_0\bar x_0^\top+\alpha\sum_j(\bar x_j^+\bar x_j^{+\top}+\bar x_j^-\bar x_j^{-\top})$ (the cross terms cancel in each $\pm$ pair). So $d^*=\sup_{\lambda\ge0}\inf_{\mathrm{conv}R}$, the Lagrangian dual of the relaxation; under Slater for the relaxation its value function is continuous at $0$, so $d^*=p^*_{SDP}$ ([[value-function-perturbation]]).
5. **Exactness**: if the relaxation has a rank-one optimum $\bar X^*=\bar x^*\bar x^{*\top}$, then $x^*$ is feasible for the QCQP with value $p^*_{SDP}\le p^*$, hence optimal.

## Variants and scaling up

- **Two types of SDP** (lec11 §5, lec14 §1.2, §3.3): type 1, an LMI in a vector, $\sup b^\top y$ s.t. $F_0+\sum y_kF_k\succeq0$ (the Lagrangian dual); type 2, a PSD matrix variable with linear constraints, $\inf\langle F_0,X\rangle$ s.t. $\langle F_i,X\rangle=b_i$, $X\succeq0$ (the relaxation). They are dual to each other. $\lambda\ge0$ and several LMIs fit into one block-diagonal LMI (lec14 Ex 1.1).
- **Tight cases** (lec11 §4.5): convex QCQP with Slater (Level 2); the trust-region subproblem $\min\frac12x^\top Hx+g^\top x$ s.t. $\|x\|^2\le\Delta^2$ with indefinite $H$ (S-lemma: one quadratic constraint loses nothing; stated without proof); ACOPF on radial networks under mild conditions (stated). The trust-region subproblem is the inner problem of trust-region Newton globalization ([[line-search-globalization]]).
- **PSD-cone facts** (lec14 §2): $\langle A,B\rangle=\mathrm{tr}(AB^\top)$, cyclic trace, $x^\top Ax=\langle A,xx^\top\rangle$, $\langle X,Y\rangle\ge0$ for $X,Y\succeq0$, $\mathbb S^n_+$ closed convex self-dual (Prop 2.11).
- **Harder cones** (lec01 §2): mixed-binary QPs are equivalent to completely positive programs over $\mathrm{conv}\{vv^\top:v\ge0\}$, whose dual cone is the copositive cone; both are convex but NP-hard to optimize over. Max-cut with $x_i\in\{\pm1\}$ ($x_i^2=1$) relaxes to an SDP with the Goemans-Williamson $0.878$ guarantee (lec01 Ex 2.2-2.3; stated).
- **Interior-point solvers** for conic programs use the $-\log\det X$ barrier ([[interior-point-barrier]]).
- **Beyond the course (taught directly)**: the same lifting appears in neural-network verification relaxations and low-rank (Burer-Monteiro) SDP methods.

## Recognition

- A nonconvex quadratic objective or quadratic constraints (binary variables via $x_i^2=x_i$ or $x_i^2=1$, power-flow equations, sphere constraints): lift to $\bar X$, relax rank, get a bound.
- "Write the Lagrangian dual of a QCQP as an SDP": four cases → Schur complement → LMI.
- "Is the relaxation tight?": look for a rank-one optimal $\bar X$, or a structural reason (one constraint, convexity, tree network).
- Any problem "linear objective + linear constraints + $x\in K$": conic template; dual constraint is $c+\sum\lambda_ia_i\in K^*$.

## Applications

- **Minimizing a quadratic with singular PSD $A$** (lec11 §4.2.1-4.2.2, eqs (11)-(25), sources/6.7220/lec11-optimal-power-flow-qcqp-and-sdp.pdf#p4, sources/6.7220/lec11-optimal-power-flow-qcqp-and-sdp.pdf#p5, sources/6.7220/lec11-optimal-power-flow-qcqp-and-sdp.pdf#p6).
- **Schur lemma and the SDP dual** (lec11 Lemma 4.1, (28)-(36), sources/6.7220/lec11-optimal-power-flow-qcqp-and-sdp.pdf#p6, sources/6.7220/lec11-optimal-power-flow-qcqp-and-sdp.pdf#p7; lec14 §1, sources/6.7220/lec14-sdp-relaxation-duality-relations-and-conic-optimization.pdf#p1, sources/6.7220/lec14-sdp-relaxation-duality-relations-and-conic-optimization.pdf#p2).
- **Tight cases** (lec11 §4.5, sources/6.7220/lec11-optimal-power-flow-qcqp-and-sdp.pdf#p7, sources/6.7220/lec11-optimal-power-flow-qcqp-and-sdp.pdf#p8).
- **Rank-one lifting, relaxation, and its dual; relations diagram** (lec14 §3, sources/6.7220/lec14-sdp-relaxation-duality-relations-and-conic-optimization.pdf#p4, sources/6.7220/lec14-sdp-relaxation-duality-relations-and-conic-optimization.pdf#p5, sources/6.7220/lec14-sdp-relaxation-duality-relations-and-conic-optimization.pdf#p6); PSD cone self-dual (sources/6.7220/lec14-sdp-relaxation-duality-relations-and-conic-optimization.pdf#p3, sources/6.7220/lec14-sdp-relaxation-duality-relations-and-conic-optimization.pdf#p4).
- **Conic template and dual** (lec14 §4, sources/6.7220/lec14-sdp-relaxation-duality-relations-and-conic-optimization.pdf#p7; repeated in lec15 §1, sources/6.7220/lec15-conic-optimization-and-gradient-descent.pdf#p1, sources/6.7220/lec15-conic-optimization-and-gradient-descent.pdf#p2).
- **[rec] rec07 Ex 2.1** (official solution): (a) $\inf_{x\in K}\langle c,x\rangle\in\{0,-\infty\}$ by scaling a bad direction; (b) LP as a conic program gives the usual LP dual; (c) $\min\langle\mathrm{diag}(1,2),X\rangle$ s.t. $\mathrm{tr}X=1$, $X_{12}=0$, $X\succeq0$: dual LMI $M(\lambda)=\begin{pmatrix}1-\lambda_1&-\lambda_2/2\\-\lambda_2/2&2-\lambda_1\end{pmatrix}\succeq0$, $\lambda^*=(1,0)$, $p^*=d^*=1$ (sources/6.7220/rec07.pdf#p1, sources/6.7220/rec07.pdf#p2, sources/6.7220/rec07.pdf#p3, sources/6.7220/rec07-sol.pdf#p1, sources/6.7220/rec07-sol.pdf#p2, sources/6.7220/rec07-sol.pdf#p3, sources/6.7220/rec07-sol.pdf#p4).
- **[pset] pset4 P1, dual = relaxation** (30 pt, official solution): items 1-5 of "Why it works" step 4 (sources/6.7220/pset4-sol.pdf#p1, sources/6.7220/pset4-sol.pdf#p2, sources/6.7220/pset4-sol.pdf#p3).
- **[pset] pset4 P2, a non-tight relaxation** (30 pt, official solution, CVXPY): $\min-x_1^2-x_2^2+4x_1x_2$ on the quarter disk of radius 2 has $p^*=-4$ at $(2,0),(0,2)$ (arc: $f=-4+8\sin2\theta$), but $p^*_{SDP}=d^*=-12$ with the rank-2 optimum $\bar X^*$ having $A=\begin{pmatrix}2&-2\\-2&2\end{pmatrix}$, dual $\lambda^*=(3,0,0)$; analytic bound $-A_{11}-A_{22}+4A_{12}\ge-A_{11}-A_{22}-4\sqrt{A_{11}A_{22}}\ge-3(A_{11}+A_{22})\ge-12$ (sources/6.7220/pset4-sol.pdf#p3, sources/6.7220/pset4-sol.pdf#p4, sources/6.7220/pset4-sol.pdf#p5, sources/6.7220/pset4-sol.pdf#p6).
- **[pset] pset4 P3, conic modelling** (official solution): minimum-volume enclosing ellipsoid via $M=A^{1/2}$, $z=Mc$, giving SOC constraints and a $-\log\det$ objective (sources/6.7220/pset4-sol.pdf#p7, sources/6.7220/pset4-sol.pdf#p8).
- **Course taxonomy and hard cones** (lec01 §2, Table 1, Ex 2.2-2.3, sources/6.7220/lec01-introduction.pdf#p5, sources/6.7220/lec01-introduction.pdf#p6, sources/6.7220/lec01-introduction.pdf#p7, sources/6.7220/lec01-introduction.pdf#p8); [pset] the copositive cone is a convex cone (pset1 P2.2(b), official solution, sources/6.7220/pset1-sol.pdf#p4, sources/6.7220/pset1-sol.pdf#p5).
- **Final review summary** (sources/6.7220/lec26-final-review.pdf#p10, sources/6.7220/lec26-final-review.pdf#p11). **ACOPF relaxation**: [[optimal-power-flow]].

Note (errata): lec11 (38b) mixes indices $i$/$k$ and (39b) writes "$=b$" for $=b_i$; lec11 §4.2.1 writes $A=\sum_{i=1}^n\sigma_iu_iu_i^\top$ with $U\in\mathbb R^{n\times r}$ (the sum runs to $r$). lec14 (11) reuses $A_i$ for LMI data, not the QCQP's $A_i$; lec14 (31) drops the subscript on $\lambda_i$. pset4 P3 states $|E|=-\det A$; the volume is $\propto\det(A)^{-1/2}$ (harmless, since the objective used is $-\log\det$). The S-lemma and ACOPF radial tightness are stated without proof.

## Facets

- statement
- derivation
- recognition
- applications
- quadratic-as-trace-inner-product
- rank-one-lifting
- rank-constraint-holds-all-nonconvexity
- inf-quadratic-four-cases
- pseudoinverse-min-norm
- schur-complement-psd
- lmi-dual-type1
- sdp-relaxation-type2
- keep-cone-as-set-constraint
- inf-linear-over-cone
- psd-cone-self-dual
- conic-program-template
- multiple-lmis-block-diagonal
- dual-of-dual-is-relaxation
- convex-hull-of-rank-one-set
- rank-one-certifies-tightness
- s-lemma-trust-region

## Miss notes

<!-- lg.py and Claude append short notes here about what went wrong in reviews. -->
