---
id: inf-sup-babuska-brezzi
title: Inf-sup stability: noncoercive and saddle-point problems
areas: [C6.4]
prereqs: [weak-formulation-lax-milgram, galerkin-cea-quasioptimality, riesz-map-dual-space]
confusable: [weak-formulation-lax-milgram, galerkin-cea-quasioptimality]
shares_idea: [kkt-conditions, lagrangian-duality, gaussian-elimination-schur, augmented-lagrangian-admm, conditioning-condition-number]
sources: [sources/C6.4/farrell-notes.pdf#p105, sources/C6.4/farrell-notes.pdf#p106, sources/C6.4/farrell-notes.pdf#p107, sources/C6.4/farrell-notes.pdf#p108, sources/C6.4/farrell-notes.pdf#p109, sources/C6.4/farrell-notes.pdf#p110, sources/C6.4/farrell-notes.pdf#p111, sources/C6.4/farrell-notes.pdf#p112, sources/C6.4/farrell-notes.pdf#p113, sources/C6.4/farrell-notes.pdf#p114, sources/C6.4/farrell-notes.pdf#p115, sources/C6.4/farrell-notes.pdf#p116, sources/C6.4/farrell-notes.pdf#p117, sources/C6.4/farrell-notes.pdf#p118, sources/C6.4/farrell-notes.pdf#p119, sources/C6.4/farrell-notes.pdf#p120, sources/C6.4/farrell-notes.pdf#p121, sources/C6.4/farrell-notes.pdf#p122, sources/C6.4/farrell-notes.pdf#p123, sources/C6.4/farrell-notes.pdf#p124, sources/C6.4/farrell-notes.pdf#p125, sources/C6.4/farrell-notes.pdf#p126, sources/C6.4/farrell-notes.pdf#p128, sources/C6.4/farrell-notes.pdf#p102]
---

## Statement

The move: **when the form is not coercive (indefinite, saddle-point, or trial space different from test space), prove well-posedness by inf-sup plus a transpose condition.** Inf-sup, $\|Au\|_{V^*}\ge\gamma\|u\|$, gives injectivity with a stability constant; the transpose condition gives surjectivity. For saddle-point systems split $V=K\oplus K^\perp$ with $K=\ker B$: coercivity (or Babuska) on the kernel, plus inf-sup of $b$ alone (Brezzi). Discretely, inf-sup is **not** inherited by subspaces, so every element pair must be checked. Failures appear as spurious modes.

**Babuska (Thm 13.9.1, p113).** $V_1,V_2$ Hilbert, $a:V_1\times V_2\to\mathbb R$ with constants $C,\gamma,\gamma'>0$:
1. $|a(u,v)|\le C\|u\|_{V_1}\|v\|_{V_2}$;
2. $\gamma\le\inf_{u\ne0}\sup_{v\ne0}\dfrac{a(u,v)}{\|u\|_{V_1}\|v\|_{V_2}}$;
3. $\gamma'\le\inf_{v\ne0}\sup_{u\ne0}\dfrac{a(u,v)}{\|u\|_{V_1}\|v\|_{V_2}}$.

Then for every $F\in V_2^*$ there is exactly one $u\in V_1$ with $a(u,v)=F(v)\ \forall v\in V_2$, and $\|u\|_{V_1}\le\|F\|_{V_2^*}/\gamma$ (13.9.2). These conditions are also necessary (Sec. 13.7).

**Brezzi (Thm 14.6.1, p123).** $V,Q$ Hilbert, find $(u,p)$ with $a(u,v)+b(v,p)=F(v)$, $b(u,q)=G(q)$ for all $(v,q)$; $K=\{v:b(v,q)=0\ \forall q\}$. If (1) $a,b$ bounded; (2) $a(u,v)=F(v)$ on $K$ is well-posed; (3) $0<\gamma\le\inf_{q\ne0}\sup_{v\ne0}\dfrac{b(v,q)}{\|v\|_V\|q\|_Q}$, then there is a unique $(u,p)$, stable in the data.
$$\boxed{\inf_{q\ne0}\sup_{v\ne0}\frac{b(v,q)}{\|v\|_V\|q\|_Q}\ge\gamma>0\ \ +\ \ a\text{ well-posed on }\ker B\ \Rightarrow\ \text{saddle-point problem well-posed}}$$

Read it as: inf-sup is the statement "the smallest singular value of the operator, measured in $V\to V^*$, is bounded below". Coercivity is a sufficient way to get it; for matrices it is exactly $\sigma_{\min}$.

## Why it works

**Where inf-sup comes from (finite dimensions, §13.2-13.5, p106-110).** Let $Mx=b$, $x$ measured in $\|\cdot\|_V$, $b$ in $\|\cdot\|_{V^*}$.
1. The stability constant $S$ is the smallest number with $\frac{\|\delta x\|}{\|x\|}\le S\frac{\|\delta b\|}{\|b\|}$ (13.2.3). The same chain as for the Euclidean condition number gives $S=\|M\|\,\|M^{-1}\|$ (13.2.11), with the norms taken in $V\to V^*$.
2. $\|M\|=\sup_{x,y}\frac{y^\top Mx}{\|x\|\|y\|}$ is the continuity constant $C$ in disguise (13.3.5). So stability reduces to bounding $\|M^{-1}\|$.
3. **Lemma 13.4.1:** $\|M^{-1}\|^{-1}=\inf_z\frac{\|z\|_{V^*}}{\|M^{-1}z\|_V}=\inf_x\frac{\|Mx\|_{V^*}}{\|x\|_V}$ (set $z=Mx$) $=\inf_x\sup_y\frac{y^\top Mx}{\|y\|\|x\|}$ (definition of the dual norm). So bounded $\|M^{-1}\|$ is exactly the inf-sup condition (13.4.8).
4. Inf-sup says $\|Mx\|_{V^*}\ge\gamma\|x\|$ for $x\ne0$, so $Mx=0\Rightarrow x=0$: trivial kernel (13.5.3). With Euclidean norms, $\gamma=\lambda_{\min}(M^\top M)^{1/2}=\sigma_{\min}(M)$ (13.5.4).
5. **Coercive $\Rightarrow$ inf-sup** (13.6.2-3): $\alpha\|u\|\le a(u,u)/\|u\|\le\sup_va(u,v)/\|v\|$, so $\gamma\ge\alpha$. The converse fails.
6. **Necessity** (13.7.3): if the problem is uniquely solvable for all $F$, then $A^{-1}:V^*\to V$ exists and is bounded, and $\gamma=\|A^{-1}\|^{-1}$ is exactly the inf-sup constant.

**The transpose condition (§13.8, p112).** For rectangular $M\in\mathbb R^{P\times N}$ trivial kernel is not enough: $M=\begin{pmatrix}1&0\\0&1\\1&1\end{pmatrix}$ has $Mx=0\Rightarrow x=0$ (inf-sup holds, $\gamma=\sigma_{\min}=1$ since $M^\top M=\begin{pmatrix}2&1\\1&2\end{pmatrix}$ has eigenvalues $1,3$), but $y=(1,1,-1)^\top$ gives $y^\top M=0$, so the range is not all of $\mathbb R^3$. Surjectivity needs $\ker M^\top=\{0\}$, i.e. the same inf-sup with $\inf$ and $\sup$ swapped (13.8.4-5). In infinite dimensions, injectivity plus trivial adjoint kernel gives surjectivity via the Banach closed range theorem (Rem 13.9.2); that step is **quoted, not proved**, here and in the notes (Babuska 1971, Thm 2.1).

**Quasi-optimality for noncoercive problems (§13.10, p115-116).** Galerkin orthogonality still holds. Assume the discrete inf-sup $\tilde\gamma\le\inf_{u_h}\sup_{v_h}\frac{a(u_h,v_h)}{\|u_h\|\|v_h\|}$ (13.10.4) with $\tilde\gamma$ independent of $h$. Then for any $v_h\in V_h$:
$$\tilde\gamma\|v_h-u_h\|\le\sup_{w_h}\frac{a(v_h-u_h,w_h)}{\|w_h\|}=\sup_{w_h}\frac{a(v_h-u,w_h)}{\|w_h\|}\le C\|v_h-u\|,$$
using discrete inf-sup, then Galerkin orthogonality $a(u-u_h,w_h)=0$, then boundedness. The triangle inequality gives $\|u-u_h\|\le(1+C/\tilde\gamma)\inf_{v_h}\|u-v_h\|$ (13.10.5). In Hilbert spaces this sharpens to $C/\tilde\gamma$ (Xu-Zikatanov, Rem 13.10.2, cited not proved). Note the key difference from Cea: $\tilde\gamma$ is a **new hypothesis**, not inherited from the continuous problem. For a coercive form any subspace inherits $\alpha$ for free.

**Saddle-point systems, finite-dimensional proof (§14.4-14.5, p120-123).** $\begin{pmatrix}A&B^\top\\B&0\end{pmatrix}\begin{pmatrix}u\\p\end{pmatrix}=\begin{pmatrix}f\\g\end{pmatrix}$, $K=\ker B$, $V=K\oplus K^\perp$ (Thm 14.3.1, orthogonal decomposition, quoted).
1. Homogeneous case $g=0$: $Bu=0$ forces $u\in K$. Testing the first row with $v\in K$ kills $B^\top p$ (since $v^\top B^\top p=p^\top Bv=0$), leaving $u\in K$, $v^\top Au=v^\top f\ \forall v\in K$: a variational problem on a closed subspace, well-posed by Lax-Milgram (coercivity on $K$) or Babuska on $K$.
2. Then $f-Au\perp K$, i.e. $f-Au\in K^\perp=\operatorname{range}(B^\top)$, so some $p$ solves $B^\top p=f-Au$. It is unique iff $B^\top$ is injective, which is the inf-sup condition (14.4.11); then $B^\top:Q\to K^\perp$ is a bijection.
3. Inhomogeneous case: write $u=u_K+u_\perp$; the third equation $Bu_\perp=g$ is uniquely solvable for $u_\perp\in K^\perp$ because $B:K^\perp\to Q$ is a bijection under the same inf-sup. The $K$-equation is unchanged, so no extra assumptions on $A$ (14.5.7-9).
4. Careful (Rem 14.4.1): inf-sup is applied to the rectangular block $B^\top$, not to the whole square matrix.

The infinite-dimensional Brezzi theorem is the same argument; its closed-range step is quoted (Brezzi 1974).

**Discrete versions (§14.7, p124-126).** Galerkin on $V_h\times Q_h$ needs (1) $a$ well-posed on the **discrete** kernel $K_h=\{v_h:b(v_h,q_h)=0\ \forall q_h\in Q_h\}$ and (2) the discrete inf-sup (14.7.10). Since $K\cap V_h\subseteq K_h$ (the inclusion can be strict), kernel coercivity is also not inherited in general (it is for Stokes because $a$ is coercive on all of $V$). Thm 14.7.1 (Brezzi, quoted): $\|u-u_h\|_V+\|p-p_h\|_Q\le c(\inf\|u-v_h\|+\inf\|p-q_h\|)$ with an unspecified $c$ (14.7.11).

## Variants and scaling up

- **Stokes** (§14.1-14.2, p117-119): $V=H^1_0(\Omega;\mathbb R^n)$, $Q=L^2_0(\Omega)$ (mean zero, since $(u,p+c)$ also solves; fundamentally $\int\nabla\cdot v=\int_\Gamma v\cdot n=0$), $a(u,v)=\int\nabla u:\nabla v$, $b(v,q)=-\int q\nabla\cdot v$ (14.1.11-12). $a$ is coercive on all of $V$ with constant 1 by Poincare-Friedrichs ([[poincare-friedrichs-coercivity]]); the inf-sup $\gamma\|q\|_{L^2}\le\sup_v(q,\nabla\cdot v)/|v|_{H^1}$ is Ladyzhenskaya's (1969, quoted: Rem 14.6.2).
- **Saddle point = constrained minimisation** (p119): Stokes is $\min\frac12\int|\nabla v|^2-\int f\cdot v$ s.t. $\nabla\cdot v=0$ with Lagrangian $L(u,p)$ (14.2.7); the pressure is the Lagrange multiplier ([[kkt-conditions]], [[lagrangian-duality]]), and $L(u,q)\le L(u,p)\le L(v,p)$ (14.2.10), valid only when $a$ is symmetric and coercive.
- **Spurious pressure mode** (§14.8, p126-128): $[CG_1]^n\times CG_1$ is unstable. On a mesh of $(0,1)^2$ with $N$ divisible by 3 and triangles cut by a positive-slope diagonal, set $p_h(i,j)=0,+1,-1$ for $i+j\equiv0,1,2\pmod 3$ (14.8.1). Every triangle has vertex values $0,1,-1$ in some order (its vertex sums are $s,s+1,s+2$), so $p_h$ has zero mean on each cell, and $\nabla\cdot v_h$ is cell-wise constant: $b(v_h,p_h)=-\sum_K(\nabla\cdot v_h)|_K\int_Kp_h=0\ \forall v_h$ (14.8.2-4). So $\sup_{v_h}b(v_h,p_h)/\|v_h\|=0$ with $p_h\ne0$: discrete inf-sup fails. Generally equal-order pairs are unstable; **Taylor-Hood $[CG_2]^n\times CG_1$** satisfies it (Taylor-Hood 1973, quoted). Lesson: $V_h$ and $Q_h$ cannot be chosen independently.
- **Different trial and test spaces** (Rem 13.9.6): odd-order PDEs (first-order equations), Petrov-Galerkin (test functions adapted to the advection direction; Bubnov-Galerkin has equal spaces), and the mixed formulation all need $V_1\ne V_2$.
- **Babuska and Brezzi are equivalent** (Rem 14.6.3): Babuska on $V\times Q$ for the combined form is equivalent to Brezzi's conditions (Demkowicz 2006, cited).
- **Bridges (taught directly).** (a) *Schur complement:* eliminating $u$ gives the pressure equation $Sp=BA^{-1}f-g$, $S=BA^{-1}B^\top$. For $A$ SPD, $\sup_v\frac{(q^\top Bv)^2}{v^\top Av}=q^\top Sq$ (Cauchy-Schwarz in the $A$-inner product), so the inf-sup constant in the $A$-norm is $\sqrt{\lambda_{\min}(S)}$ and $S$ is SPD iff $B^\top$ is injective ([[gaussian-elimination-schur]]). (b) *Uzawa* is gradient ascent on the dual (pressure) variable with Hessian $S$; its rate is governed by $\kappa(S)=\lambda_{\max}/\lambda_{\min}$, i.e. by the continuity-to-inf-sup ratio squared, and the augmented-Lagrangian variant is a proximal step on the dual ([[augmented-lagrangian-admm]]). (c) *Stability constant:* $S=\|M\|\|M^{-1}\|=C/\gamma$ in $V$-norms is the condition number of Rem 13.2.2, as opposed to the Euclidean $\kappa(A)\sim h^{-2}$ ([[conditioning-condition-number]]).
- **1D mixed Poisson pairs** (slides lec 15; the slides are not local, so unverified here): $CG_1\times CG_1$ fails inf-sup, $CG_1\times DG_0$ is stable, $CG_2\times DG_0$ loses kernel coercivity. Vocab only.
- **Vocab:** the conditions are also called Ladyzhenskaya-Babuska-Brezzi (LBB), Banach-Necas-Babuska, or generalised Lax-Milgram (p105).

## Recognition

- Lax-Milgram does not apply: the form is indefinite ("good" vs "bad" Helmholtz), has $a(v,v)=0$ for some $v\ne0$ (mixed Poisson in $H(\mathrm{div})\times L^2$), is coercive plus anticoercive (the linearised Bratu step of [[newton-kantorovich]]), or has a constraint.
- A Lagrange multiplier / pressure appears, so the system matrix is $\begin{pmatrix}A&B^\top\\B&0\end{pmatrix}$.
- Convergence stalls or oscillates for a pair of element spaces that each approximate well alone: check the discrete inf-sup (spurious modes).
- Requirements checklist for a saddle-point problem: bounded, kernel well-posedness, inf-sup of $b$; discretely, discrete kernel and discrete inf-sup.

## Applications

- **Inf-sup of the $3\times2$ matrix** and the failing transpose condition, $y=(1,1,-1)^\top$ (sources/C6.4/farrell-notes.pdf#p112, sources/C6.4/farrell-notes.pdf#p113). Possible slide erratum (as reported by the proposal's reading, slides not local): the annihilating vector appears as $(1,0,-1)^\top$, which does not work; the notes' $(1,1,-1)^\top$ is correct.
- **Indefinite $2\times2$ example** (taught directly): $M=\begin{pmatrix}0&1\\1&0\end{pmatrix}$ has $x^\top Mx=0$ for $x=e_1$ (not coercive) but $\sigma_{\min}=1$, so inf-sup holds with $\gamma=1$: well-posed, not coercive.
- **Babuska theorem and Remarks 13.9.2-13.9.6** (sources/C6.4/farrell-notes.pdf#p113, sources/C6.4/farrell-notes.pdf#p114).
- **Quasi-optimality $(1+C/\tilde\gamma)$** (sources/C6.4/farrell-notes.pdf#p115, sources/C6.4/farrell-notes.pdf#p116).
- **Stokes**: weak form, $Q=L^2_0$, minimisation and saddle point, Brezzi conditions verified, discrete kernel (sources/C6.4/farrell-notes.pdf#p117, sources/C6.4/farrell-notes.pdf#p118, sources/C6.4/farrell-notes.pdf#p119, sources/C6.4/farrell-notes.pdf#p123, sources/C6.4/farrell-notes.pdf#p124, sources/C6.4/farrell-notes.pdf#p125).
- **P1-P1 spurious pressure; Taylor-Hood stable** (sources/C6.4/farrell-notes.pdf#p126, sources/C6.4/farrell-notes.pdf#p128).
- **Linearised Bratu / bad Helmholtz** need inf-sup, not Lax-Milgram (sources/C6.4/farrell-notes.pdf#p102).
- **6.7220 bridge**: mixed formulations are Lagrangian saddle points and the multiplier is the dual variable ([[lagrangian-duality]]); Uzawa and AL-Uzawa (Fortin-Glowinski 1983) as dual ascent / PPM on the dual ([[augmented-lagrangian-admm]]) (from the U07 proposal; taught directly).

Note (errata): (14.8.3) drops the minus sign of (14.8.2) (harmless, the sum is zero); fn 13's "midpoint" quadrature on a triangle means the barycentre (one-point rule), which is exact for linears and gives the vertex average.

## Facets

- statement
- derivation
- recognition
- applications
- operator-norm-as-sup-sup
- inf-sup-equals-inverse-norm
- sigma-min-euclidean
- coercive-implies-inf-sup
- inf-sup-necessary
- injective-plus-closed-range
- transpose-condition-surjective
- rectangular-3x2-example
- babuska-theorem
- stability-F-over-gamma
- quasi-opt-1-plus-C-over-gamma
- xu-zikatanov-C-over-gamma
- discrete-inf-sup-not-inherited
- saddle-point-block-system
- kernel-decomposition
- brezzi-theorem
- kernel-coercivity
- pressure-as-multiplier
- mean-zero-pressure
- spurious-pressure-mode
- taylor-hood
- pressure-schur-complement
- uzawa-dual-ascent
- mixed-poisson-1d-pairs

## Miss notes

<!-- lg.py and Claude append short notes here about what went wrong in reviews. -->
