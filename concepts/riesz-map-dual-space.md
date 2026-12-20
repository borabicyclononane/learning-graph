---
id: riesz-map-dual-space
title: Primal vs dual: the Riesz map, dual norms and mesh-independent iterations
areas: [C6.4, 18.335]
prereqs: [pde-operators-as-linear-algebra]
confusable: [preconditioning, mirror-descent-bregman]
shares_idea: [preconditioning, mirror-descent-bregman, conjugate-gradient, proximal-point-resolvent, newton-local-convergence, adjoint-method, adjoint-hessian-action]
sources: [sources/C6.4/farrell-notes.pdf#p20, sources/C6.4/farrell-notes.pdf#p21, sources/C6.4/farrell-notes.pdf#p36, sources/C6.4/farrell-notes.pdf#p38, sources/C6.4/farrell-notes.pdf#p40, sources/C6.4/farrell-notes.pdf#p50, sources/C6.4/farrell-notes.pdf#p51, sources/C6.4/farrell-notes.pdf#p72, sources/C6.4/farrell-notes.pdf#p73, sources/C6.4/farrell-notes.pdf#p76, sources/C6.4/farrell-notes.pdf#p77, sources/C6.4/farrell-notes.pdf#p89, sources/C6.4/farrell-notes.pdf#p106, sources/C6.4/farrell-notes.pdf#p120, sources/C6.4/farrell-notes.pdf#p130, sources/C6.4/farrell-notes.pdf#p131, sources/inverse-problems/ghattas-willcox-acta-2021.pdf#p40, sources/inverse-problems/ghattas-willcox-acta-2021.pdf#p41, sources/6.7220/lec24-generalized-proximal-point-and-newtons-method.pdf#p4, sources/6.7220/lec24-generalized-proximal-point-and-newtons-method.pdf#p5]
---

## Statement

The move: **keep primal and dual objects apart.** Solutions, iterates and updates live in $V$; residuals, loads, derivatives $J'(u)$ and the action $Au=a(u,\cdot)$ live in $V^*$. You may add a dual object to a primal one only after converting it with the **Riesz map of the inner product that defines $V$**. In a basis this conversion is "multiply by the inverse Gram matrix" (mass matrix for $L^2$, stiffness matrix for $H^1_0$). Measure residuals in the dual norm. Formulate the algorithm in function space and discretise last: then iteration counts do not grow as $h\to0$.

- **Dual space and dual norm** (Def 2.3.5): $V^*$ = bounded linear functionals, $\|j\|_{V^*}=\sup_{\|u\|_V=1}|j(u)|$; pairing $\langle j,u\rangle=j(u)$ (2.3.6).
- **Theorem 2.4.1 (Riesz representation).** Every $j\in X^*$ is represented by a unique $g\in X$ via $\langle j,u\rangle=(g,u)$ for all $u$ (2.4.1), and $\|j\|_{X^*}=\|g\|_X$. The **Riesz map** $R:X^*\to X$, $j\mapsto g$, is an isometric isomorphism.
- **Steepest descent in Hilbert space** (§6.5): $u_{k+1}=u_k-\alpha_kJ'(u_k)$ (6.5.2) is not well-defined ($V$ plus $V^*$); the correct iteration is (6.5.3).

$$\boxed{u_{k+1}=u_k-\alpha_k\,R\,J'(u_k)\ \ (6.5.3)\qquad\Longleftrightarrow\qquad c_{k+1}=c_k-\alpha_k\,G^{-1}\nabla_cJ,\quad G_{ij}=(\phi_j,\phi_i)_V}$$

Read it as: the gradient is not the derivative; it is the derivative's Riesz representer, and which representer depends on which inner product you declared. "This is why the definition of the gradient in $\mathbb R^n$ involves the transpose: transposition is the Riesz map on $\mathbb R^n$" (p51).

## Why it works

**Riesz, proof** (the notes state Thm 2.4.1 without proof; taught directly, using the projection theorem that the notes quote as Thm 14.3.1, $H=K\oplus K^\perp$ for closed $K$):
1. If $j=0$ take $g=0$. Otherwise $K=\ker j$ is a closed (since $j$ is continuous, Lemma 2.3.4) proper subspace, so $K^\perp\ne\{0\}$; pick $z\in K^\perp$ with $\|z\|=1$.
2. For any $u$, the vector $j(u)z-j(z)u$ is in $K$ (apply $j$: $j(u)j(z)-j(z)j(u)=0$). So it is orthogonal to $z$: $j(u)(z,z)-j(z)(u,z)=0$, i.e. $j(u)=(j(z)z,u)$. Take $g=j(z)z$.
3. Uniqueness: $(g-g',u)=0$ for all $u$, take $u=g-g'$.
4. Norms: $|j(u)|=|(g,u)|\le\|g\|\|u\|$ by Cauchy-Schwarz, with equality at $u=g$. So $\|j\|_{X^*}=\|g\|$.

**In coordinates** (taught directly; this is what "solve with the mass/stiffness matrix" in the notes means). Let $V_h=\mathrm{span}\{\phi_i\}$ with inner product $(\cdot,\cdot)_V$ and Gram matrix $G_{ij}=(\phi_j,\phi_i)_V$. A functional $j$ is stored as its values $b_i=j(\phi_i)$ (a dual vector). Its representer $Rj=\sum_kc_k\phi_k$ must satisfy $(Rj,\phi_i)_V=b_i$, i.e. $\sum_kG_{ik}c_k=b_i$:
$$Rj\ \leftrightarrow\ c=G^{-1}b,\qquad\|j\|_{V_h^*}^2=\|Rj\|_V^2=c^\top Gc=b^\top G^{-1}b.$$
The notes name the two Gram matrices: the mass matrix "is the matrix that must be solved to calculate the $L^2(\Omega)$ Riesz map" (p72, fn 4) and the Laplacian stiffness matrix is the one for "the $H^1_0(\Omega)$ Riesz map" (p73, fn 8). Using $G=I$ (Euclidean) silently declares the coefficient inner product, which has nothing to do with the PDE and changes with the mesh.

**Why discretise-first Euclidean methods are mesh dependent** (taught directly, 1D P1 on a uniform mesh, $a(u,v)=\int u'v'$). The stiffness $A=\frac1h\mathrm{tridiag}(-1,2,-1)$ has eigenvalues $\frac4h\sin^2\frac{k\pi h}2$, so $\kappa(A)\approx\frac4{\pi^2h^2}$: Euclidean steepest descent or unpreconditioned CG slows down as $h\to0$. With the $L^2$ Riesz map ($G=M=\frac h6\mathrm{tridiag}(1,4,1)$) the eigenvalues of $M^{-1}A$ are $\frac{6(1-\cos\theta_k)}{h^2(2+\cos\theta_k)}$, $\theta_k=k\pi h$, ranging from $\approx\pi^2$ to $\approx12/h^2$: still mesh dependent, because $L^2$ is not the space in which $a$ is bounded and coercive. With the $V$-Riesz map ($G$ = Gram matrix of a norm in which $\alpha\|v\|^2\le a(v,v)\le C\|v\|^2$) the Rayleigh quotient $\frac{c^\top Ac}{c^\top Gc}=\frac{a(v,v)}{\|v\|_V^2}\in[\alpha,C]$, so $\kappa(G^{-1}A)\le C/\alpha$ for every mesh. This is the mechanism behind §9.5's claim that with $P$ = Riesz map "the number of Krylov iterations required depends in a simple way on the coercivity constant $\alpha$ and the continuity constant $C$" (Mardal & Winther, NLAA 18(1):1-40, 2011, cited p77).

**Residual vs error** (taught directly from §13.3-13.4): with $Au=F$, $\|F-Au_h\|_{V^*}=\|A(u-u_h)\|_{V^*}$, and $\gamma\|w\|_V\le\|Aw\|_{V^*}\le C\|w\|_V$ (inf-sup and continuity). So the dual-norm residual is equivalent to the error; a residual measured in a stronger (e.g. Euclidean coefficient or strong-form $L^2$) norm is not.

## Variants and scaling up

- **$K:\mathbb R^n\to\mathbb R^n$ maps between "two different copies of $\mathbb R^n$"** (Rem 4.2.6): an iteration $x_{k+1}=x_k+\nu_k(Kx_k)$ needs a Riesz map to turn the dual vector $Kx_k$ into a primal update; "this is the heart of the subject of preconditioning" (Kirby, SIAM Review 52(2):269-293, 2010, cited p38). Operator preconditioning = choose $P$ as (an approximation of) the Riesz map of $V$ ([[preconditioning]]).
- **Krylov spaces need a Riesz map** (§9.5): $\{b,Ab,A^2b,\dots\}$ mixes primal and dual vectors; the meaningful space is $\{Pb,PAb,(PA)^2b,\dots\}$ with $P:V_h^*\to V_h$ ([[conjugate-gradient]]).
- **Eigenproblems** (App. A.2): $Ax=\lambda Mx$ (A.2.6); the mass matrix "serves to enforce the correct inner product", $(x,y)=x^\top My$ (A.2.10), not $x^\top Iy$.
- **Newton is steepest descent in the Hessian metric**: preconditioned GD with $P_t=\nabla^2f(x_t)$ (6.7220 lec24, Table 2); the local norm of the Hessian is the Riesz map of a varying inner product ([[newton-local-convergence]]).
- **Mirror descent** keeps the same bookkeeping with a nonlinear map: the gradient is a dual object, stepped in the dual and mapped back through $(\nabla\phi)^{-1}$ ([[mirror-descent-bregman]]).
- **Proximal steps in a metric** (taught directly): backward Euler on the semidiscrete heat equation $M\dot c+Ac=g$ (A.1.5) is $c_{n+1}=\arg\min_c\frac12c^\top Ac-g^\top c+\frac1{2\Delta t}\|c-c_n\|_M^2$, a proximal step in the $L^2$ ($M$) metric ([[proximal-point-resolvent]]).
- **PDE-constrained optimisation**: the gradient is "the Riesz representer of the Fréchet derivative ... with respect to a chosen inner product"; with $L^2$ it is extracted by integrating the regulariser by parts (Ghattas & Willcox, Acta Numerica 2021, (5.13)-(5.16)) ([[adjoint-method]], [[adjoint-hessian-action]]). Schwedes, Ham, Funke & Piggott, *Mesh Dependence in PDE-Constrained Optimisation* (Springer 2017) is the notes' reference for the iteration-count blow-up (p51).
- **Residual-based losses** (bridge, taught directly): a strong-form $L^2$ PDE residual is not equivalent to the error in the solution norm, while the $V^*$ (e.g. $H^{-1}$) residual is; Riesz representers of residuals are how variational losses recover the right norm.

## Recognition

- An update adds a derivative, residual or load vector to an iterate: ask which Riesz map is hidden in it.
- Iteration counts grow under mesh refinement: the method is running in the coefficient (Euclidean) metric.
- "Which norm should the residual be measured in?" Dual norm of the space where the problem is well-posed: $b^\top G^{-1}b$.
- Generalised eigenproblems $Ax=\lambda Mx$ and mass matrices appearing next to gradients.

## Applications

- **Riesz theorem and example**: the $L^2$ representer of $j(v)=\int_\Omega v$ is $g\equiv1$ (Ex 2.4.2) (sources/C6.4/farrell-notes.pdf#p21); dual space, dual norm, boundedness = continuity (sources/C6.4/farrell-notes.pdf#p20).
- **Lax-Milgram as an equation in the primal space**: $Au=F$ in $V^*$ (4.2.10), $RAu=RF$ in $V$ (4.2.13), $H^{-1}=(H^1_0)^*$ (4.2.12) (sources/C6.4/farrell-notes.pdf#p36); "two copies of $\mathbb R^n$" (sources/C6.4/farrell-notes.pdf#p38).
- **Point evaluation**: $w_t(x)=\min(x,t)$ is the $a$-Riesz representation of $v\mapsto v(t)$ on $\{v\in H^1(0,1):v(0)=0\}$ (5.1.14-16) (sources/C6.4/farrell-notes.pdf#p40).
- **Steepest descent in function space and mesh dependence** (6.5.1-6.5.3) (sources/C6.4/farrell-notes.pdf#p50, sources/C6.4/farrell-notes.pdf#p51).
- **Mass and stiffness matrices as Riesz maps** (sources/C6.4/farrell-notes.pdf#p72, sources/C6.4/farrell-notes.pdf#p73); **CG needs $P$ = Riesz map for mesh independence** (sources/C6.4/farrell-notes.pdf#p76, sources/C6.4/farrell-notes.pdf#p77).
- **Dual problem as a Riesz representer**: Aubin-Nitsche's $w$ "seeks the $H^1_0$-Riesz representative of the error functional" (11.5.6) (sources/C6.4/farrell-notes.pdf#p89; [[aubin-nitsche-duality]]).
- **Dual norm prelude to inf-sup** (13.1.1) (sources/C6.4/farrell-notes.pdf#p106); orthogonal decomposition Thm 14.3.1 (sources/C6.4/farrell-notes.pdf#p120).
- **Eigenproblems with the $M$ inner product** (sources/C6.4/farrell-notes.pdf#p130, sources/C6.4/farrell-notes.pdf#p131).
- **Gradient as Riesz representer in inverse problems** (sources/inverse-problems/ghattas-willcox-acta-2021.pdf#p40, sources/inverse-problems/ghattas-willcox-acta-2021.pdf#p41).
- **Newton as preconditioned GD** (sources/6.7220/lec24-generalized-proximal-point-and-newtons-method.pdf#p4, sources/6.7220/lec24-generalized-proximal-point-and-newtons-method.pdf#p5).
- **Worked example** (taught directly): on $H^1_0(0,1)$ with $(u,v)=\int u'v'$, the representer of $j(v)=\int_0^1v$ solves $-g''=1$, $g(0)=g(1)=0$: $g=\frac{x(1-x)}2$, and $\|j\|_{H^{-1}}=\|g'\|_{L^2}=1/\sqrt{12}$. Steepest descent on $J(u)=\frac12a(u,u)-F(u)$ with the $a$-Riesz map: $R_aJ'(u_k)=u_k-u$ (since $a(u_k-u,v)=a(u_k,v)-F(v)$), so $\alpha=1$ lands on the solution in one step; in coordinates $c_1=c_0-A^{-1}(Ac_0-b)$.

## Facets

- statement
- derivation
- recognition
- applications
- riesz-representation-theorem
- riesz-proof-via-projection
- projection-theorem-K-plus-Kperp
- dual-norm
- gram-matrix-coordinates
- mass-vs-stiffness-gram
- derivative-vs-gradient
- transpose-is-riesz-map
- wrong-metric-mesh-dependence
- kappa-G-inverse-A-le-C-over-alpha
- discretise-last
- operator-preconditioning
- residual-dual-norm-vs-error
- two-copies-of-Rn
- point-evaluation-representer
- gradient-as-riesz-representer-inverse-problems

## Miss notes

<!-- lg.py and Claude append short notes here about what went wrong in reviews. -->
