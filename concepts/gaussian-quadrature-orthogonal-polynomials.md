---
id: gaussian-quadrature-orthogonal-polynomials
title: Gaussian quadrature from orthogonal polynomials (Golub-Welsch)
areas: [18.335]
prereqs: [qr-least-squares, trapezoid-aliasing-chebyshev, arnoldi-lanczos]
confusable: [trapezoid-aliasing-chebyshev]
shares_idea: [arnoldi-lanczos, conjugate-gradient, fe-construction-assembly, hermite-gaussian-expansion, chebyshev-acceleration]
sources: [sources/18.335/course-pages.txt#lec36, sources/18.335/course-pages.txt#lec37, sources/18.335/course-pages.txt#lec34, sources/18.335/lec33_1.pdf#p8-p9, TB 37 (optional depth)]
---

Builds on: [[trapezoid-aliasing-chebyshev]] (quadrature as "which functions are integrated exactly", Chebyshev polynomials and their recurrence) and [[arnoldi-lanczos]] (Lanczos is Gram-Schmidt on a Krylov sequence with a three-term recurrence). Level-2 extension: the statement, the exactness idea, the Lanczos link and one worked example; the course covers L36-L37 in lecture only (no notes, pset or exam), so the derivations below are taught directly.

## Statement

The move: for $I=\int w(x)f(x)\,dx$ with a fixed weight $w\ge0$, choose the $n$ nodes as the roots of the degree-$n$ orthogonal polynomial $q_n$ for the inner product $(p,q)=\int w\,pq\,dx$, with the interpolatory weights. Then the $n$-point rule integrates every polynomial of degree $\le2n-1$ exactly (twice the degree of any rule with free weights and fixed nodes, because the nodes are free too).

Where the orthogonal polynomials come from (course-pages L36): Gram-Schmidt on $\{1,x,x^2,\dots\}$ in $(\cdot,\cdot)$, which is the same as running Lanczos on the self-adjoint operator "multiply by $x$" starting from $1$, giving a three-term recurrence. The nodes and weights are the eigenvalues and eigenvector data of the resulting tridiagonal (Jacobi) matrix: the Golub-Welsch method, $O(n^2)$.

$$\boxed{\int w\,p\,dx=\sum_{i=1}^nw_ip(x_i)\ \text{ for all }\deg p\le2n-1,\qquad x_i=\text{eig}(J_n),\quad w_i=\mu_0\,(v_i)_1^2}$$

where $\mu_0=\int w$, $J_n$ is the Jacobi matrix, and $v_i$ is the unit eigenvector for $x_i$.

Read it as: the weight function is absorbed into the nodes once and for all, so a nasty $w$ (singular, discontinuous) costs nothing per integral; only the smooth part $f$ must be well approximated by polynomials.

## Why it works

Indexing: the course summary writes "roots of an orthogonal polynomial $q_{n+1}$ of degree $n$" because its list starts at $q_1=1$; here $q_n$ has degree $n$.

**Exactness (the beautiful proof, course-pages L36; written out here, taught directly; optional depth: Trefethen & Bau Lecture 37).** Take $\deg p\le2n-1$ and divide by $q_n$: $p=q_nh+r$ with $\deg h\le n-1$ and $\deg r\le n-1$. Then
- $\int w\,q_nh=0$, since $q_n$ is orthogonal to all polynomials of lower degree;
- at a node, $q_n(x_i)=0$, so $p(x_i)=r(x_i)$;
- the $n$-point interpolatory rule (weights chosen so that it is exact on degree $\le n-1$) integrates $r$ exactly.

So $\int wp=\int wr=\sum w_ir(x_i)=\sum w_ip(x_i)$.

**The roots are real, simple and inside the interval** (taught directly): if $q_n$ had fewer than $n$ sign changes in the interval, multiplying by a polynomial with the same sign changes would give $\int wq_n\cdot(\text{that})\ne0$ against orthogonality. **Weights are positive**: apply the rule to $\ell_i^2$ (square of the Lagrange basis polynomial, degree $2n-2$): $0<\int w\ell_i^2=\sum_jw_j\ell_i(x_j)^2=w_i$. Positive weights mean no cancellation, which is why Gauss rules are numerically benign.

**Three-term recurrence.** Multiplication by $x$ is self-adjoint for $(\cdot,\cdot)$: $(xp,q)=(p,xq)$. In the orthonormal basis $p_0,p_1,\dots$, $xp_j$ is orthogonal to $p_k$ for $k<j-1$ because $(xp_j,p_k)=(p_j,xp_k)=0$ ($xp_k$ has degree $k+1<j$). So
$$xp_j=\beta_{j-1}p_{j-1}+\alpha_jp_j+\beta_jp_{j+1},$$
exactly the Lanczos recurrence for the operator $x$ (one more reason Lanczos produces tridiagonal matrices).

**Golub-Welsch.** Stack $P(x)=(p_0(x),\dots,p_{n-1}(x))^T$. The recurrence reads $xP(x)=J_nP(x)+\beta_{n-1}p_n(x)e_n$, with $J_n$ the symmetric tridiagonal matrix of $\alpha_j$ (diagonal) and $\beta_j$ (off-diagonals). At a root $x_i$ of $p_n$ the last term vanishes: $J_nP(x_i)=x_iP(x_i)$. So the nodes are the $n$ eigenvalues of $J_n$ (symmetric tridiagonal eigenproblem, $O(n^2)$ by QR iteration; [[eigenvalue-algorithms-qr-iteration]]). For the weights, the rule is exact on $p_jp_k$ (degree $\le2n-2$), so $\sum_iw_ip_j(x_i)p_k(x_i)=\delta_{jk}$: the $n\times n$ matrix with entries $\sqrt{w_i}\,p_j(x_i)$ is orthogonal, and its $i$-th column $u_i$ is a unit eigenvector of $J_n$ for $x_i$. Its first entry is $\sqrt{w_i}\,p_0=\sqrt{w_i/\mu_0}$, so $w_i=\mu_0(v_i)_1^2$ for the normalized eigenvector $v_i$.

**Worked example (Legendre, $w=1$ on $[-1,1]$, $n=2$).** $\mu_0=2$, the monic polynomials are $q_1=x$, $q_2=x^2-\frac13$, and the recurrence coefficients are $\alpha_j=0$, $\beta_1=1/\sqrt3$ (the Legendre formula $\beta_j=j/\sqrt{4j^2-1}$). $J_2=\begin{pmatrix}0&1/\sqrt3\\1/\sqrt3&0\end{pmatrix}$ has eigenvalues $\pm1/\sqrt3$ (the roots of $q_2$) with eigenvectors $(1,\pm1)/\sqrt2$, so $w_i=2\cdot\frac12=1$. Check exactness up to degree $3$: $\int_{-1}^1x^2dx=\frac23=\frac13+\frac13$, and odd monomials cancel by symmetry. Two function evaluations integrate cubics exactly.

## Variants and scaling up

- **Classical families** (course-pages L36): Legendre ($w=1$), Chebyshev ($w=1/\sqrt{1-x^2}$, whose recurrence $T_{k+1}=2xT_k-T_{k-1}$ was already seen in [[trapezoid-aliasing-chebyshev]]), Gegenbauer, Laguerre ($e^{-x}$ on $[0,\infty)$), Hermite ($e^{-x^2}$ on $\mathbb R$; compare [[hermite-gaussian-expansion]]). Each has its own three-term recurrence.
- **Lanczos quadrature** (taught directly): for symmetric $A$ and a vector $u$, $u^Tf(A)u$ is $\int f\,d\mu$ for the spectral measure of $(A,u)$; $n$ steps of Lanczos give $\|u\|^2e_1^Tf(T_n)e_1=\sum_iw_if(\theta_i)$, which is the $n$-point Gauss rule for that measure. This is the same Jacobi-matrix statement, and the reason the Krylov/CG error formulas are quadrature errors ([[conjugate-gradient]]).
- **Fast algorithms:** $O(n)$ methods for the nodes and weights exist (Julia FastGaussQuadrature, course-pages L36); Golub-Welsch was the standard for a long time.
- **Convergence:** for analytic $f$ the rate is exponential, by a more complicated analysis (course-pages L36, not reproduced).
- **Adaptivity and nesting** (course-pages L37): nested rules (Clenshaw-Curtis, Gauss-Kronrod, Gauss-Patterson) give a-posteriori error estimates, because the difference between two rules estimates the error of the cruder one; Gauss rules themselves are not nested, which is the point of Kronrod's extension. h-adaptive versus p-adaptive strategies. Multidimensional integration and the curse of dimensionality: the number of tensor-product points grows like $n^d$.
- **Gauss versus Clenshaw-Curtis:** a nearly even race per point for most integrands, though Gauss integrates degree $2n-1$ exactly and Clenshaw-Curtis only about $n$ (Trefethen 2008, named in course-pages L34/L36; not read).

## Recognition

- An integral with a fixed weight (singular endpoint, Gaussian, exponential) against smooth functions, to be done many times: Gaussian quadrature for that weight.
- "Integrate polynomials of degree up to $2n-1$ with $n$ points": Gauss.
- Element integrals in finite elements: Gauss-Legendre rules of enough points for the integrand's polynomial degree ([[fe-construction-assembly]]).
- A tridiagonal matrix from Lanczos or CG, and a question about $e_1^Tf(T)e_1$ or the CG error: quadrature.
- Orthogonal polynomials defined by a weight: the three-term recurrence is automatic.

## Applications

- Orthogonal polynomial families, the Lanczos equivalence, three-term recurrence, Golub-Welsch as $O(n^2)$ eigenvalue method (sources/18.335/course-pages.txt#lec36; lecture-only, no pset or exam).
- Weighted Clenshaw-Curtis versus Gauss for nasty weights; Gauss versus Clenshaw-Curtis comparison (sources/18.335/course-pages.txt#lec34, #lec36).
- Adaptive quadrature, nested rules, multidimensional integration (sources/18.335/course-pages.txt#lec37).
- Chebyshev polynomials as the orthogonal family for $1/\sqrt{1-x^2}$ (sources/18.335/lec33_1.pdf#p8-p9).
- Gauss-Legendre element integrals in the finite element method: [[fe-construction-assembly]].
- Worked example above (Legendre, $n=2$), taught directly.

## Facets

- statement
- derivation
- recognition
- applications
- weighted-inner-product
- orthogonal-polynomials-by-gram-schmidt
- three-term-recurrence
- exactness-2n-minus-1
- positive-weights
- jacobi-matrix-golub-welsch
- lanczos-quadrature
- classical-families
- gauss-kronrod-nested
- adaptive-h-vs-p
- curse-of-dimensionality

## Miss notes

<!-- lg.py and Claude append short notes here about what went wrong in reviews. -->
