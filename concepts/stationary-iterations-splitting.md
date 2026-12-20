---
id: stationary-iterations-splitting
title: Stationary iterations from a splitting (Jacobi, Gauss-Seidel, SOR, Richardson) and the spectral radius
areas: [18.335]
prereqs: [conditioning-condition-number, discrete-laplacian-spectrum, eigenvalue-perturbation-nonnormality]
confusable: [gd-quadratic-stability, spectral-contraction]
shares_idea: [spectral-contraction, gibbs-sampling, dirichlet-form-poincare, path-coupling-dobrushin, gd-quadratic-stability, markov-chain-basics, ode-stability-regions-stiffness, fd-stability-von-neumann, augmented-lagrangian-admm, maximum-principle, contraction-mapping, descent-lemma-rate-hierarchy, integral-equations-born-series, preconditioning, multigrid-two-grid]
sources: [sources/18.335/github-fall2025/notes/Fall_18.335_Lecture9.pdf#p2, sources/18.335/github-fall2025/notes/Fall_18.335_Lecture9.pdf#p3, sources/18.335/github-fall2025/notes/Fall_18.335_Lecture9.pdf#p4, sources/18.335/github-fall2025/notes/Fall_18.335_Lecture9.pdf#p5, sources/18.335/github-fall2025/notes/Fall_18.335_Lecture9.pdf#p6, sources/18.335/github-fall2025/notes/Fall_18.335_Lecture9.pdf#p7, sources/18.335/github-fall2025/notes/Fall_18.335_Lecture9.pdf#p8, sources/18.335/github-fall2025/notes/Fall_18.335_Lecture9.pdf#p9, sources/18.335/github-fall2025/notes/Fall_18.335_Lecture10.pdf#p1, sources/18.335/github-fall2025/notes/Fall_18.335_Lecture10.pdf#p2, sources/18.335/github-fall2025/notes/Fall_18.335_Lecture10.pdf#p3, sources/18.335/github-fall2025/notes/Fall_18.335_Lecture10.pdf#p4, sources/18.335/github-fall2025/notes/Fall_18.335_Lecture10.pdf#p5, sources/18.335/github-fall2025/notes/Fall_18.335_Lecture10.pdf#p6, sources/18.335/github-fall2025/notes/Fall_18.335_Lecture10.pdf#p7, sources/18.335/github-fall2025/notes/Fall_18.335_Lecture10.pdf#p8, sources/18.335/github-fall2025/notes/Fall_18.335_Lecture10.pdf#p9, sources/18.335/github-fall2025/notes/Fall_18.335_Lecture10.pdf#p10, sources/18.335/github-fall2025/psets/pset2.pdf#p1, sources/18.335/github-fall2025/psets/pset2.pdf#p2, sources/18.335/github-fall2025/notes/Fall_18.335_Lecture19.pdf#p3, sources/18.335/course-pages.txt#lec21]
---

## Statement

The move: to solve $Ax=b$ when only a piece $C$ of $A$ is cheap to invert, **split** $A=(A-C)+C$ and iterate the fixed-point form $x=C^{-1}(C-A)x+C^{-1}b$. The error obeys $e_{k+1}=Be_k$ with $B=C^{-1}(C-A)=I-C^{-1}A$, so everything (whether it converges, how fast, for which $A$) is a statement about the **spectrum of $B$**. Choosing $C$ = diagonal / lower triangle / relaxed lower triangle / scaled identity gives Jacobi / Gauss-Seidel / SOR / Richardson.

Notation (F25): $A=L+D+U$ with $L$ strictly lower, $D$ diagonal, $U$ strictly upper (plus signs; Saad writes $A=D-E-F$, so signs flip). The iteration is $x_{k+1}=Bx_k+f$, $f=C^{-1}b$ (Lecture9#p9, Lecture10#p2-p3):

$$C_J=D,\ B_J=I-D^{-1}A;\qquad C_{GS}=D+L,\ B_{GS}=-(D+L)^{-1}U;\qquad C_{SOR}=L+\tfrac D\omega,\ B_{SOR}=-(L+\tfrac D\omega)^{-1}\big[(1-\tfrac1\omega)D+U\big];$$
$$C=\tfrac D\omega\ (\text{relaxed Jacobi, JOR}):\ B_{JOR}=(1-\omega)I+\omega B_J;\qquad C=\tfrac I\omega\ (\text{Richardson}):\ B_R=I-\omega A.$$

$$\boxed{e_k=B^ke_0,\qquad x_k\to x^*\ \forall x_0\iff\rho(B)<1\iff\exists\text{ subordinate norm with }\|B\|<1,\qquad \lim_{k\to\infty}\|B^k\|^{1/k}=\rho(B)}$$

So $\|e_k\|\approx\rho(B)^k\|e_0\|$; F25 defines the convergence factor $\lim_k(\max_{x_0}\|d_k\|/\|d_0\|)^{1/k}=\rho(B)$ and the rate $\tau=-\log\rho(B)\approx\varepsilon$ when $\rho=1-\varepsilon$ (Lecture10#p1). Read it as: a stationary iteration is the power method on the error, so its speed is the spectral gap $1-\rho(B)$, exactly like a Markov chain's mixing ([[spectral-contraction]]).

Componentwise (Lecture10#p2-p3): Jacobi $x_i^{k+1}=\frac1{a_{ii}}[b_i-\sum_{j\ne i}a_{ij}x_j^k]$; Gauss-Seidel uses each new $x_j^{k+1}$ as soon as it is computed ($j<i$), which is "not good for parallel computing"; SOR $x_i^{k+1}=x_i^k+\frac\omega{a_{ii}}[b_i-\sum_{j\ge i}a_{ij}x_j^k-\sum_{j<i}a_{ij}x_j^{k+1}]$ (a relaxed GS step).

## Why it works

**1. Error recursion.** If $x_k\to x^*$ then $x^*=Bx^*+f$; subtract: $e_{k+1}=Be_k=B^{k+1}e_0$ (Lecture9#p7). Also $x_{k+1}=B^{k+1}x_0+\sum_{i=0}^kB^if$, so convergence for every $x_0$ is convergence of $B^k\to0$, which (testing on $e_j$) is the same as $B^kx\to0$ for all $x$ (Lecture9#p3-p4).

**2. $\rho(B)\le\|B\|$ for any submultiplicative norm.** Take $Bx=\lambda x$, $|\lambda|=\rho$, and any $y$ with $xy^T\ne0$: $\rho\|xy^T\|=\|Bxy^T\|\le\|B\|\|xy^T\|$ (Lecture9#p4-p5).

**3. Conversely, some subordinate norm has $\|B\|\le\rho(B)+\varepsilon$** (Lecture9#p5). Jordan form $J=P^{-1}BP$ with superdiagonal $\delta_i\in\{0,1\}$; conjugate by $D_\varepsilon=\mathrm{diag}(1,\varepsilon,\dots,\varepsilon^{n-1})$: $J_\varepsilon=D_\varepsilon^{-1}JD_\varepsilon$ has superdiagonal $\varepsilon\delta_i$, so $\|J_\varepsilon\|_\infty\le\rho+\varepsilon$. The vector norm $\|x\|:=\|D_\varepsilon^{-1}P^{-1}x\|_\infty$ induces $\|B\|=\|J_\varepsilon\|_\infty$. (The norm is built from $B$; the scaling trades the Jordan coupling for a small $\varepsilon$.)

**4. Equivalence theorem** (Lecture9#p6): $B^k\to0\Rightarrow\rho<1$ (apply to an eigenvector: $|\lambda|^k\|x\|\to0$); $\rho<1\Rightarrow$ step 3 with $\varepsilon<1-\rho$; $\|B\|<1\Rightarrow\|B^k\|\le\|B\|^k\to0$. A specific norm with $\|B\|\ge1$ proves nothing: "sufficient but not necessary".

**5. Gelfand** (Lecture9#p6-p7): $\rho(B)=\rho(B^k)^{1/k}\le\|B^k\|^{1/k}$; and $B_\varepsilon=B/(\rho+\varepsilon)$ has $\rho(B_\varepsilon)<1$, so $B_\varepsilon^k\to0$ and $\|B^k\|^{1/k}=(\rho+\varepsilon)\|B_\varepsilon^k\|^{1/k}<\rho+\varepsilon$ for large $k$. Worked example (Lecture9#p7): $B=\begin{pmatrix}1/2&0\\1/4&1/2\end{pmatrix}$, $B^k=\begin{pmatrix}2^{-k}&0\\k2^{-k-1}&2^{-k}\end{pmatrix}$, $\|B^k\|_\infty=2^{-k}(1+\frac k2)$ (transient growth factor $1+k/2$ from the Jordan block) but $\|B^k\|_\infty^{1/k}\to\frac12=\rho$.

**6. Bounds when $\|B\|=q<1$** (Lecture9#p8): from $x_k-x^*=B(x_{k-1}-x_k)+B(x_k-x^*)$, $\|x_k-x^*\|\le\frac q{1-q}\|x_k-x_{k-1}\|$ (a posteriori) $\le\frac{q^k}{1-q}\|x_1-x_0\|$ (a priori). Same bounds as the Banach fixed-point theorem ([[contraction-mapping]]).

**7. Diagonal dominance $\Rightarrow$ Jacobi and GS converge** (Lecture10#p4-p6). Strict: $\|B_J\|_\infty=\max_i\sum_{j\ne i}|a_{ij}|/|a_{ii}|<1$. GS: if $\lambda$ is an eigenvalue of $B_{GS}$ then $0=\det(\lambda I+(D+L)^{-1}U)$, so $\det(\lambda(D+L)+U)=0$; but for $|\lambda|\ge1$ the matrix $\lambda(D+L)+U$ is still strictly diagonally dominant (the diagonal is scaled by $|\lambda|$, the upper part is not), hence nonsingular: contradiction, so $\rho(B_{GS})<1$. Irreducibly diagonally dominant (irreducible = the graph $i\to j$ iff $a_{ij}\ne0$ is strongly connected, Lecture10#p4): Jacobi has $|\lambda|\le1$; if $|\lambda|=1$ then $B_J-\lambda I$ singular means $D(1-\lambda)-A$ singular, but $|a_{ii}(1-\lambda)-a_{ii}|=|a_{ii}|\ge\sum_{j\ne i}|a_{ij}|$ makes it irreducibly diagonally dominant, hence nonsingular (lemma on Lecture10#p5).

**8. HPD $A$: Jacobi converges iff $2D-A\succ0$** (Lecture10#p7). $B_J=D^{-1/2}(I-D^{-1/2}AD^{-1/2})D^{1/2}$, so the eigenvalues are $1-\mu$ with $\mu$ real eigenvalues of $D^{-1/2}AD^{-1/2}\succ0$; $|1-\mu|<1\iff\mu<2\iff2I-D^{-1/2}AD^{-1/2}\succ0\iff2D-A\succ0$.

**9. SOR needs $\omega\in(0,2)$, and that suffices for HPD** (Lecture10#p7-p8). Necessary: $\prod\lambda_i=\det B_{SOR}=\det(\omega L+D)^{-1}\det[(1-\omega)D-\omega U]=(1-\omega)^n$, so $\rho\ge|1-\omega|$. Sufficient for HPD: from $[(1-\omega)D-\omega U]x=\lambda(D+\omega L)x$ write $2[(1-\omega)D-\omega U]=(2-\omega)D-\omega A-\omega(U-L)$ and $2(D+\omega L)=(2-\omega)D+\omega A-\omega(U-L)$; multiply by $x^*$ with $d=x^*Dx>0$, $a=x^*Ax>0$, $x^*(U-L)x=iu$ ($u$ real since $L^*=U$):
$$|\lambda|^2=\frac{[(2-\omega)d-\omega a]^2+\omega^2u^2}{[(2-\omega)d+\omega a]^2+\omega^2u^2}<1\quad(\omega\in(0,2)).$$

**10. Optimal relaxation.** JOR (Lecture10#p8-p9): eigenvalues $1-\omega(1-\lambda_i)$ for real $\lambda_i\in[\lambda_{min},\lambda_{max}]\subset(-1,1)$ of $B_J$; the max of two V-shaped lines is minimised where $1-(1-\lambda_{max})\omega=(1-\lambda_{min})\omega-1$: $\omega^*=1/(1-\bar\lambda)$, $\bar\lambda=\frac{\lambda_{max}+\lambda_{min}}2$, optimal $\rho(B_{JOR})=\frac{\lambda_{max}-\lambda_{min}}{2(1-\bar\lambda)}\le\rho(B_J)$ (it is the minimum over $\omega$, and $\omega=1$ is plain Jacobi), with equality iff $\bar\lambda=0$, i.e. $\lambda_{min}=-\lambda_{max}$. (It need not be below $\lambda_{max}$: $\lambda\in[-0.9,0.5]$ gives $\frac{1.4}{2.4}\approx0.58$.) SOR (Young, stated without proof, Lecture10#p9): if $A$ is **consistently ordered** (eigenvalues of $-D^{-1}(\alpha L+\alpha^{-1}U)$ independent of $\alpha$; every tridiagonal matrix with nonzero diagonal is), then
$$\rho(B_J)^2=\rho(B_{GS}),\qquad\omega^*=\frac2{1+\sqrt{1-\rho(B_J)^2}},\qquad\rho(B_{SOR,\omega^*})=\frac{1-\sqrt{1-\rho(B_J)^2}}{1+\sqrt{1-\rho(B_J)^2}}.$$
"GS converges twice as fast as Jacobi."

**11. Richardson** (F25 pset2 P3(b), expected answer, no posted solution): $B_R=I-\omega A$, HPD $A$ with $\lambda_1\ge\dots\ge\lambda_n>0$, eigenvalues $1-\omega\lambda_i$; converges for $\omega\in(0,2/\lambda_1)$; minimising $\max(|1-\omega\lambda_n|,|1-\omega\lambda_1|)$ gives $\omega^*=\frac2{\lambda_1+\lambda_n}$ and $\rho=\frac{\kappa-1}{\kappa+1}$, $\kappa=\lambda_1/\lambda_n$. This is GD with fixed step on $\frac12x^*Ax-\mathrm{Re}\,b^*x$ ([[gd-quadratic-stability]]) and forward Euler in pseudo-time ([[ode-stability-regions-stiffness]]).

**12. Symmetric Gauss-Seidel converges for every HPD $A$** (F25 pset2 P3(a); the proof below is taught directly, the pset suggests adapting the SOR proof). Sweep forward then backward: $(D+L)x_{k+1/2}=-Ux_k+b$, $(D+U)x_{k+1}=-Lx_{k+1/2}+b$, so $B=(D+U)^{-1}L(D+L)^{-1}U=I-MA$ with $M=(D+U)^{-1}D(D+L)^{-1}$ (Lecture19#p3). Then $M^{-1}=(D+L)D^{-1}(D+U)=A+LD^{-1}U=A+LD^{-1}L^*\succeq A$, and $M\succ0$. So the eigenvalues of $MA$ (similar to $A^{1/2}MA^{1/2}\succ0$) lie in $(0,1]$, and those of $B$ in $[0,1)$.

## Variants and scaling up

- **Model problem** (taught directly; cross-check [[discrete-laplacian-spectrum]]): 1D Dirichlet Poisson $A=\frac1{h^2}\mathrm{tridiag}(-1,2,-1)$, $h=1/n$. $B_J=I-\frac{h^2}2A$ has eigenvalues $1-2\sin^2\frac{k\pi h}2=\cos k\pi h$, so $\rho(B_J)=\cos\pi h\approx1-\frac{\pi^2h^2}2$: $O(n^2)$ sweeps to gain a digit. Tridiagonal, so Young applies: $\rho(B_{GS})=\cos^2\pi h$, $\omega^*=\frac2{1+\sin\pi h}$, $\rho(B_{SOR})=\frac{1-\sin\pi h}{1+\sin\pi h}\approx1-2\pi h$: $O(n)$ sweeps. The slow modes are the *smooth* ones ($k$ small); high-$k$ modes have $|\cos k\pi h|$ near 1 too for plain Jacobi, which is why multigrid uses *damped* Jacobi ([[multigrid-two-grid]]).
- **Symmetric SOR** (Lecture10#p3): $(D+\omega L)x_{k+1/2}=[(1-\omega)D-\omega U]x_k+\omega b$, $(D+\omega U)x_{k+1}=[(1-\omega)D-\omega L]x_{k+1/2}+\omega b$; better for symmetric $A$, and its $M$ is symmetric so it can precondition CG.
- **As preconditioners** (Lecture10#p10; Lecture19#p3; 2019 course-pages.txt#lec21): $x_{k+1}=C^{-1}(C-A)x_k+C^{-1}b$ is Richardson on $C^{-1}Ax=C^{-1}b$, so $\rho(I-C^{-1}A)<1$ "in some sense" means $C^{-1}\approx A^{-1}$. In F25's convention $C_J=D$, $C_{GS}=D+L$, $C_{SOR}=\frac1\omega(D+\omega L)$ (see erratum). Matrix-free product $C^{-1}Ax=[I-C^{-1}(C-A)]x$: $r=(C-A)x$, $w=C^{-1}r$, return $x-w$. See [[preconditioning]].
- Why rarely used alone (Lecture10#p10): hard to guarantee convergence, slow, GS/SOR hard to parallelise; but they are smoothers in multigrid (the margin note there says Jacobi is "optimal" in that special case) and preconditioners.
- Vocab (optional depth: Saad, *Iterative Methods for Sparse Linear Systems*, ch. 4; not local): regular splittings and M-matrices ($A^{-1}\ge0$ gives $\rho(M^{-1}N)<1$), ADI / Peaceman-Rachford, block Jacobi/GS.
- Contraction view from other units: Banach-lemma estimates and damping as a Richardson-type shift (Kelley, sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh4.ipynb §4.1-4.1.1); the Born series is a stationary iteration (sources/18.303/inhomog_notes.pdf#p4; [[integral-equations-born-series]]); Lax-Milgram's existence proof is preconditioned Richardson with $\rho\in(0,2\alpha/C^2)$, and plain Richardson (9.5.2) is slow (sources/C6.4/farrell-notes.pdf §4.2, printed p35-37, and §9.5, printed p75; [[weak-formulation-lax-milgram]]); ADMM is one block Gauss-Seidel sweep of the augmented-Lagrangian subproblem (sources/6.7220/lec23-proximal-point-on-the-dual-and-primal-dual.pdf#p3; [[augmented-lagrangian-admm]]).

### Bridges to Markov chains (taught directly; not in any 18.335 source)

- **Jacobi on a graph Laplacian is a random walk.** For $L_G=D-W$, $B_J=I-D^{-1}L_G=D^{-1}W=P$, the simple random walk; damped Jacobi with $\omega=\frac12$ is the lazy walk $\frac12(I+P)$. $B_J$ is self-adjoint in the $D$-inner product via the same symmetrisation $D^{1/2}PD^{-1/2}$ as [[spectral-contraction]], so Jacobi's rate is the walk's spectral gap. Dirichlet boundary = walk killed at the boundary; $1-\rho=1-\cos\pi h\approx\pi^2h^2/2$ is the $O(n^2)$ mixing of a walk on a path ([[markov-chain-basics]]).
- **Gauss-Seidel is the mean of Gibbs sampling** for $\mathcal N(A^{-1}b,A^{-1})$: the conditional of $x_j$ given the rest is $\mathcal N\big((b_j-\sum_{k\ne j}a_{jk}x_k)/a_{jj},\,1/a_{jj}\big)$, so a systematic-scan Gibbs update is a GS update plus independent noise, and the mean error contracts by $B_{GS}$. Random scan = randomized GS = randomized coordinate descent on $\frac12x^TAx-b^Tx$ (memory-sourced: Goodman-Sokal 1989, Fox-Parker 2017; [[gibbs-sampling]]).
- **Poincare constant.** Damped Jacobi $I-\omega D^{-1}A$ contracts at a rate set by $\lambda_{min}(D^{-1}A)=\min_x\frac{x^TAx}{x^TDx}$, a Dirichlet form over a weighted variance ([[dirichlet-form-poincare]]).
- **Diagonal dominance $\approx$ Dobrushin.** Strict diagonal dominance (total influence of the other coordinates on $x_i$ below 1) is the Gaussian/linear form of Dobrushin's uniqueness condition, and $\|B_J\|_\infty<1$ is the matching one-step contraction ([[path-coupling-dobrushin]]).

## Recognition

- "Solve $Ax=b$ with only cheap diagonal/triangular solves", "will this sweep converge", "how many sweeps": write $B=I-C^{-1}A$ and look at $\rho(B)$.
- Diagonally dominant or irreducibly diagonally dominant $A$: Jacobi and GS converge. HPD $A$: GS, SGS and SOR with $\omega\in(0,2)$ converge; Jacobi iff $2D-A\succ0$.
- A norm bound $\ge1$ does not mean divergence; transient growth with $\rho<1$ means a non-normal (Jordan-like) $B$.
- Tridiagonal / consistently ordered: use Young's $\rho_{GS}=\rho_J^2$ and $\omega^*$.
- "Fixed step on a quadratic", "forward Euler in pseudo-time", "power iteration on the error": all the same spectral-radius picture ([[gd-quadratic-stability]]); ask which matrix and which norm.

## Applications

- Convergence theory of $B^k$: $\rho\le\|\cdot\|$, Jordan-scaled norm, equivalence theorem, Gelfand, the $2\times2$ example (sources/18.335/github-fall2025/notes/Fall_18.335_Lecture9.pdf#p4-p7) [F25 only].
- A priori / a posteriori stopping bounds (Lecture9#p8).
- Jacobi/GS/SOR/JOR/Richardson/symmetric SOR definitions and componentwise forms (Fall_18.335_Lecture10.pdf#p1-p3).
- Diagonal dominance and irreducibility theorem with proof (Lecture10#p4-p6).
- HPD: Jacobi iff $2D-A\succ0$; SOR necessary $\omega\in(0,2)$; sufficient for HPD via the $|\lambda|^2$ formula (Lecture10#p7-p8).
- JOR optimal $\omega$; Young's theorem for consistently ordered matrices (Lecture10#p8-p9).
- **[pset] F25 pset2 P3(a)**: symmetric GS converges for every HPD matrix (sources/18.335/github-fall2025/psets/pset2.pdf#p1); no official solution; proof in step 12 above.
- **[pset] F25 pset2 P3(b)**: Richardson converges for $\omega\in(0,2/\lambda_1)$, $\omega^*=2/(\lambda_1+\lambda_n)$, implement and verify (pset2.pdf#p1-p2); no official solution.
- [pset, not for credit] F25 pset2 P4(d): stationary solvers on Hilbert systems vs direct methods (pset2.pdf#p2).
- Model problem rates $\cos\pi h$, $\cos^2\pi h$, $1-2\pi h$ (taught directly; [[discrete-laplacian-spectrum]]).
- Stationary iterations as preconditioners, matrix-free product (Lecture10#p10; Lecture19#p3); 2019: Jacobi/block-Jacobi only as preconditioners (sources/18.335/course-pages.txt#lec21).
- Neumann series bound $\|(I-B)^{-1}\|\le1/(1-\|B\|)$ (sources/18.335/github-fall2025/psets/pset1.pdf#p2 P3b) [F25 only]; Gershgorin and diagonal dominance ([[eigenvalue-perturbation-nonnormality]]).
- Richardson = GD on the quadratic with $\omega_{opt}=2/(\lambda_{min}+\lambda_{max})$ (U5/U8: [[descent-lemma-rate-hierarchy]], [[gd-quadratic-stability]]); Richardson = FE in pseudo-time with region $|1-\omega\lambda|<1$ (U10: [[ode-stability-regions-stiffness]]).
- Source iteration as Picard; damping as a shifted Richardson (sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh4.ipynb §4.1-4.1.1; SIAMFANLCh5.ipynb §5.1.3).
- Smoother inside multigrid ([[multigrid-two-grid]]).

Note (errata): Lecture10#p10 prints $C_{GS}=D-L$ and $C_{SOR}=\frac1\omega(D-\omega L)$, which is Saad's sign convention ($A=D-E-F$) and contradicts F25's own $A=L+D+U$ on #p2-p3; in F25's convention they are $D+L$ and $\frac1\omega(D+\omega L)$. Lecture10#p9 labels the optimal JOR value $\frac{\lambda_{max}-\lambda_{min}}{2(1-\bar\lambda)}$ as "$\rho(B_{SOR})$"; it is $\rho(B_{JOR})$; the same line claims it is $<\lambda_{max}$ when $\lambda_{max}\ne-\lambda_{min}$, which fails (counterexample in step 10); the correct comparison is $\le\rho(B_J)$. Lecture10#p3's SOR componentwise sum should run over $j\ge i$ (the $x_i^k$ term is included), as the red mark there indicates. Lecture10#p1 writes the iteration as $x_{k+1}=Bx_k+b$ with $b$ for $f$.

## Facets

- statement
- derivation
- recognition
- applications
- splitting-template
- error-recursion-B-power-k
- rho-le-norm
- jordan-scaled-norm
- equivalence-theorem
- gelfand-spectral-radius-formula
- transient-growth-jordan-example
- a-priori-a-posteriori-bounds
- jacobi-gs-sor-componentwise
- diagonal-dominance-convergence
- irreducibility-strong-connectivity
- spd-jacobi-2D-minus-A
- sor-omega-in-0-2
- sor-hpd-sufficient
- jor-optimal-omega
- young-optimal-omega
- richardson-optimal-omega
- symmetric-gs-hpd
- model-problem-cos-pi-h
- splitting-as-preconditioner
- regular-splittings-m-matrices (vocab)
- adi-peaceman-rachford (vocab)
- jacobi-is-random-walk
- gs-is-gaussian-gibbs
- diagonal-dominance-dobrushin

## Miss notes

<!-- lg.py and Claude append short notes here about what went wrong in reviews. -->
