---
id: anderson-acceleration
title: Anderson acceleration (Anderson(m), DIIS, Pulay mixing)
areas: [nonlinear-solvers]
prereqs: [contraction-mapping, gmres, qr-least-squares]
confusable: [newton-krylov-jfnk, broyden-secant, vector-extrapolation]
shares_idea: [gmres, broyden-secant, implicit-differentiation, krylov-polynomial-argument, stationary-iterations-splitting, vector-extrapolation]
sources: [sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh1.ipynb#cell32, sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh4.ipynb#cell5, sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh4.ipynb#cell6, sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh4.ipynb#cell7, sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh4.ipynb#cell8, sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh4.ipynb#cell10, sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh4.ipynb#cell11, sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh4.ipynb#cell12, sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh4.ipynb#cell13, sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh4.ipynb#cell15, sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh4.ipynb#cell17, sources/nonlinear-solvers/kelley-notebooks/Images/Alg4dot1.png, sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh4s.ipynb#cell6, sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh4s.ipynb#cell8, sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh4s.ipynb#cell10, sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh4s.ipynb#cell12, sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh4s.ipynb#cell18, sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh5.ipynb#cell6, sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh5.ipynb#cell7, sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh5.ipynb#cell9, sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh5.ipynb#cell11, sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh5.ipynb#cell14, sources/nonlinear-solvers/SIAMFANLEquations/src/Solvers/aasol.jl, arXiv:2507.11746]
---

## Statement

The move: **to speed up (or rescue) Picard iteration on $x=G(x)$ without derivatives, reuse the history.** Keep the last $m+1$ residuals $F(x_j)=G(x_j)-x_j$, find their affine combination (coefficients summing to 1) of smallest norm, and apply the same coefficients to the $G$-values. On a linear problem this is GMRES; on a nonlinear one it is a multisecant quasi-Newton method that never needs a Jacobian-vector product.

Kelley's Algorithm 4.1, `anderson`$(x_0,G,m,\beta)$: $x_1=G(x_0)$; for $k\ge1$ choose $m_k\le\min(m,k)$, set $F(x_k)=G(x_k)-x_k$, and solve
$$\min_\alpha\Big\|\sum_{j=0}^{m_k}\alpha_j^kF(x_{k-m_k+j})\Big\|\quad\text{s.t.}\quad\sum_{j=0}^{m_k}\alpha_j^k=1,$$
$$x_{k+1}=(1-\beta)\sum_{j=0}^{m_k}\alpha_j^kx_{k-m_k+j}+\beta\sum_{j=0}^{m_k}\alpha_j^kG(x_{k-m_k+j}).$$
$m$ is the depth (typically $\le10$), $\beta$ the mixing (damping) parameter; Anderson(0) is Picard.

- **Assumption 4.3.1 / Theorem 4.6** (CK19 version of TK15): $G$ is a $C^1$ contraction on $D$ with constant $\sigma$ and unique fixed point $x^*$; at each $k$ the coefficients satisfy $\sum_j\alpha_j^k=1$, $\sum_j|\alpha_j^k|\le M_\alpha$, $x_{k+1}=\sum_j\alpha_j^kG(x_{k-m_k+j})$ and $\|\sum_j\alpha_j^kF(x_{k-m_k+j})\|\le\|F(x_k)\|$. If $\|x_0-x^*\|$ is small enough, the iteration converges and
$$\limsup_{k\to\infty}\big(\|F(x_k)\|/\|F(x_0)\|\big)^{1/k}\le\sigma .$$
- **Engine** (the two identities the theory runs on; derivations below):
$$\boxed{\sum_j\alpha_jG(x_j)=G\Big(\sum_j\alpha_jx_j\Big)\ \text{for affine }G,\qquad F(x_{k+1})\approx G'(x^*)\sum_j\alpha_j^kF(x_{k-m_k+j})\ \Rightarrow\ \|F(x_{k+1})\|\lesssim\sigma\|F(x_k)\|}$$

Read it as: the least-squares step finds the best point in the affine span of the history (judged by its residual), and one application of $G$ then contracts that best residual by $\sigma$. Since the best combination is never worse than the latest iterate alone, Anderson is (to first order) never worse than Picard, and usually much better because the optimisation is over $m+1$ directions instead of one.

## Why it works

1. **Affine maps commute with affine combinations.** If $G(x)=Mx+b$ and $\sum_j\alpha_j=1$, then $\sum_j\alpha_jG(x_j)=M\sum_j\alpha_jx_j+b=G(\bar x)$ with $\bar x=\sum_j\alpha_jx_j$, and likewise $F(\bar x)=\sum_j\alpha_jF(x_j)$. So the least-squares problem chooses $\bar x$ in the affine hull of the history to minimise $\|F(\bar x)\|$, and $x_{k+1}=G(\bar x)$ (for $\beta=1$). The sum-to-one constraint is exactly what makes this identity hold.
2. **Linear case = GMRES** (Walker-Ni; Saad's Theorem 6.4, from paper; sketch taught directly). For $G(x)=Mx+b$, $F(x)=b-(I-M)x$ is the residual of $(I-M)x=b$. With $m=\infty$, by induction $x_j-x_0\in\mathcal K_j(I-M,F(x_0))$, and if the GMRES residuals strictly decrease the history spans all of $x_0+\mathcal K_k$. Then $\bar x_k$ minimises $\|b-(I-M)\bar x\|$ over $x_0+\mathcal K_k$, i.e. $\bar x_k=x_k^{GMRES}$, and $x_{k+1}=G(x_k^{GMRES})$ (precise hypotheses: $I-M$ nonsingular, same $x_0$, $\|r_{i-1}^{GMRES}\|>\|r_i^{GMRES}\|$ for $0<i<k$). Kelley: the two iterations "can be transformed into one another in most cases" for linear problems, but Anderson stores 2-3 times as much.
3. **Nonlinear first-order picture** (taught directly; the idea behind TK15's proof). Let $A=G'(x^*)$ and $e_j=x_j-x^*$. To first order $F(x_j)\approx(A-I)e_j$ and $x_{k+1}-x^*=\sum_j\alpha_j(G(x_j)-x^*)\approx A\sum_j\alpha_je_j$. Hence
$$F(x_{k+1})\approx(A-I)A\sum_j\alpha_je_j=A\,(A-I)\sum_j\alpha_je_j\approx A\sum_j\alpha_jF(x_j),$$
using that $A$ and $A-I$ commute. So $\|F(x_{k+1})\|\lesssim\|A\|\,\|\sum_j\alpha_jF(x_j)\|\le\sigma\|F(x_k)\|$; the last step is the optimisation (or just the assumption $\|\sum\alpha_jF_j\|\le\|F(x_k)\|$). The neglected terms are $O(M_\alpha\|e\|^2)$, which is why $\sum|\alpha_j|$ must stay bounded and $x_0$ must be close. The theorem does not need the coefficients to be optimal, which is why constrained variants like EDIIS (nonnegative $\alpha$) are covered.
4. **Mixing is Anderson on $G_\beta$.** $(1-\beta)\sum\alpha_jx_j+\beta\sum\alpha_jG(x_j)=\sum\alpha_jG_\beta(x_j)$ with $G_\beta(x)=(1-\beta)x+\beta G(x)$; so state the theory for $\beta=1$ and apply it to $G_\beta$ (§4.2.1). Damping $G\to G_\beta$ maps each eigenvalue $\lambda$ of $G'$ to $1-\beta+\beta\lambda$ ([[contraction-mapping]]).
5. **Differences form** (§4.3.1). Write $\alpha_0=\theta_0$, $\alpha_j=\theta_j-\theta_{j-1}$, $\alpha_{m_k}=1-\theta_{m_k-1}$. Then $\sum_j\alpha_jF_j=F(x_k)-\sum_{j=0}^{m_k-1}\theta_j\big(F_{j+1}-F_j\big)$ (telescoping), so the constrained problem becomes the unconstrained least squares $\min_\theta\|F(x_k)-D_F\theta\|$ and $x_{k+1}=G(x_k)-D_G\theta$, where the columns of $D_F$, $D_G$ are consecutive differences. Keep a QR factorisation of $D_F$: append a column by classical Gram-Schmidt twice; delete the oldest by a QR of the Hessenberg $\tilde R$ (drop $R$'s first column, refactor, rotate $Q$). Storage: $D_F$, $D_G$, and the product $QQ^1$, about $3m-1$ vectors, vs about $m$ for GMRES($m$).
6. **Ill-conditioning is harmless** (TK15, §4.2.1): the proof only uses the residual of the least-squares problem, not accurate coefficients. Production codes even use normal equations.
7. **Multisecant view** (Saad §6.7.1, from paper). With $\mathcal X_j,\mathcal F_j$ the difference matrices, AA is $x_{j+1}=x_j-G_jf_j$ with $G_j=-\beta I+(\mathcal X_j+\beta\mathcal F_j)(\mathcal F_j^T\mathcal F_j)^{-1}\mathcal F_j^T$, which satisfies the type-II multisecant condition $G_j\mathcal F_j=\mathcal X_j$ and minimises $\|G_j+\beta I\|_F$ under it: a rank-$m$ block version of Broyden's second ("bad") update ([[broyden-secant]]).

**Worked example (computed here).** Scalar linear $G(x)=0.9x+1$, $x^*=10$, $x_0=0$. Picard: $x_1=1$, error shrinks by 0.9 per step. Anderson(1): $F_0=G(0)-0=1$, $F_1=G(1)-1=0.9$. Minimise $|\alpha_0F_0+\alpha_1F_1|$ with $\alpha_0+\alpha_1=1$: $\alpha_0+0.9(1-\alpha_0)=0$ gives $\alpha_0=-9$, $\alpha_1=10$. Then $x_2=-9G(0)+10G(1)=-9+19=10=x^*$. One least-squares step finished the problem: in 1-D, Anderson(1) is the secant method on $F$, and on a linear problem secant is exact (GMRES in one dimension).

## Variants and scaling up

- **Theory beyond Thm 4.6** (§4.3; Saad §6.7.6, from paper): for $m=1$ with least squares the coefficients stay bounded and the iteration is q-linear with factor $\hat c=(3c-c^2)/(1-c)$ if $\hat c<1$; Evans-Pollock-Rebholz-Xiao: Anderson improves linear rates by the least-squares gain but slows quadratically convergent iterations. Only local theory exists; Anderson can fail from a poor $x_0$ (metallic SCF with small HOMO-LUMO gap), where small mixing and EDIIS are used.
- **Choosing $m_k$**: $\min(m,k)$; adapting $m_k$ to control conditioning is possible but Kelley finds overthinking it slows convergence.
- **Preconditioning a fixed-point map** (§4.1.3, HL21): $G_P(x)=x-P(G(x)-x)$ with $P\approx(G'(x^*)-I)^{-1}$. Conversely, turn $F(x)=0$ into $G(x)=x-PF(x)$ with an approximate inverse $P$ (Cor 4.5).
- **Choosing the exposed variable in multiphysics** (§5.1.2): which unknown becomes the fixed-point variable is a modelling decision that sets the contractivity.
- **Relatives**: RRE / MPE (iterates-only extrapolation; AA's intermediate $\bar x_j$ equals RRE's output, Saad §6.7.2, from paper; [[vector-extrapolation]]); nonlinear GMRES, DIIS, Pulay mixing / CDIIS, interface quasi-Newton, CROP, EDIIS (names, §4.2).
- **Newton-Krylov vs Anderson** (§4.2, §5.1.5): Newton wins when even moderately accurate derivative information is cheap; Anderson wins when Jacobian-vector products are unavailable or costly, and sometimes even otherwise (a "poorly understood phenomenon"). Newton-GMRES is more regular on noncontractive maps and can need less storage than Anderson(10) ([[newton-krylov-jfnk]]).
- **Deep equilibrium models**: Anderson is a standard forward solver for $z=f_\theta(z,x)$, with the constrained least squares solved through its bordered KKT system $\begin{bmatrix}0&\mathbf 1^T\\\mathbf 1&G^TG\end{bmatrix}$ plus a small ridge, $m\approx5$ (from the Deep Implicit Layers tutorial, ch. 4, as recorded in the U16 proposal; not re-checked). The backward pass is [[implicit-differentiation]], a linear fixed-point problem that the same accelerator can solve.

## Recognition

- A fixed-point iteration you can only call as a black box (SCF loop, transport sweep, coupled multiphysics, DEQ layer), converging slowly or not at all, with no Jacobian-vector products: Anderson.
- Picard diverges but the map is "almost" contractive: Anderson($m\ge2$) may still converge (no residual monotonicity promised), or damp with $\beta$ (slower).
- A linear problem in fixed-point form $x=Mx+b$: Anderson with full history is GMRES on $(I-M)x=b$.
- "Minimise the norm of a combination of past residuals with coefficients summing to one" anywhere: it is this move.

## Applications

- **Fixed-point vs equation form, Picard, contraction mapping (Thm 4.1), Banach lemma, Cor 4.3** (sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh4.ipynb#cell5); **damping** (sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh4.ipynb#cell6); **equation to fixed point via approximate inverse** (sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh4.ipynb#cell7); **preconditioning fixed-point maps** (sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh4.ipynb#cell8).
- **Algorithm 4.1, names (DIIS, nonlinear GMRES, Pulay), applications (electronic structure RMG / DFTK.jl / Gaussian, neutron transport, hydrology, fluids, multiphysics, FSI), GMRES equivalence** (sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh4.ipynb#cell10, sources/nonlinear-solvers/kelley-notebooks/Images/Alg4dot1.png).
- **Algorithmic details: storage, Anderson(0)=Picard, mixing = Anderson on $G_\beta$, $\ell^2$ least squares, QR, normal equations work (TK15)** (sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh4.ipynb#cell11).
- **Assumption 4.3.1, Theorem 4.6, EDIIS, failure from poor initial iterates** (sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh4.ipynb#cell12).
- **Differences form, QR update / downdate, $3m-1$ vectors** (sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh4.ipynb#cell13); code `aa_qr_update!`, `downdate_aaqr!`; Toth-Kelley 2-D example converges to $10^{-13}$ with least-squares condition numbers $10^9$-$2.5\times10^{11}$ (docstring `tothk!`) (sources/nonlinear-solvers/SIAMFANLEquations/src/Solvers/aasol.jl).
- **H-equation, $c=0.99$, $H_0\equiv1$**: Anderson(1-3) needs far fewer $F$-evaluations than Newton-GMRES; Picard fails to converge in 20 iterations, yet beats the bound $\rho(G'(H^*))\le1-\sqrt{1-c}=0.9$ (predicts $0.9^{20}\approx0.12$, observed about $0.01$) because from $H_0\equiv1$ it builds the Taylor series in $c$ monotonically (Fig 4.1) (sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh4.ipynb#cell15); the Perron bound itself (sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh5.ipynb#cell14).
- **Left-preconditioned convection-diffusion $G(x)=x-PF(x)$ (not contractive)**: Picard and Anderson(1) diverge, Anderson($m\ge2$) converges with fewer $F$-evaluations than Newton-GMRES but nonmonotone residuals (Fig 4.2) (sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh4.ipynb#cell17); mixing $\beta=0.2$ makes the map contractive but performs worse (sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh4s.ipynb#cell6, sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh4s.ipynb#cell8); benchmarks (sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh4s.ipynb#cell10, sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh4s.ipynb#cell12).
- **Conductive-radiative heat transfer (multiphysics, exposing $\Theta$; source iteration = Picard on the transport integral equation, replaced by GMRES)**: Anderson(2) matches the benchmark tables; on noncontractive variants Anderson is irregular, Picard diverges, Newton-GMRES is regular (Figs 5.1-5.3) (sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh5.ipynb#cell6, sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh5.ipynb#cell7, sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh5.ipynb#cell9, sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh5.ipynb#cell11).
- **When derivatives are unavailable (SCF): Anderson** (sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh1.ipynb#cell32).
- **Projects: mixing on the H-equation; brute-force normal-equations Anderson and EDIIS** (sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh4s.ipynb#cell18) [project, no official solution].
- **Saad's review: AA algorithm with mixing, multisecant $G_j$, Walker-Ni Theorem 6.4, Toth-Kelley Theorem 6.5 and the $m=1$ factor, AA = RRE + mixing** (arXiv:2507.11746 §6.1, §6.7.1-6.7.6) (from paper).

Note (errata): §4.1 says "We will call $c$ the contractivity constant" after naming it $\sigma$; Cor 4.4 writes $x^*=B(x^*)$ for $x^*=G(x^*)$; Theorem 4.6 switches to $u^*$, $F(u_k)$ for $x^*$, $F(x_k)$; Theorem 4.1 writes "$D\in R^N$" for $D\subset R^N$. §4.4 says Picard "fails to converge in 20 iterations" while also reporting a residual reduction of about $0.01$ in 20 iterations: it means it has not met the tolerance, not that it diverges.

## Facets

- statement
- derivation
- recognition
- applications
- depth-m
- mixing-beta-as-G-beta
- sum-to-one-constraint
- affine-map-commutes-with-affine-combination
- ls-on-differences-telescoping
- qr-update-downdate
- storage-3m
- gmres-equivalence-walker-ni
- first-order-residual-contraction
- r-linear-no-worse-than-picard
- coefficients-bounded-M-alpha
- optimality-not-needed-ediis
- multisecant-type-II
- ls-gain-factor
- m1-factor-3c-minus-c2-over-1-minus-c
- slows-quadratic-iterations
- ill-conditioning-harmless
- local-only
- nonmonotone-residuals
- rescues-noncontractive-maps
- fixed-point-map-preconditioning
- exposed-variable-choice
- anderson-1-is-secant-in-1d
- deq-forward-solver
- diis-pulay-names (vocab)

## Miss notes

<!-- lg.py and Claude append short notes here about what went wrong in reviews. -->
