---
id: gmres
title: GMRES: Arnoldi basis plus a small Hessenberg least-squares problem (minimise the residual over the Krylov space)
areas: [18.335, nonlinear-solvers]
prereqs: [arnoldi-lanczos, qr-least-squares, krylov-polynomial-argument]
confusable: [conjugate-gradient, arnoldi-lanczos]
shares_idea: [anderson-acceleration, vector-extrapolation, eigenvalue-perturbation-nonnormality, newton-krylov-jfnk, inexact-newton-forcing, galerkin-cea-quasioptimality, preconditioning]
sources: [sources/18.335/course-pages.txt#lec17, sources/18.335/course-pages.txt#lec20, sources/18.335/course-pages.txt#lec23, sources/18.335/pset4.pdf#p1, sources/18.335/pset4sol.pdf#p1, sources/18.335/exam11.pdf#p1, sources/18.335/exam11sol.pdf#p1, sources/18.335/exam11sol.pdf#p2, sources/18.335/exam13.pdf#p1, sources/18.335/exam13sol.pdf#p1, sources/18.335/exam13sol.pdf#p2, sources/18.335/github-spring19/notes/solver-options.pdf#p1, sources/18.335/github-fall2025/notes/Fall_18.335_Lecture16.pdf#p3, sources/18.335/github-fall2025/notes/Fall_18.335_Lecture16.pdf#p4, sources/18.335/github-fall2025/notes/Fall_18.335_Lecture17.pdf#p7, sources/18.335/github-fall2025/notes/Fall_18.335_Lecture17.pdf#p8, sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh3.ipynb#cell8]
---

## Statement

The move: for a general (non-Hermitian) nonsingular $A$ and $b$, take $x_n\in\mathcal K_n=\mathrm{span}\{b,Ab,\dots,A^{n-1}b\}$ that **minimises the residual** $\|b-Ax\|_2$ (course-pages.txt#lec20). Run Arnoldi ([[arnoldi-lanczos]]) with $q_1=b/\beta$, $\beta=\|b\|$, so that $AQ_n=Q_{n+1}\tilde H_n$ with $Q_{n+1}$ orthonormal and $\tilde H_n$ the $(n+1)\times n$ upper Hessenberg matrix. Write $x=Q_ny$. Since $b=\beta Q_{n+1}e_1$,
$$\|b-AQ_ny\|_2=\|Q_{n+1}(\beta e_1-\tilde H_ny)\|_2=\|\beta e_1-\tilde H_ny\|_2 .$$
$$\boxed{x_n=Q_ny_n,\qquad y_n=\arg\min_{y\in\mathbb C^n}\big\|\,\|b\|e_1-\tilde H_ny\,\big\|_2}$$
This is a small $(n+1)\times n$ least-squares problem ([[qr-least-squares]]), however large $m$ is. In polynomial language $b-Ax_n=p_n(A)b$ with $\deg p_n\le n$, $p_n(0)=1$, so (TB 35, course-pages.txt#lec20)
$$\frac{\|r_n\|}{\|b\|}\le\kappa(V)\min_{\deg p\le n,\ p(0)=1}\ \max_{\lambda\in\sigma(A)}|p(\lambda)|,\qquad A=V\Lambda V^{-1}.$$

Read it as: GMRES is the best residual you can get from $n$ matrix-vector products, computed by one orthogonalisation per step; how fast it converges is a question about polynomials that equal 1 at the origin and are small on the spectrum, with a penalty $\kappa(V)$ for non-normality.

## Why it works

**1. Reduction to $\tilde H_n$.** The only facts used are (i) $x\in\mathcal K_n\iff x=Q_ny$ for some $y$ (the columns of $Q_n$ span $\mathcal K_n$), (ii) $AQ_n=Q_{n+1}\tilde H_n$ (Arnoldi), and (iii) $b\in\mathrm{span}(q_1)$, so $b=\beta Q_{n+1}e_1$. Then $b-AQ_ny=Q_{n+1}(\beta e_1-\tilde H_ny)$ and $Q_{n+1}$ has orthonormal columns, so it preserves the 2-norm. The $m$-dimensional problem has become an $(n+1)\times n$ one. (Fact (iii) is why the starting vector of the Krylov space must be the right-hand side; see the restart example below.)

**2. A one-step example, computed.** For $n=1$, $\tilde H_1=\binom{h_{11}}{h_{21}}$ with $h_{11}=q_1^*Aq_1$, $h_{21}=\|Aq_1-h_{11}q_1\|$. Minimising $\|\beta e_1-\tilde H_1y\|$ projects $\beta e_1$ onto the column $\tilde H_1$; the leftover is
$$\|r_1\|=\beta\frac{|h_{21}|}{\sqrt{|h_{11}|^2+|h_{21}|^2}}.$$
Sanity check: if $q_1$ is an eigenvector, $h_{21}=0$ and $r_1=0$ (exact solution, breakdown, see below).

**3. Cost per step, Givens updating** (taught directly; the course states only "small least-squares problem"; the Givens version is the standard route, Saad ch. 6 / TB 35, not local). Step $n$ adds one column to $\tilde H_n$. Apply the $n-1$ stored Givens rotations to the new column, compute one new rotation that zeroes $h_{n+1,n}$, and apply it to the right-hand side as well. The rotated right-hand side's last entry is $\pm\|r_n\|$, so **the residual norm is available every step without forming $x_n$**; only when it is small enough solve the triangular system $Ry=\hat g$ and set $x=Q_ny$. Orthogonalisation costs $O(mn)$ at step $n$, the least-squares update $O(n)$. Memory: all $n$ basis vectors.

**4. The residual never grows.** $\mathcal K_n\subset\mathcal K_{n+1}$ and we minimise over the larger set, so $\|r_{n+1}\|\le\|r_n\|$. It need not decrease strictly (stagnation, below). In exact arithmetic it is exact at the latest at $n=m$.

**5. Breakdown is good news** (**[exam] Fall 2013 P1**). Arnoldi breaks down when $A^nb\in\mathcal K_n$, i.e. $A^nb=\sum_{k<n}c_kA^kb$. If $\ell$ is the first index with $c_\ell\neq0$, solve for the lowest-order term: $A^\ell b=\frac1{c_\ell}\big(A^nb-\sum_{\ell<k<n}c_kA^kb\big)$, so $b=A\cdot\frac1{c_\ell}\big(A^{n-\ell-1}b-\sum_{\ell<k<n}c_kA^{k-\ell-1}b\big)$, and the vector in brackets lies in $\mathcal K_n$ (powers $0\le k-\ell-1<n$). Hence $x=A^{-1}b\in\mathcal K_n$ and GMRES returns the exact solution (needs $A$ nonsingular). If $b$ is a combination of $n$ eigenvectors with distinct eigenvalues, breakdown happens at exactly step $n$ (exam13sol.pdf#p1).

**6. Convergence bound.** $r_n=p_n(A)b$ where $p_n$ minimises $\|p(A)b\|$ over degree-$n$ polynomials with $p(0)=1$ (because $b-Ax$ with $x=q(A)b$, $\deg q\le n-1$, equals $(I-Aq(A))b$ and $p(z)=1-zq(z)$ ranges over exactly those polynomials). For $A=V\Lambda V^{-1}$: $\|p(A)\|\le\|V\|\|p(\Lambda)\|\|V^{-1}\|=\kappa(V)\max_{\lambda}|p(\lambda)|$. Taking the minimiser gives the boxed bound. Consequences (course-pages.txt#lec20): clustered eigenvalues away from 0 are best (a few roots per cluster); a few outliers cost one step each (a root kills an outlier); spread-out eigenvalues are worst; near-normal $A$ ($\kappa(V)\approx1$) is favourable. A disk: eigenvalues in $B(c,\rho)$, $\rho<|c|$, give $\|r_n\|/\|b\|\le\kappa(V)(\rho/|c|)^n$ via $p(z)=(1-z/c)^n$ (Zarantonello, Lecture17#p7-p8 [F25 only]; Kelley's example $\kappa(V)=100$, disk radius $0.1$ about 1: $\le100\cdot0.1^n$, SIAMFANLCh3.ipynb#cell8). See [[krylov-polynomial-argument]].

**7. Not shift-invariant.** Arnoldi's polynomials are monic (leading coefficient 1), a set invariant under $\lambda\mapsto\lambda+\mu$, so Arnoldi on $A$ and $A+\mu I$ behave identically. GMRES's constraint is $p(0)=1$, which moves with the shift. This is natural: $Ax=b$ and $(A+\mu I)x=b$ can be very different problems (course-pages.txt#lec20).

## Variants and scaling up

- **Restart, GMRES($k$)** (course-pages.txt#lec20): after $k$ steps keep $x_k$ and restart. Unlike restarted Arnoldi for the largest $|\lambda|$, **restarted GMRES is not guaranteed to converge**; the cure is preconditioning ([[preconditioning]]).
- **Restart from a nonzero guess** (**[exam] Fall 2011 P2**, exam11sol.pdf#p1). The obvious choice, minimise $\|b-Ax\|$ over $x\in\mathcal K_n(A,x_0)$, is wrong: $b\notin\mathcal K_{n+1}$, so step 1 above fails and one is left with a huge $m\times n$ least-squares problem. Instead minimise over the correction: $\|b-A(x_0+d)\|=\|r_0-Ad\|$, $r_0=b-Ax_0$, with $d\in\mathcal K_n(A,r_0)$ and Arnoldi started at $\tilde q_1=r_0/\|r_0\|$. Then $r_0\in\mathrm{span}(\tilde q_1)$ again, $\min_y\|\tilde H_ny-\|r_0\|e_1\|$, $x=x_0+Q_ny$.
- **FOM, the Galerkin cousin** (**[pset] 2019 pset4 P1**, pset4.pdf#p1; solution pset4sol.pdf#p1). Instead of minimising, demand $b-Ax\perp\mathcal K_n$, $x=Q_ny$: $Q_n^*(b-AQ_ny)=0$ and $Q_n^*AQ_n=H_n$ (the square Hessenberg), so $H_ny=\beta e_1$. Same flavour as Rayleigh-Ritz; for Hermitian $A$ it is CG ([[conjugate-gradient]]); rarely used for general $A$ (course-pages.txt#lec20, Cullum reading).
- **Projection-method classification** (Lecture16#p3-p4 [F25 only]): $\tilde x=x_0+V(W^*AV)^{-1}W^*r_0$ with search space $\mathcal K$ and constraint space $\mathcal L$. $\mathcal L=\mathcal K$: FOM / CG. $\mathcal L=A\mathcal K$: GMRES (this is exactly "minimise the residual"), also GCR, ORTHOMIN, and MINRES, CR for Hermitian $A$. $\mathcal L=\mathcal K(A^*)$: BiCG, QMR, BiCGSTAB.
- **Hermitian indefinite**: MINRES is GMRES with Lanczos (three-term, $O(1)$ vectors); $\kappa(V)=1$ there.
- **Non-Hermitian solver choices** (course-pages.txt#lec23; solver-options.pdf#p1): plain BiCG almost never (can break down); stabilised descendants BiCGSTAB($\ell$) and QMR are worth trying; GMRES if it converges in $\lesssim100$ steps (e.g. with a good preconditioner), else restarted GMRES, QMR, or BiCGSTAB($\ell$) with $\ell>1$ most reliable (BiCGSTAB, QMR: vocab).
- **Inside Newton-Krylov**: only $Av$ is needed, so $Av\approx(F(x+hv)-F(x))/h$ with no Jacobian ([[newton-krylov-jfnk]]); the free residual norm is exactly what the forcing-term test checks ([[inexact-newton-forcing]]).
- **Anderson acceleration** on a linear fixed-point map is equivalent to GMRES (Walker-Ni 2011, from memory, unverified; [[anderson-acceleration]]); MPE/RRE vector extrapolation on a linear iteration are Krylov methods of the same type (from memory; [[vector-extrapolation]]).

## Recognition

- Large nonsymmetric (or non-normal, or complex) $Ax=b$ with fast $Ax$: GMRES, almost always with a preconditioner.
- Residual norm that must be tracked exactly or used as a stopping/forcing test: GMRES gives it for free.
- Hermitian positive definite: use CG instead (short recurrence, $O(1)$ vectors); symmetric indefinite: MINRES.
- Eigenvalue plots clustered away from 0 and a near-normal matrix: expect fast GMRES. A spectrum surrounding the origin (e.g. a rotation or shift) or a very non-normal $A$: expect stagnation, and the spectrum alone does not predict the rate (the $\kappa(V)$ factor is only an upper bound; very non-normal convergence is subtle, Jia reading in course-pages.txt#lec20).
- "Exact answer in at most $n$ steps because $b$ lives in a small invariant subspace": breakdown at $n$.

## Applications

- GMRES as Arnoldi plus a small least-squares problem; GMRES($k$) restarts and stagnation; fix by preconditioning (sources/18.335/course-pages.txt#lec20, TB 35).
- **[exam] Fall 2011 midterm P2** (sources/18.335/exam11.pdf#p1; official solution sources/18.335/exam11sol.pdf#p1): restarting from $x_0$ (above).
- **[exam] Fall 2013 midterm P1(a)-(b)** (sources/18.335/exam13.pdf#p1; official solution sources/18.335/exam13sol.pdf#p1): breakdown means the exact solution is in $\mathcal K_n$; a $b$ that breaks down exactly at step $n$.
- **[exam] Fall 2013 midterm P3** (sources/18.335/exam13.pdf#p1, solution exam13sol.pdf#p2): rank-1 updating of a QR factorisation by Givens rotations, "very similar" to the Hessenberg least-squares step ([[qr-least-squares]]).
- **[pset] 2019 pset4 P1, "Almost GMRES"** (sources/18.335/pset4.pdf#p1; official solution sources/18.335/pset4sol.pdf#p1): the FOM system $H_ny=\beta e_1$.
- **[exam, GitHub branch] spring 2023 midterm P2** (Givens QR update of $\tilde H_n$, the $O(n)$ residual update; branch spring23, midterm/midterm2023.pdf and midterm2023soln.pdf, not local).
- Solver rules of thumb: LAPACK for $m<10^4$; sparse direct for mesh matrices with $m<10^7$; otherwise the iterative choices above (sources/18.335/github-spring19/notes/solver-options.pdf#p1; course-pages.txt#lec23).
- Projection-method classification and the F25 convergence bounds: sources/18.335/github-fall2025/notes/Fall_18.335_Lecture16.pdf#p3-p4, Lecture17.pdf#p7-p8 [F25 only].
- Inner solver of Newton-Krylov / JFNK; GCR and truncated variants in the extrapolation literature (see [[newton-krylov-jfnk]], [[anderson-acceleration]], [[vector-extrapolation]]).
- Worked stagnation example (taught directly): the cyclic shift. Let $A$ be the $m\times m$ cyclic shift, $Ae_j=e_{j+1}$ ($e_{m+1}=e_1$), and $b=e_1$. Then $\mathcal K_n=\mathrm{span}\{e_1,\dots,e_n\}$, and for $x\in\mathcal K_n$, $n<m$, $Ax\in\mathrm{span}\{e_2,\dots,e_{n+1}\}\perp e_1$, so $\|b-Ax\|^2=1+\|Ax\|^2\ge1$: $x_n=0$ and $\|r_n\|=\|b\|$ for every $n<m$, then exact at $n=m$. Eigenvalues are the $m$-th roots of unity, on a circle around 0, where every $p$ with $p(0)=1$ has $\max|p|\ge1$ for $n<m$. This is also a normal matrix, so the failure is in the spectrum alone.

## Facets

- statement
- derivation
- recognition
- applications
- hessenberg-least-squares
- givens-update
- residual-norm-for-free
- fom-galerkin-variant
- restart-from-residual-krylov-space
- gmres-k-restart-stagnation
- breakdown-is-good
- not-shift-invariant
- near-normal-favourable
- bicgstab-qmr (vocab)
- solver-selection-rules
- cyclic-shift-stagnation

## Miss notes

<!-- lg.py and Claude append short notes here about what went wrong in reviews. -->
