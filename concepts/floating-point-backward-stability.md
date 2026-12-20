---
id: floating-point-backward-stability
title: Floating-point error analysis and backward stability
areas: [18.335]
prereqs: [conditioning-condition-number]
confusable: []
shares_idea: [qr-least-squares, inexact-newton-forcing, finite-difference-operators]
sources: [sources/18.335/lec2.pdf#p2-p9, sources/18.335/lec2_supp.pdf#p1, sources/18.335/lec3-1.pdf#p1-p2, sources/18.335/lec3-2.pdf#p1-p2, sources/18.335/course-pages.txt#lec2, sources/18.335/course-pages.txt#lec3, sources/18.335/pset1.pdf#p1-p2, sources/18.335/pset1sol.pdf#p1-p2, sources/18.335/pset2sol.pdf#p1-p2, sources/18.335/exam19sol.pdf#p1-p2, sources/18.335/exam08sol.pdf#p1-p2, sources/18.335/exam10sol.pdf#p1, sources/18.335/exam11sol.pdf#p2-p3, sources/18.335/exam12sol.pdf#p1-p3, sources/18.335/exam15sol.pdf#p1, sources/18.335/exam09.pdf#p2, sources/18.335/lec6.pdf#p34, sources/18.335/github-spring19/psets/pset1sol.ipynb, sources/18.335/github-fall2025/notes/Fall_18.335_Lecture2.pdf#p1-p10, sources/18.335/github-fall2025/notes/Fall_18.335_Lecture3.pdf#p1-p2, sources/18.335/github-fall2025/notes/Fall_18.335_Lecture7.pdf#p1-p2, sources/18.303/difference.pdf#p1, sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh1.ipynb#cell11, sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh2.ipynb#cell6, sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh2.ipynb#cell10]
---

## Statement

The move: model every floating-point operation as "exact, then perturbed by a relative error of at most $\epsilon_{machine}$". Then push the accumulated $(1+\epsilon)$ factors back onto the *inputs*: show the computed answer is the exact answer for slightly perturbed data. Accuracy then follows from the problem's conditioning. Where the analysis fails (cancellation, overflow), rewrite the formula.

Model (lec2 p3, p8; TB 13): $x\circledast y=(x*y)(1+\epsilon)$ with $|\epsilon|\le\epsilon_{machine}=\tfrac12\beta^{1-p}$, which is $2^{-53}\approx1.1\times10^{-16}$ in double precision.

Definitions (course-pages L3; TB 14), for an algorithm $\tilde f$ for the problem $f$:
- *stable*: $\frac{\|\tilde f(x)-f(\tilde x)\|}{\|f(\tilde x)\|}=O(\epsilon)$ for some $\tilde x$ with $\frac{\|\tilde x-x\|}{\|x\|}=O(\epsilon)$ ("almost the right answer for almost the right input");
- *backward stable*: $\tilde f(x)=f(\tilde x)$ for some such $\tilde x$ ("exactly the right answer for almost the right input");
- the constants in $O(\epsilon)$ must be uniform in x (they may depend on the dimension n).

Payoff:
$$\boxed{\text{backward stable}\ \Longrightarrow\ \frac{\|\tilde f(x)-f(x)\|}{\|f(x)\|}=O\big(\kappa(x)\,\epsilon_{machine}\big)}$$

Read it as: backward stability puts all the blame on the data. The only remaining question is how sensitive the problem is ([[conditioning-condition-number]]).

## Why it works

**Recursive summation lemma** (lec3-1 p1-p2). Let $\tilde s_k=\tilde s_{k-1}\oplus x_k$. By induction, $\tilde f(x)=\sum_ix_i\prod_{k=i}^n(1+\epsilon_k)$ with $\epsilon_1=0$ and $|\epsilon_k|\le\epsilon_{machine}$: each new addition multiplies all earlier terms by its own $(1+\epsilon_n)$. Multiplying out, $\prod_{k=i}^n(1+\epsilon_k)=1+\delta_i$ with $|\delta_i|\le n\epsilon_{machine}+O(\epsilon^2)$. Hence
$$|\tilde f(x)-f(x)|\le n\,\epsilon_{machine}\sum|x_i|+O(\epsilon^2),\qquad\frac{|\tilde f-f|}{|f|}\le nO(\epsilon)\Big[\frac{\sum|x_i|}{|\sum x_i|}\Big].$$
The bracket is the condition number of summation. The bound is $\|x\|O(\epsilon)$, not $|f(x)|O(\epsilon)$, so naive summation is not forward stable when terms cancel.

**Backward stability of summation** (lec3-2 p1-p2). Define $\tilde x_i=(\tilde s_{i-1}\oplus x_i)-\tilde s_{i-1}$, so that the exact sum of the $\tilde x_i$ equals the computed sum. Then $|\tilde x_i-x_i|$ is the rounding error of one addition, and summing gives $\|\tilde x-x\|_1\le(\|x\|_1+n\|\tilde x\|_1)\max|\epsilon_i|$, i.e. $\|\tilde x-x\|_1=\|x\|_1O(\epsilon)$. Whether one writes $\|x\|$ or $\|\tilde x\|$ on the right, and whether the inputs are real or floating, does not matter to first order.

**Payoff, step by step.** Backward stable: $\tilde f(x)=f(\tilde x)$ with relative input error $O(\epsilon)$. By the definition of $\kappa$, $\|f(\tilde x)-f(x)\|/\|f(x)\|\le\kappa(x)O(\epsilon)+o(\epsilon)$.

**F25's sharper bookkeeping** (F25 Lecture2 p9) **[F25 only]**: $\prod_{i=1}^n(1+\delta_i)^{\pm1}=1+\theta_n$ with $|\theta_n|\le\gamma_n=\frac{n\epsilon}{1-n\epsilon}$ for $n\epsilon<1$, which avoids the $O(\epsilon^2)$ remainder.

**Worked example** (cancellation, exam11 P4). For $x=10^{-8}$, $\cos x=1-5\times10^{-17}+\dots$ rounds to exactly 1 in double, so $1-\cos x$ computes as 0: 100% error. The function $1-\cos x$ is well conditioned near 0 ($\kappa\to2$), so the algorithm is to blame. The subtraction is exact, but it exposes the earlier rounding error of $\cos x$. The rewrite $1-\cos x=2\sin^2(x/2)$ has no subtraction and gives $5.0\times10^{-17}$ to full precision.

## Variants and scaling up

- **IEEE details** (lec2 p5-p8; lec2_supp p1): single and double layouts, $\pm\infty$, NaN, signed zero, denormals and gradual underflow; floating-point arithmetic is deterministic and not "random noise".
- **Error growth in practice**: treating the $\epsilon_k$ as random gives rms error $O(\sqrt n\,\epsilon\sum|x_i|)$; pairwise summation is $O(\log n)$ worst case and $O(\sqrt{\log n})$ on average (lec3-1 p2).
- **Unitary operations are backward stable**, products of them too; rank-1 updates $XA$ are not (pset2 P1b). Inner products are backward stable, outer products only stable (F25 Lecture3 p2).
- **Back substitution** is backward stable in any evaluation order: $(A+\Delta A)\hat x=b$ with $|\Delta A|\le\gamma_n|A|$ (F25 Lecture7 p1-p2, proof left as an exercise there) **[F25 only]**; see [[lu-cholesky-pivoting]] for what goes wrong in elimination.
- **Joint vs componentwise**: each output may be backward stable with its own $\tilde x$ without a single $\tilde x$ working for all (exam15 P1b).
- **Truncation vs roundoff**: a difference quotient's truncation error falls with $\Delta x$ while its roundoff error grows like $\epsilon/\Delta x$, so accuracy stalls at small $\Delta x$ (sources/18.303/difference.pdf#p1; [[finite-difference-operators]]). This is why finite-difference Jacobians use an increment $h=\|x\|\,dx$ with $dx\approx\sqrt{\epsilon}$ (sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh2.ipynb#cell10).
- **Complex-step derivative** $f'(x)\approx\Im f(x+ih)/h$ has no subtraction, so h can be tiny (sources/18.335/lec6.pdf#p34). Vocabulary only.
- **Reduced precision where it is harmless**: Newton iterations stagnate at the level of the function's roundoff, and a Jacobian error of order $\sqrt{\epsilon_F}$ (a finite-difference Jacobian, or a Jacobian stored and factored in single precision) leaves the iteration statistics almost unchanged; single-precision factorization halves the linear-algebra cost (sources/nonlinear-solvers/kelley-notebooks/SIAMFANLCh1.ipynb#cell11; SIAMFANLCh2.ipynb#cell6). See [[inexact-newton-forcing]].

## Recognition

- "Is this algorithm accurate?": split into conditioning (the problem) and backward stability (the method).
- A subtraction of nearly equal computed quantities, $\log$ near 1, $e^x-1$ near 0, $\sqrt{b^2-4ac}$ with $b^2\gg|ac|$: cancellation, so rewrite.
- Exponentials or squares of big numbers ($\sqrt{x^2+y^2}$, $\sum e^{x_i}$, $\Gamma(n)$): overflow, so scale out the largest term or work in logs.
- A proof that must hold for all inputs: the $O(\epsilon)$ constant must be uniform in x.
- Several outputs from one input: ask whether a single perturbed input explains all of them.

## Applications

- Naive summation: worst-case and random-walk bounds; pairwise summation (sources/18.335/lec3-1.pdf#p1-p2). Backward-stability proof in the $L^1$ norm (sources/18.335/lec3-2.pdf#p1-p2).
- [pset] Pairwise summation has error $\epsilon\log_2n\sum|x_i|$ (induction on $n=2^m$); a base case of size N keeps loop speed with error $[N+\log_2(n/N)]\epsilon\sum|x_i|$ (sources/18.335/pset1.pdf#p1-p2 P4; sources/18.335/pset1sol.pdf#p1-p2). Official solution. The solution notebook times it: base case 200 is about 10x faster than base case 1, and `@simd`/`@inbounds` close most of the remaining gap to Julia's built-in pairwise `sum` (sources/18.335/github-spring19/psets/pset1sol.ipynb#cell41-#cell47) **[S19 GitHub only]**.
- [pset F25] Blocked sums give $\gamma_{\lceil n/k\rceil+k-1}$ and pairwise gives $\gamma_{\lceil\log_2n\rceil}$ (sources/18.335/github-fall2025/psets/pset1.pdf#p2 P2a-b); the best block size is $k=\sqrt n$ (sources/18.335/github-fall2025/notes/Fall_18.335_Lecture2.pdf#p10) **[F25 only]**. No posted solution.
- [pset] Classify (TB 15.1): $x\oplus x$, $x\otimes x$, $x\ominus x$ backward stable; $x\oslash x$ stable but not backward stable; summing $1/k!$ left to right unstable, right to left forward stable; sign-change search for $\pi$ forward stable (sources/18.335/pset2.pdf#p1 P1a; sources/18.335/pset2sol.pdf#p1-p2). Official solution.
- [pset] A product of unitary matrices applied to A is backward stable, by induction; a rank-1 $XA$ is not (TB 16.1) (sources/18.335/pset2.pdf#p1 P1b; sources/18.335/pset2sol.pdf#p2). Official solution.
- [exam] Componentwise backward stability is not backward stability: for $A=(1,\pi)^T$ the computed $Ax$ has a rational ratio of components, so no single $\tilde x$ exists (sources/18.335/exam15.pdf#p1 P1b; sources/18.335/exam15sol.pdf#p1). Official solution.
- [exam] Backward stability of a two-argument $f(x,y)$: "each argument perturbed relative to itself" implies "the pair perturbed relative to the pair", not conversely (counterexample $bx^*+A$); sequential summation of $(x,y)$ satisfies both (sources/18.335/exam12.pdf#p1 P2; sources/18.335/exam12sol.pdf#p2-p3). Official solution.
- [exam] The residual of a backward-stable solve is $\|\tilde r\|=\kappa(A)\|b\|O(\epsilon)$, including the error of computing $b-A\tilde x$ (sources/18.335/exam08.pdf#p1 P2; sources/18.335/exam08sol.pdf#p1-p2). Official solution.
- [exam, no official solution] Backward stable in $(A,b)$ implies backward stable in A alone: absorb $\delta b$ and $\delta A\,\delta x$ into a rank-1 $\delta A'$ (sources/18.335/exam09.pdf#p2 P3).
- [exam] The SVD as a map to $(U,\Sigma,V)$ cannot be backward stable, but practical algorithms are stable; write out what that means for a triple of outputs (sources/18.335/exam10.pdf#p1 P1; sources/18.335/exam10sol.pdf#p1; [[svd-low-rank-approximation]]). Official solution.
- [pset] Cancellation-free quadratic root $2c/(-b-\sqrt{b^2-4ac})$, given as a hint in the Newton-like problem (sources/18.335/pset1.pdf#p1 P3a).
- [pset] Overflow-safe $L_4$ norm by factoring out $s=\max(|x|,|y|)$ (about 6 ulps worst over $10^6$ random inputs), and $\cot x-\cot(x+y)=[\cot(x+y)\cot x+1]\tan y$ (about 1 ulp) (sources/18.335/pset1.pdf#p1 P2; solutions sources/18.335/github-spring19/psets/pset1sol.ipynb#cell9-#cell28) **[S19 GitHub only]**; sources/18.335/pset1sol.pdf#p1 points to the notebook.
- [exam] $\sqrt{x^2+y^2}$ by scaling by $\max(|x|,|y|)$; roots of $x^2+2bx+1$ via their product $=1$; $1-\cos x=2\sin^2(x/2)$ (sources/18.335/exam11.pdf#p1 P4; sources/18.335/exam11sol.pdf#p2-p3). Official solution.
- [exam] Why log1p exists: forming $y=1\oplus x$ loses x for $|x|<\epsilon$, and $\ln y$ has $\kappa\to\infty$ as $y\to1$, while $\ln(1+x)$ as a function of x has $\kappa\to1$; a 4-term Taylor/Horner fallback for $|x|<10^{-3}$. Why gammaln exists: overflow of $\Gamma$ (beyond $x\approx172$), not conditioning (sources/18.335/exam12.pdf#p1 P1b-c; sources/18.335/exam12sol.pdf#p1-p2). Official solution.
- [exam] Log-sum-exp: $X+\mathrm{log1p}(\sum'e^{x_i-X})$ with $X=\max x_i$ (the sum omitting the max term) fixes overflow, underflow and the lost small term (sources/18.335/exam19.pdf#p1 P3; sources/18.335/exam19sol.pdf#p1-p2). Official solution. The softmax/ML case of the same rewrite.
- $\frac1{1-x}-1=\frac x{1-x}$, and $(e^x-1)/x$ via $\hat y=e^x$ then $(\hat y-1)/\log\hat y$ (sources/18.335/github-fall2025/notes/Fall_18.335_Lecture2.pdf#p7-p8) **[F25 only]**.
- [pset] The smallest positive integer not in F is $\beta^t+1$ ($2^{53}+1$ in double), since $\beta^t=\beta^{t-1}\cdot\beta$ is representable (TB 13.2) (sources/18.335/pset1.pdf#p1 P1; sources/18.335/pset1sol.pdf#p1; checked in sources/18.335/github-spring19/psets/pset1sol.ipynb#cell1-#cell3). Official solution.
- [pset F25] In base 2, $a\le b\Rightarrow a\le(a\oplus b)\oslash2\le b$; give a base-10 counterexample (sources/18.335/github-fall2025/psets/pset1.pdf#p1 P1b) **[F25 only]**. No posted solution.

Note (errata): sources/18.335/lec3-2.pdf#p1 writes "$\tilde s_i=\sum_{k=1}^i\tilde x_i$"; the summand should be $\tilde x_k$. The same page defines backward stability with $\|\tilde x-x\|=\|\tilde x\|O(\epsilon)$, which the note then shows is equivalent to $\|x\|O(\epsilon)$.

## Facets

- statement
- derivation
- recognition
- applications
- standard-model-fundamental-axiom
- eps-mach-half-ulp
- ieee-single-double-layout
- special-values-inf-nan-signed-zero
- gradual-underflow
- fp-myths-not-random
- summation-lemma-product-of-1-plus-eps
- gamma-n-lemma
- forward-vs-stable-vs-backward-stable
- O-eps-uniform-in-x
- stability-norm-independent
- accuracy-le-kappa-times-backward-error
- problem-vs-algorithm-blame
- pairwise-summation
- random-walk-sqrt-n
- catastrophic-cancellation-rewrite
- scale-against-overflow
- log-sum-exp-log1p
- unitary-products-backward-stable
- backsubstitution-backward-stable
- componentwise-vs-joint-backward-stability
- multi-argument-backward-stability
- residual-of-backward-stable-solve
- truncation-vs-roundoff-sqrt-eps-increment
- complex-step-derivative (vocab)

## Miss notes

<!-- lg.py and Claude append short notes here about what went wrong in reviews. -->
