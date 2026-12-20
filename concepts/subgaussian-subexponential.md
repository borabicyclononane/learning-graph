---
id: subgaussian-subexponential
title: Sub-Gaussian and sub-exponential tails: the psi2/psi1 calculus and Bernstein
areas: [6.7720, probability, 18.S995]
prereqs: [chernoff-mgf-method]
confusable: [chernoff-mgf-method]
shares_idea: [union-bound-epsilon-net, empirical-average-estimators, lipschitz-concentration-isoperimetry, ntk-linearization]
sources: [sources/6.7720/lec07.pdf#p1, sources/6.7720/lec07.pdf#p2, sources/6.7720/lec07.pdf#p3, sources/6.7720/lec07.pdf#p4, sources/6.7720/lec07.pdf#p5, sources/6.7720/lec07.pdf#p7, sources/6.7720/lec08.pdf#p1, sources/6.7720/lec08.pdf#p2, sources/6.7720/lec08.pdf#p3, sources/6.7720/lec08.pdf#p4, sources/6.7720/lec08.pdf#p5, sources/6.7720/pset2.pdf#p3, sources/6.7720/pset3.pdf#p1, sources/6.7720/pset4.pdf#p1, sources/6.7720/lec21.pdf#p1, sources/6.7720/lec21.pdf#p4, sources/6.7810/lec06-estimating-parameters.pdf#p5, https://alex-damian.github.io/18-s995#homework-0, https://alex-damian.github.io/18-s995/notes/lecture-03.pdf]
---

## Statement

The move: instead of redoing Chernoff for every new variable, **certify each summand's tail class once** (sub-Gaussian or sub-exponential, via whichever of five equivalent conditions is easiest) and then use the class's calculus: variance proxies add over independent sums; a max of $n$ variables costs $\sqrt{2\ln n}$ whatever the correlations; squaring takes $\psi_2$ to $\psi_1$; and $\psi_1$ sums obey Bernstein's two-regime tail.

**Sub-Gaussian (lec07 Prop 1.1).** Equivalent up to universal constants: (1) $\Pr[|X|\ge t]\le2e^{-t^2/K_1^2}$; (2) $(\mathbb E|X|^p)^{1/p}\le K_2\sqrt p$; (3) $\mathbb E e^{s^2X^2}\le e^{K_3^2s^2}$ for $|s|\le1/K_3$; (4) $\mathbb E e^{X^2/K_4^2}\le2$; (5) $\mathbb E e^{s(X-\mathbb EX)}\le e^{K_5^2s^2/2}$ for **all** $s\in\mathbb R$. Norms: $\|X\|_{\psi_2}=\inf\{K:\mathbb Ee^{X^2/K^2}\le2\}$ (Def 1) and the variance proxy $\|X\|_{VP}^2=\inf\{K^2:\mathbb Ee^{s(X-\mathbb EX)}\le e^{K^2s^2/2}\ \forall s\}$ (Def 2, with the /2 convention; see errata). $\|X\|_{\psi_2}\asymp\|X\|_{VP}$ and $\mathrm{Var}X\le\|X\|_{VP}^2$ (Lemma 1.2).

**Sub-exponential (lec08 Prop 2.1).** Same list with $t$ for $t^2$ and $p$ for $\sqrt p$: (1) $\Pr[|X|\ge t]\le2e^{-t/K_1}$; (2) $(\mathbb E|X|^p)^{1/p}\le K_2p$; (4) $\mathbb Ee^{|X|/K_4}\le2$, giving $\|X\|_{\psi_1}$; and (5) $\mathbb Ee^{s(X-\mathbb EX)}\le e^{K_5^2s^2}$ **only for $|s|\le1/K_5$**. The restriction is forced: the Laplace law has $\mathbb Ee^{sX}=1/(1-(s/\lambda)^2)$, which has poles at $s=\pm\lambda$ (lec08 p1). Squaring connects the classes: $\|X\|_{\psi_2}^2=\|X^2\|_{\psi_1}$ (Lemma 2.2).

The two workhorse bounds, for independent $X_i$ and $Y=\sum_iv_iX_i$:
- **Generalized Hoeffding (lec07 Thm 2.1):** $\|Y\|_{VP}^2\le\sum_iv_i^2\|X_i\|_{VP}^2$ and $\Pr[|Y-\mathbb EY|\ge t]\le2\exp\big(-\frac{t^2}{2\sum_iv_i^2\|X_i\|_{VP}^2}\big)$.
- **Bernstein (lec08 Thm 3.1):** with $\hat\sigma^2=\sum_iv_i^2\|X_i\|_{\psi_1}^2$ and $K=\max_i|v_i|\|X_i\|_{\psi_1}$,
$$\boxed{\Pr[Y-\mathbb EY\ge t]\le\exp\Big(-c\min\Big\{\frac{t^2}{\hat\sigma^2},\ \frac tK\Big\}\Big)}$$
and the **maximal inequality (lec07 Thm 2.3):** for mean-zero $X_i$ with $\|X_i\|_{VP}^2\le\hat\sigma^2$, *arbitrarily correlated*, $\mathbb E\max_iX_i\le\hat\sigma\sqrt{2\ln n}$ and $\Pr[\max_iX_i>t]\le ne^{-t^2/2\hat\sigma^2}$.

Read it as: sub-Gaussian means "MGF bounded by a Gaussian's everywhere", sub-exponential means "only near $s=0$". Small deviations see the quadratic part of the MGF (Gaussian regime $t^2/\hat\sigma^2$); large deviations hit the edge $s=1/K$ of the allowed window and are dominated by one big summand (exponential regime $t/K$; lec08 p3 discussion).

## Why it works

**Generalized Hoeffding.** Condition (5) for each $v_iX_i$ reads $\mathbb Ee^{s(v_iX_i-\mathbb E v_iX_i)}\le e^{v_i^2\|X_i\|_{VP}^2s^2/2}$; multiply over $i$, push the product inside by independence, then Chernoff (Markov plus optimize, $s=t/\sum v_i^2\|X_i\|^2_{VP}$) (lec07 p2). This is [[chernoff-mgf-method]] with step 3 pre-packaged.

**Maximal inequality (lec07 p3-4).** Tail: union bound, $\Pr[\max X_i>t]\le\sum_i\Pr[X_i>t]\le ne^{-t^2/2\hat\sigma^2}$. Expectation, the log-sum-exp trick: for $t>0$,
$$\mathbb E\max_iX_i=\tfrac1t\mathbb E\ln e^{t\max_iX_i}\le\tfrac1t\ln\mathbb E\max_ie^{tX_i}\le\tfrac1t\ln\sum_i\mathbb Ee^{tX_i}\le\frac{\ln n}t+\frac{\hat\sigma^2t}{2},$$
(Jensen, max of nonnegatives $\le$ sum, sub-Gaussianity), then balance at $t=\sqrt{2\ln n}/\hat\sigma$. No independence was used anywhere: the bound is sharp for independent variables and wasteful for equal ones (Remark 2; generic chaining refines it, vocab only). For $\max|X_i|$ apply it to the $2n$ variables $\pm X_i$: $\hat\sigma\sqrt{2\ln(2n)}$.

**Bernstein (lec08 p3).** By (5), for $|s|\le\frac1{CK}$: $\mathbb Ee^{s(Y-\mathbb EY)}=\prod_i\mathbb Ee^{sv_i(X_i-\mathbb EX_i)}\le e^{C^2\hat\sigma^2s^2}$ (each factor's window $|sv_i|\le1/(C\|X_i\|_{\psi_1})$ is implied). Markov: $\Pr[Y-\mathbb EY\ge t]\le\exp(-st+C^2\hat\sigma^2s^2)$, minimized over $s\in[0,\frac1{CK}]$:
- if the free optimum $s_0=\frac t{2C^2\hat\sigma^2}$ is allowed, the exponent is $-\frac{t^2}{4C^2\hat\sigma^2}$ (Gaussian regime);
- otherwise take $s=\frac1{CK}$; since $s_0>\frac1{CK}$ means $\frac{C^2\hat\sigma^2}{C^2K^2}<\frac{t}{2CK}$, the exponent is $\le-\frac t{CK}+\frac{t}{2CK}=-\frac t{2CK}$ (exponential regime).

**Lemma 1.2 ($\mathrm{Var}\le\|X\|^2_{VP}$, and $\lesssim\|X\|_{\psi_2}^2$, App. A p7).** For the $\psi_2$ version: layer cake plus Markov on $e^{X^2/K^2}$, $\mathbb EX^2=\int_0^\infty\Pr[X^2\ge s]ds\le\int_0^\infty2e^{-s/K^2}ds=2K^2$, and $\mathrm{Var}X\le\mathbb EX^2$. For the VP version (taught directly): expand both sides of (5) to second order at $s=0$, $1+\frac{s^2}2\mathrm{Var}X+o(s^2)\le1+\frac{K^2s^2}{2}+o(s^2)$.

**The five equivalences** are omitted in lecture ("calculations"; optional depth: Vershynin, *High-Dimensional Probability*, Props 2.5.2 and 2.7.1). $\psi_2$-$\psi_1$ squaring (Lemma 2.2) is immediate from the definitions: $\mathbb Ee^{X^2/K^2}=\mathbb Ee^{|X^2|/K^2}$.

## Variants and scaling up

- **Examples (lec07 p2):** $N(0,\sigma^2)$ has VP exactly $\sigma^2$; Rademacher has VP $\le1$, $\|X\|_{\psi_2}\le1/\sqrt{\ln2}$; $[-a,a]$-bounded has VP $\le a^2$ (Hoeffding's lemma), $\|X\|_{\psi_2}\le a/\sqrt{\ln2}$.
- **Bounded Bernstein (lec08 Thm 3.2):** mean-zero $X_i\in[-K,K]$, $\sigma^2=\mathrm{Var}(S_n)$: $\Pr[S_n\ge t]\le\exp\big(-\frac{t^2/2}{\sigma^2+Kt/3}\big)$. Uses the true variance, not the range.
- **Sparse regime $\mathrm{Bin}(n,d/n)$ (lec08 p1, p3):** Hoeffding gives $\Pr[S_n-d\ge t]\le e^{-2t^2/n}$, a useless $O(\sqrt n)$ window; bounded Bernstein gives $2\exp(-\frac{t^2/2}{d+t/3})$, a $\Theta(\sqrt d)$ window. At $t=\alpha d$ it gives $e^{-C\alpha d}$, short of the true Poisson tail $e^{-\alpha d\log\alpha}$ (the exact-MGF route in [[chernoff-mgf-method]] recovers that).
- **Norms of random vectors.** Lemma 2.2 (lec07 p2-3): independent entries with VP $\hat\sigma^2/n$ give $\Pr[\|X-\mathbb EX\|_2\ge\alpha\hat\sigma]\le e^{-C\alpha^2n}$ for $\alpha>\alpha_*$ (condition (4) per entry, multiply, Markov; $\alpha_*$ is needed since $\|X\|_2$ concentrates around a nonzero value). **Thin shell (lec08 Prop 3.3):** mean-zero unit-variance entries with $\hat\sigma^2=\max_i\|X_i\|_{\psi_2}^2$ give $\big\|\|X\|_2-\sqrt n\big\|_{\psi_2}\le C\hat\sigma^2$: $X_i^2-1$ is sub-exponential with $\|X_i^2-1\|_{\psi_1}\le C\|X_i\|^2_{\psi_2}$ (Claim 3.4), Bernstein bounds $|\frac1n\|X\|^2-1|$, and for $x\ge0$, $|x-1|\ge s\Rightarrow|x^2-1|\ge\max\{s,s^2\}$, so $\min\{\max(s,s^2)^2,\max(s,s^2)\}=s^2$ in both regimes. Fluctuations of $\|X\|_2$ are $O(1)$, independent of $n$.
- **Martingale increments** may be conditionally sub-Gaussian or sub-exponential (lec09 Remark 3; [[martingale-concentration]]).
- **Lipschitz functions, not just linear ones:** Gaussian concentration gives VP $L^2$ for any Euclidean-$L$-Lipschitz $f$ (lec21 Thm 1.1), and Dobrushin's condition gives VP $L^2n/(2\delta)$ for Hamming-Lipschitz $f$ (lec21 Thm 2.1) ([[lipschitz-concentration-isoperimetry]]).

## Recognition

- A sum or linear combination of independent pieces that are not bounded but have Gaussian-like (squares of Gaussians: exponential-like) tails.
- Squares, products of two sub-Gaussians, chi-square, norms squared: sub-exponential, so expect two regimes.
- "Expected max of $n$ (possibly dependent) Gaussian-like variables": $\hat\sigma\sqrt{2\ln n}$, no independence needed.
- Bounded summands with small variance (sparse Bernoullis): bounded Bernstein, not Hoeffding.
- Which bound when: bounded and variance $\approx$ range$^2$: Hoeffding; bounded with small variance: bounded Bernstein; Gaussian-like tails: generalized Hoeffding; squares or exponential tails: Bernstein; exact MGF available: optimize it directly.

## Applications

- **Generalized Hoeffding and the examples** (lec07 Thm 2.1, Examples 1-3; sources/6.7720/lec07.pdf#p2).
- **Maximal inequality** and its log-sum-exp proof (lec07 Thm 2.3; sources/6.7720/lec07.pdf#p3, #p4).
- **SK ground state (lec07 Thm 3.1):** $J\sim\mathrm{GOE}(n)$ ($J=(G+G^\top)/\sqrt{2n}$, off-diagonal entries $N(0,\frac1n)$), $H(\varphi)=\frac12\varphi^\top J\varphi=\varphi^\top G\varphi/\sqrt{2n}\sim N(0,n/2)$ for each $\varphi\in\{\pm1\}^n$, so $\mathbb E\max_\varphi H\le\sqrt{n/2}\sqrt{2n\ln2}=n\sqrt{\ln2}$ and $\Pr[\max H\ge\gamma n]\le2^ne^{-\gamma^2n}$ (sources/6.7720/lec07.pdf#p5). Matching $\Omega(n)$ lower bound by a greedy algorithm: fix half the spins to $+1$, choose the rest greedily [pset] (pset4 Ex1; sources/6.7720/pset4.pdf#p1; no official solution).
- **Bernstein, bounded Bernstein, and the sparse-binomial comparison** (sources/6.7720/lec08.pdf#p1, #p2, #p3).
- **Thin shell** (lec08 Prop 3.3; sources/6.7720/lec08.pdf#p4, #p5).
- **Johnson-Lindenstrauss** [pset]: $X\in\mathbb R^{d\times n}$ i.i.d. $N(0,1)$, $F(v)=Xv/\sqrt d$. Since $Xv/\|v\|_2\sim N(0,I_d)$, the given chi-square bound yields $\Pr[|\|F(v)\|^2/\|v\|^2-1|\ge t]\le2e^{-Ct^2d}$ for $t\in[0,1]$; by linearity $F(u)-F(v)=F(u-v)$, so a union bound over $\le N^2$ pairs needs only $d\ge C\log(N/\delta)/\epsilon^2$ (pset2 Ex4; sources/6.7720/pset2.pdf#p3; no official solution). The union step is [[union-bound-epsilon-net]].
- **The hypothesis matters** [pset]: a sparse signed Wigner matrix ($M_{ij}=\pm1$ w.p. $\frac d{2n}$ each) has entries of variance $d/n$ but no $O(1/n)$ variance proxy, and a star of size $\ell\asymp\ln n/\ln\ln n$ forces $\|M\|_{op}\ge\Omega(\sqrt{\ln n/\ln\ln n})$ (pset3 Ex1(a); sources/6.7720/pset3.pdf#p1; no official solution), unlike the $O(1)$ bound for sub-Gaussian entries.
- **Empirical NTK at initialization (18.S995 lecture 3, Thm 2 proof):** each kernel entry is an average of $m$ i.i.d. neuron terms with sub-exponential tails, so it deviates from $K^\infty$ by $\tilde O(m^{-1/2})$; a union over $n^2$ input pairs, then $\|\cdot\|_{op}\le\|\cdot\|_F\le n\max_{ik}|\cdot|$, gives $\tilde O(n/\sqrt m)$, so $m=\tilde\Omega(n^2/\lambda^2)$ keeps $\lambda_{\min}(K(0))\ge3\lambda/4$ (https://alex-damian.github.io/18-s995/notes/lecture-03.pdf#p6, #p7; read via web summary). See [[ntk-linearization]].
- **18.S995 HW0 Probability parts 1-2** [assignment]: $N(0,\sigma^2)$ is $\sigma$-sub-Gaussian ($\mathbb Ee^{\lambda X}\le e^{\lambda^2\sigma^2/2}$), and independent sums are $\sqrt{\sum\sigma_i^2}$-sub-Gaussian (https://alex-damian.github.io/18-s995#homework-0; read via web summary; no official solution).
- **6.7810 plug-in sample sizes** use Bernstein's inequality (Thm 6.3; sources/6.7810/lec06-estimating-parameters.pdf#p5; also the bernstein facet of [[empirical-average-estimators]]).
- **High-temperature Curie-Weiss** ($\beta<1$): the magnetization $\langle\sigma,\mathbf1\rangle$ is $O(\sqrt n)$-sub-Gaussian, like for the uniform law on $\{\pm1\}^n$ (sources/6.7720/lec21.pdf#p1).

Note (errata): lec07 Def 2 and Prop 1.1(5) print $e^{K^2s^2}$, but Example 1 (Gaussian VP $=\sigma^2$), Lemma 1.2, the Thm 2.1 tail $2e^{-t^2/(2\sum v_i^2\|X_i\|^2_{VP})}$, the $\hat\sigma^2t/2$ in the Thm 2.3 proof and 18.S995 HW0 all need $e^{K^2s^2/2}$; this file uses /2 (lec08 Prop 2.1(5) has the same issue, constants only). lec07 App. A proof of Lemma 1.2 says "WLOG $\mathbb EX=0$", which is not without loss for $\|\cdot\|_{\psi_2}$ (not shift-invariant) and is not needed: $\mathrm{Var}X\le\mathbb EX^2\le2K^2$ directly. The lec08 Bernstein proof switches between $c$ and $C$ (constants only).

## Facets

- statement
- derivation
- recognition
- applications
- five-equivalent-conditions
- psi2-norm-vs-variance-proxy
- variance-proxy-bounds-variance
- gaussian-rademacher-bounded-examples
- variance-proxies-add
- maximal-inequality-sqrt-2-log-n
- log-sum-exp-jensen-trick
- max-bound-ignores-correlation
- mgf-poles-heavy-tails
- square-of-subgaussian-is-subexponential
- bernstein-two-regimes
- bounded-bernstein-sigma2-plus-Kt-over-3
- sqrt-of-subexp-is-subgaussian
- thin-shell
- sparse-binomial-regime
- which-tail-bound-when

## Miss notes

<!-- lg.py and Claude append short notes here about what went wrong in reviews. -->
