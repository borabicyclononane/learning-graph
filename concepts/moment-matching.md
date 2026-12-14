---
id: moment-matching
title: Moment matching: MLE in exponential families
areas: [6.7810]
prereqs: [exponential-family, score-function-identities, kl-decomposition]
confusable: [empirical-average-estimators, partition-function-free-surrogates]
shares_idea: [empirical-average-estimators, lagrangian-derivation, em-minorize-maximize, inference-tasks-marginals-map, tree-reparameterization, junction-tree-algorithm]
sources: [sources/6.7810/lec07-maximum-likelihood.pdf#p2, sources/6.7810/lec07-maximum-likelihood.pdf#p4, sources/6.7810/lec07-maximum-likelihood.pdf#p5, sources/6.7810/lec07-maximum-likelihood.pdf#p6, sources/6.7810/lec08-mle-properties.pdf#p4, sources/6.7810/lec08-mle-properties.pdf#p5, sources/6.7810/rec03.pdf#p5, sources/6.7810/rec03.pdf#p8, sources/6.7810/rec04.pdf#p2, sources/6.7810/quiz1-2025-sols.pdf#p4]
---

## Statement

The move: to fit an exponential family $p(x;\theta)\propto\exp(\theta^\top f(x))$ by ML (or in an EM M-step), skip the likelihood algebra. List the sufficient statistics $f_s$, compute their empirical means, and set the model means equal to them. Then solve for $\theta$, or for whatever natural parameters you need, through the map $\theta\mapsto\mathbb E_\theta[f]$. Statistics that are not in the family are not matched. The model fills them in according to its own structure (its CIs), which is the max-entropy choice.

Core statement (lec07 (12)–(15)). For a regular minimal family,
$$\ell(\theta;\mathcal D)=\theta^\top\mathbb E_{\hat p}[f]-\log Z(\theta),\qquad\nabla_\theta\ell=\mathbb E_{\hat p}[f]-\mathbb E_\theta[f].$$
$\ell$ is concave, so a stationary point is the MLE:
$$\boxed{\mathbb E_{\hat\theta}[f_s]=\mathbb E_{\hat p}[f_s]=\frac1K\sum_k f_s(x^k),\qquad s=1,\dots,S.}$$

Read it as: ML in an exponential family is plug-in estimation of the mean parameters $\mu=\mathbb E[f]$ (an empirical average), followed by inverting the mean map. The fitted model agrees with the data on exactly the features it contains and on nothing else.

## Why it works

- $\nabla\log Z=\mathbb E_\theta[f]$ and $\nabla^2\log Z=\mathrm{Cov}_\theta(f)\succeq0$ ([[score-function-identities]]). So $\ell$ is concave, and strictly concave if the family is minimal. A zero of the gradient is the global maximizer and is unique.
- KL view ([[kl-decomposition]]): the MLE minimizes $D(\hat p\|p_\theta)$. Within an exponential family the best match is the one whose $f$-moments agree with $\hat p$'s.
- Max-entropy dual: among all $q$ with $\mathbb E_q[f]=\hat\mu$, $H(q)=\log Z(\hat\theta)-\hat\theta^\top\hat\mu-D(q\|p_{\hat\theta})$, so $p_{\hat\theta}$ has the largest entropy. Equivalently, the Lagrangian of $\max H(q)$ subject to the moment constraints has stationary point $q\propto e^{\theta^\top f}$, with the multipliers as natural parameters ([[lagrangian-derivation]]). This is why unmatched moments take the "least committed" values the model's CIs dictate.
- **Existence.** A finite $\hat\theta$ exists iff $\hat\mu$ lies in the interior of the set of achievable mean parameters (the marginal polytope). On the boundary (e.g. some empirical count is 0) the likelihood increases as $\theta\to\infty$.
- **Computation (lec08 §8.2).** If the mean map cannot be inverted in closed form, run gradient ascent $\theta^{t+1}=\theta^t+\alpha^t(\mathbb E_{\hat p}[f]-\mathbb E_{\theta^t}[f])$ with $\alpha^t\to0$ and $\sum\alpha^t=\infty$, projected onto $\Theta$ if needed. Every step needs the model moments, i.e. node and edge **marginals**. So ML learning is as hard as inference: easy on trees or low treewidth ([[junction-tree-algorithm]]), hard in general.

## Variants and scaling up

- **Fully parametrized families:** the statistics are all indicators, so matching reproduces $\hat p$ exactly (categorical; DAG CPDs = counts).
- **Tied or symmetric parameters:** the sufficient statistic is the pooled one (e.g. $x_1+x_2$). Match that.
- **Gaussian:** statistics $(x,xx^\top)$, so $\hat\mu=\bar x$ and $\hat\Lambda=\frac1N\sum(x_n-\hat\mu)(x_n-\hat\mu)^\top$.
- **Structured Gaussian:** only the moments of the edges and nodes present are matched. Missing entries come from the model's conditional independences, so $\hat\Lambda\ne S$ in general.
- **EM M-step:** with exponential-family complete data, the M-step is moment matching to *expected* statistics under the posterior ([[em-minorize-maximize]]).
- **Realizability:** matching node and edge moments requires them to be jointly realizable. Pairwise-consistent values need not be realizable on a cycle (local consistency vs the marginal polytope, [[tree-reparameterization]]).
- **Avoiding $Z$:** when the marginals are intractable, change the estimator: nodewise conditional likelihood, interaction screening, or score matching ([[partition-function-free-surrogates]]).

## Recognition

- "Write the stationarity / zero-gradient conditions of the ML problem" for a model written as $\exp(\sum\theta_sf_s)$: moment matching.
- The model has fewer features than a saturated model: the fit agrees with the data on those features only, so ask what the model's CIs say about the rest.
- "What does one gradient step cost?" → the cost of computing marginals over cliques holding the statistics (junction tree, $M^{\text{largest clique}}$).
- A symmetric or tied model: match the pooled statistic.
- "Show the MLE is unique" → strict concavity from minimality. "Show it exists" → empirical moments in the interior.

## Applications

- **Bernoulli logit:** $\hat p(1)=\frac{e^\theta}{1+e^\theta}$, so $\hat\theta=\ln\frac{\hat p(1)}{1-\hat p(1)}$ (sources/6.7810/lec07-maximum-likelihood.pdf#p2).
- **Ising model (17)–(18):** $\mathbb E_{\theta^\star}[x_i]=\mathbb E_{\hat p}[x_i]$ for $i\in V$ and $\mathbb E_{\theta^\star}[x_ix_j]=\mathbb E_{\hat p}[x_ix_j]$ for $(i,j)\in E$. Non-edges are unconstrained (sources/6.7810/lec07-maximum-likelihood.pdf#p5, sources/6.7810/lec07-maximum-likelihood.pdf#p6).
- **Gradient ascent needs marginals; learning is as hard as inference** (sources/6.7810/lec08-mle-properties.pdf#p4, sources/6.7810/lec08-mle-properties.pdf#p5).
- **rec04 Ex 2.1, 4-cycle Ising:** gradient $\mathbb E_{\hat p}[X_iX_j]-\mathbb E_\theta[X_iX_j]$, $O(2^n)$ per step, converges to $\hat\theta_{ij}\approx0.25$ (sources/6.7810/rec04.pdf#p1, sources/6.7810/rec04.pdf#p2).
- **rec03 Ex 3.1(a), Gaussian MLE = plug-in of $(x,xx^\top)$:** the derivation w.r.t. $J=\Lambda^{-1}$ uses $\partial_A\ln\det A=A^{-T}$ and agrees (sources/6.7810/rec03.pdf#p5, sources/6.7810/rec03.pdf#p6).
- **rec03 Ex 3.2, chain $x_1\to x_2\to x_3$:** match $S_{11},S_{22},S_{33},S_{12},S_{23}$. This gives $\hat a=S_{12}/S_{11}$, $\hat\sigma_2^2=S_{22}-S_{12}^2/S_{11}$, $\hat b=S_{23}/S_{22}$, and so on. The unmatched entry is $\hat\Lambda_{13}=\mathbb E[\mathbb E[x_1|x_2]\mathbb E[x_3|x_2]]=S_{12}S_{23}/S_{22}=0.3\ne S_{13}=0.1$ (sources/6.7810/rec03.pdf#p7, sources/6.7810/rec03.pdf#p8).
- **Midterm P2(b)–(d):** ML is defined by $\mathbb E_\theta[X_j]=\hat\mu_j$ and $\mathbb E_\theta[X_jX_k]=\hat\mu_{jk}$. Realizable means satisfy $\mu_{jk}\ge0$, $\mu_j\ge\mu_{jk}$ and $1+\mu_{jk}-\mu_j-\mu_k\ge0$. In the interior, a finite $\theta$ exists via the max-entropy Lagrangian (sources/6.7810/quiz1-2025-sols.pdf#p4).
- **Midterm P2(f)–(g):** on a tree, edge moments glue into $\tilde q=\prod q_i\prod q_{ij}/(q_iq_j)$, so they are realizable. On a 3-cycle, $\mu_i=0.5$ and $\mu_{ij}=0$ are locally consistent but not realizable ($X_1\ne X_2\ne X_3\ne X_1$) (sources/6.7810/quiz1-2025-sols.pdf#p5).
- **Midterm P3(c):** EM for a latent Ising model. The M-step matches $\mathbb E_\theta[Z_iZ_j]$ to the E-step averages $\hat s_{ij}$ (sources/6.7810/quiz1-2025-sols.pdf#p8, sources/6.7810/quiz1-2025-sols.pdf#p9).
- **Practice P2(a):** $3\times3$ grid with statistics $\phi_1=\sum_j\mathbb I[x_j=1]$ and $\phi_2=\sum_E\mathbb I[x_j=x_k]$. Conditions $\hat\mu_j=\mathbb E_{\hat\theta}[\phi_j]$. Gradient via junction tree, cost $M^4$ (sources/6.7810/quiz1-2025-practice-sols.pdf#p6, sources/6.7810/quiz1-2025-practice-sols.pdf#p7).
- **Practice P3(a)(i), shared-bias coins:** $p_\theta\propto e^{\tau(x_1+x_2)}$, so match $\mathbb E[x_1+x_2]=2\theta=1.08$, giving $\hat\theta=0.54$ (sources/6.7810/quiz1-2025-practice-sols.pdf#p9). Note (errata): the solution writes the empirical sum as $(440+440+90+100)/1000$. The $(0,1)$ count is 110, and $(2\cdot440+90+110)/1000=1.08$ is the correct arithmetic.
- **Practice P3(a)(ii):** statistics $x_1+x_2$ and $x_1x_2$. Match $p^*(1,1)=0.44$ and $2p^*(1,1)+p^*(0,1)+p^*(1,0)=1.08$, with symmetry, giving $p^*=(0.44,0.1,0.1,0.36)$ for $(1,1),(1,0),(0,1),(0,0)$ (sources/6.7810/quiz1-2025-practice-sols.pdf#p9, sources/6.7810/quiz1-2025-practice-sols.pdf#p10, sources/6.7810/quiz1-2025-practice-sols.pdf#p11). Note (errata): the last line of Solution 2 says "$p_{\alpha^*,\beta^*}(1,1)=0.36$". It should be $p(0,0)=0.36$.
- **Practice P3(b)(ii), path model:** statistics $f_j=\mathbb 1(x_j=x_{j+1})$. $\mathbb E_{p_\gamma}[f_j]=\gamma_j$ (from P3(b)(i) by elimination), so $\hat\gamma_j=1+2\hat\mu_{j,j+1}-\hat\nu_j-\hat\nu_{j+1}$ (sources/6.7810/quiz1-2025-practice-sols.pdf#p13).

## Facets

- statement
- derivation
- recognition
- applications
- loglik-linear-minus-log-partition
- gradient-data-minus-model-moments
- concavity-and-uniqueness
- ising-moment-conditions
- gaussian-mle-sample-covariance
- unmatched-moments-filled-by-model
- max-entropy-dual
- existence-interior-of-mean-parameters
- gradient-ascent-needs-marginals
- learning-as-hard-as-inference
- tied-parameters-pooled-statistic
- em-m-step-expected-statistics

## Miss notes

<!-- lg.py and Claude append short notes here about what went wrong in reviews. -->
