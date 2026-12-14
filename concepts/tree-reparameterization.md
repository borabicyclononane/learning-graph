---
id: tree-reparameterization
title: Tree reparameterization and local consistency
areas: [6.7810]
prereqs: [leaf-peeling-induction, conditional-independence, entropy-kl-mi]
confusable: [clique-factorization-mrf]
shares_idea: [leaf-peeling-induction, chow-liu, junction-tree-algorithm, sum-product-trees]
sources: [sources/6.7810/lec16-bethe-sum-product.pdf#p1, sources/6.7810/lec16-bethe-sum-product.pdf#p2, sources/6.7810/lec16-bethe-sum-product.pdf#p7, sources/6.7810/lec15-variational-mean-field.pdf#p7, sources/6.7810/quiz1-2025.pdf#p3, sources/6.7810/quiz1-2025-sols.pdf#p4, sources/6.7810/quiz1-2025-sols.pdf#p5, sources/6.7810/lec09-structure-learning.pdf#p6]
---

## Statement

The move: on a tree, **reparameterize the distribution by its own node and edge marginals**. Anything you want about a tree-structured $q$ (its entropy, likelihood, KL, whether given marginals are achievable) then becomes a sum of local node/edge terms. Conversely, to build a joint with prescribed locally consistent marginals on a tree, write down the same product.

The core identity: if $q$ is Markov w.r.t. a tree $T = (V,E)$,
$$\boxed{\ q(x_1,\dots,x_N) = \Big\{\prod_{j=1}^Nq_j(x_j)\Big\}\Big\{\prod_{(j,k)\in E}\frac{q_{jk}(x_j,x_k)}{q_j(x_j)q_k(x_k)}\Big\}\ }\qquad(16.3)$$
and consequently
$$H(q) = \sum_{j=1}^NH(q_j) - \sum_{(j,k)\in E}I(q_{jk}),\qquad(16.2)$$
$H(q_j) = -\mathbb E_{q_j}[\log q_j(X_j)]$, $I(q_{jk}) = \sum_{x_j,x_k}q_{jk}\log\frac{q_{jk}(x_j,x_k)}{\sum_{x_k'}q_{jk}(x_j,x_k')\sum_{x_j'}q_{jk}(x_j',x_k)}$.

**Local consistency.** $\{q_j\},\{q_{jk}\}$ are locally consistent if nonnegative, normalized (16.5a) and $\sum_{x_k}q_{jk}(x_j,x_k) = q_j(x_j)$ on every edge (16.5b). True marginals are always locally consistent. Converse:
- **trees: yes** — plugging locally consistent $\{q_j,q_{jk}\}$ into (16.3) gives a valid joint with exactly those marginals;
- **graphs with cycles: no in general** — locally consistent but unrealizable collections ("pseudo-marginals") exist already on the 3-cycle.

Read it as: on a tree the joint is "independent nodes, corrected edge by edge by the dependence ratio", so entropy = node entropies minus the information shared along each edge; and edge-by-edge checks cannot see a contradiction that only exists around a cycle.

## Why it works

**Factorization by leaf induction** (quiz1-2025 P2(e); [[leaf-peeling-induction]]). $N=2$: $q_1q_2\frac{q_{12}}{q_1q_2} = q_{12}$. For $N$ nodes take a leaf, say $N$ with unique neighbour $N-1$:
$q(x_{1:N}) = q(x_{1:N-1})\,q(x_N\mid x_{1:N-1}) = q(x_{1:N-1})\,q(x_N\mid x_{N-1})$ (tree Markov property), and $q(x_N\mid x_{N-1}) = q_N(x_N)\frac{q_{N-1,N}}{q_{N-1}q_N}$. Apply the hypothesis to the $(N-1)$-node tree (same marginals).

**Entropy**: take $-\mathbb E_q\log$ of (16.3). Node factors give $\sum_jH(q_j)$; each edge factor $\mathbb E_q\log\frac{q_{jk}}{q_jq_k}$ depends only on $(X_j,X_k)\sim q_{jk}$ and equals $I(q_{jk})$.

**Realizability on trees** (quiz P2(f)): define $\tilde q$ by (16.3). Summing out a leaf $N$: $\sum_{x_N}q_N\frac{q_{N-1,N}}{q_{N-1}q_N} = \frac{1}{q_{N-1}}\sum_{x_N}q_{N-1,N} = 1$ by local consistency, leaving the same form on $N-1$ nodes. So $\tilde q$ normalizes, and the same elimination (equivalently sum-product run on $\tilde q$) shows its edge marginals are the $q_{jk}$.

**Ising edge constraints** (quiz P2(c)), $x\in\{0,1\}$, $\mu_j = \mathbb E X_j$, $\mu_{jk} = \mathbb E X_jX_k$: take expectations of $X_jX_k\ge0$, $X_j(1-X_k)\ge0$, $(1-X_j)X_k\ge0$, $(1-X_j)(1-X_k)\ge0$:
$$\mu_{jk}\ge0,\quad\mu_j\ge\mu_{jk},\quad\mu_k\ge\mu_{jk},\quad1+\mu_{jk}-\mu_j-\mu_k\ge0.$$
These are exactly the four entries of the $2\times2$ table $q_{jk}$ being nonnegative.

**Failure on the triangle** (quiz P2(g)): $\mu_1=\mu_2=\mu_3 = 0.5$, $\mu_{12}=\mu_{23}=\mu_{13} = 0$. Each edge table $\begin{pmatrix}0&0.5\\0.5&0\end{pmatrix}$ is valid and consistent. But $\mu_{jk}=0$, $\mu_j=\mu_k=0.5$ gives $\mathbb E[X_jX_k + (1-X_j)(1-X_k)] = 1 + 2\mu_{jk} - \mu_j - \mu_k = 0$, i.e. $X_j\ne X_k$ a.s. on every edge — three binary variables cannot be pairwise different.

## Variants and scaling up

- **Junction trees**: $p = \prod_Cp_C/\prod_Sp_S$ (clique marginals over separator marginals) — the same reparameterization at the level of maximal cliques; running intersection plays the role of "tree" ([[junction-tree-algorithm]]).
- **Bethe entropy**: on a loopy graph the right side of (16.2) is $H_{\text{Bethe}}$; not equal to $H(q)$, not concave in general ([[bethe-sum-product]]).
- **Outer relaxation**: the local-consistency set contains all realizable marginals and is tight exactly on trees; loopy BP's beliefs live in it and can be pseudo-marginals.
- **Potentials vs marginals**: in a general MRF potentials are not marginals (non-unique, [[clique-factorization-mrf]]); on a tree there is a canonical choice that *is* marginals — this is what "reparameterization" means.

## Recognition

- Need the entropy, log-likelihood or KL of a tree model in terms of pairwise quantities: write (16.3) and take expectations.
- "Prove this tree distribution factorizes as …": leaf induction.
- "Given these pairwise marginals / mean parameters, does a joint (or a model $p_\theta$) exist?": on a tree, glue with (16.3); on a cycle, look for a frustrated cycle (all edges forcing disagreement on an odd cycle).
- Mutual informations on edges appearing next to node entropies (Chow-Liu, Bethe).
- "What are loopy BP's outputs?" — pseudo-marginals.

## Applications

- Tree entropy (16.2) makes the variational problem on a tree local (16.4) (sources/6.7810/lec16-bethe-sum-product.pdf#p1, #p2).
- Structured mean field: tree factorization of the trial $q$ (sources/6.7810/lec15-variational-mean-field.pdf#p7).
- Pseudo-marginals on the 3-cycle: local constraints insufficient on graphs with cycles (sources/6.7810/lec16-bethe-sum-product.pdf#p7).
- Midterm quiz1-2025 P2(c): Ising edge constraints from expectations of four nonnegative products (sources/6.7810/quiz1-2025.pdf#p3, sources/6.7810/quiz1-2025-sols.pdf#p4).
- Midterm quiz1-2025 P2(e): factorization by leaf induction, $q(x_N|x_{1:N-1}) = q(x_N|x_{N-1})$ (sources/6.7810/quiz1-2025-sols.pdf#p5).
- Midterm quiz1-2025 P2(f): realizability on trees — glue edge tables by (16.3), elimination shows normalization and marginals, then max-entropy gives an Ising $p_\theta$ (sources/6.7810/quiz1-2025-sols.pdf#p5).
- Midterm quiz1-2025 P2(g) (bonus): triangle counterexample, pairwise $X_j\ne X_k$ impossible (sources/6.7810/quiz1-2025-sols.pdf#p5).
- Chow-Liu: tree log-likelihood score $= \sum_{(i,j)\in E(T)}\hat I(x_i;x_j) - \sum_i\hat H(x_i)$, the empirical version of (16.2) ⇒ max-weight spanning tree on $\hat I$ ([[chow-liu]], sources/6.7810/lec09-structure-learning.pdf#p6).

## Facets

- statement
- derivation
- recognition
- applications
- leaf-induction-proof
- entropy-minus-edge-mutual-information
- realizability-on-trees
- ising-edge-polytope-constraints
- frustrated-triangle-counterexample
- local-polytope-outer-relaxation
- clique-separator-analogue
- chow-liu-score-as-tree-entropy

## Miss notes

<!-- lg.py and Claude append short notes here about what went wrong in reviews. -->
