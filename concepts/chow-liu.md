---
id: chow-liu
title: Chow-Liu algorithm
areas: [6.7810]
prereqs: [likelihood-as-mutual-information, mwst-exchange-argument, entropy-kl-mi]
confusable: [junction-tree-construction, likelihood-as-mutual-information]
shares_idea: [mwst-exchange-argument, likelihood-as-mutual-information, tree-reparameterization, leaf-peeling-induction]
sources: [sources/6.7810/lec09-structure-learning.pdf#p6, sources/6.7810/lec09-structure-learning.pdf#p7, sources/6.7810/rec04.pdf#p6, sources/6.7810/rec04.pdf#p8, sources/6.7810/rec04.pdf#p9, sources/6.7810/rec04.pdf#p10, sources/6.7810/quiz1-2025-sols.pdf#p2, sources/6.7810/quiz1-2025-sols.pdf#p3, sources/6.7810/quiz1-2025-sols.pdf#p5, sources/6.7810/quiz1-2025-sols.pdf#p6, sources/6.7810/quiz1-2025-sols.pdf#p7, sources/6.7810/quiz1-2025-sols.pdf#p8]
---

## Statement

**Chow-Liu algorithm** (finds the ML tree-structured model from $K$ i.i.d. samples of $N$ discrete variables):
1. For every pair $i<j$ compute the empirical mutual information $\hat I(x_i;x_j)=\hat H(x_i)+\hat H(x_j)-\hat H(x_i,x_j)$.
2. Sort the $\binom N2$ pairs from largest to smallest $\hat I$.
3. Starting from the empty graph, add edges in that order, skipping any edge that would close a cycle (Kruskal), until $N-1$ edges are in.
4. Fit parameters by ML on the tree: empirical node and edge marginals (equivalently, root anywhere and use empirical conditionals).

What it computes: a maximum-weight spanning tree of the complete graph with weights $\hat I(x_i;x_j)$, which is exactly the ML tree, because for every tree $T$
$$\hat\ell(T;D)=\sum_{i=1}^N\hat I(x_i;x_{\pi_i})=\sum_{ij\in E(T)}\hat I(x_i;x_j)\qquad(\text{up to the constant }-\textstyle\sum_i\hat H(x_i)).$$
It searches $N^{N-2}$ trees (Cayley) in $O(N^2K)$ time for the MIs plus $O(N^2\log N)$ for the sort. If the data come from a tree model, it is **consistent**: the learned tree equals the true one with probability $\to1$ as $K\to\infty$ (finite-sample versions under non-degenerate edges).

Read it as: keep the strongest pairwise dependencies, as long as they don't close a loop.

## Why it works

- **Score = sum of edge MIs** ([[likelihood-as-mutual-information]]): the DAG score is $\sum_i\hat I(x_i;x_{\pi_i})$. Root the tree anywhere and orient edges away from the root; every $\pi_i$ is one node or empty ($\hat I(x_i;\emptyset)=0$), so each edge contributes one term $\hat I(x_i;x_j)$. MI is symmetric, so the score depends only on the undirected edge set, not on the root.
- Equivalent view via the tree factorization $p(x)=\prod_jp(x_j)\prod_{(j,k)\in E}\frac{p(x_j,x_k)}{p(x_j)p(x_k)}$ (quiz P2(e), proved by peeling a leaf, see [[leaf-peeling-induction]]; also [[tree-reparameterization]]): plug in empirical marginals, average the log over the data, get $-\sum_j\hat H(x_j)+\sum_{(j,k)\in E}\hat I(x_j;x_k)$.
- **Greedy is optimal** for maximum-weight spanning trees: [[mwst-exchange-argument]] (cut/cycle property). So the algorithm only depends on the **ordering** of the weights.
- **Consistency (sketch; the notes cite Chow-Wagner without proof).** $\hat I\to I$ for each of finitely many pairs. For a tree-structured $p$ and a non-edge $(i,k)$, every edge $(j,l)$ on the tree path from $i$ to $k$ satisfies $I(x_i;x_k)\le I(x_j;x_l)$ by data processing (a Markov chain along the path). So the true tree satisfies the cycle condition and is a maximum-weight spanning tree of the true MIs; with strict inequalities (non-degenerate edges) it is the unique one, and once the empirical MIs are close enough the empirical ordering produces the same tree.

## Variants and scaling up

- **Monotone reweighting:** any strictly increasing transform of all weights gives the same tree. For symmetric $\pm1$ variables $I=\ln2-H_b\big(\frac{1+|\rho|}2\big)$, increasing in $|\rho|$, so Chow-Liu can run on $|\hat\rho_{ij}|$.
- **Latent tree, homogeneous noise** ($X_j=U_jZ_j$, $E[U_j]=1-2\epsilon$): $\rho^X_{ij}=(1-2\epsilon)^2\rho^Z_{ij}$, one common increasing map, so Chow-Liu on observed MIs recovers the latent tree. With heterogeneous $\epsilon_j$ the factor $(1-2\epsilon_i)(1-2\epsilon_j)$ differs per pair and can reorder the weights.
- **Missing coordinates:** it only needs pairwise empirical marginals, so it still works when each sample loses one coordinate at random.
- **Versus CI testing:** no conditioning (every pair uses all $K$ samples), no multiple testing, always returns a tree.
- **Same MWST engine, different weights:** junction tree construction runs MWST on separator sizes $|C_i\cap C_j|$ ([[junction-tree-construction]]); don't mix up the weights or the purpose (structure learning vs inference).
- On 3 nodes the ML tree is a chain; its middle node is the "common cause".

## Recognition

- "Learn the best tree / tree-structured model from data", "which variable is the common cause?".
- A list of pairwise MIs, correlations or entropies plus the word "tree": compute MIs, run Kruskal.
- Noisy or latent versions where only a monotone function of pairwise dependence is observed: ask whether that function is the same for all pairs.
- Comparing with G-tests in small samples: expect Chow-Liu to succeed where conditional tests return the empty graph.

## Applications

- **Derivation:** tree has $|\pi_i|\le1$ → score $\sum_{E(T)}\hat I$ → MWST → Kruskal; consistency remark (sources/6.7810/lec09-structure-learning.pdf#p6, sources/6.7810/lec09-structure-learning.pdf#p7).
- **rec04 Ex. 3.2** (chain $X_1-X_2-X_3$, 100 samples): $\hat I_{12}\approx0.0207$, $\hat I_{23}\approx0.0108$, $\hat I_{13}\approx0.0004$ → add (1,2), add (2,3), skip (1,3) → true chain, where the G-tests gave the empty graph (sources/6.7810/rec04.pdf#p8, sources/6.7810/rec04.pdf#p9, sources/6.7810/rec04.pdf#p10).
- **Quiz 1 P1(b):** unknown common cause among 3 binary variables → ML tree on 3 nodes is a path → middle node is the cause; then empirical conditionals (sources/6.7810/quiz1-2025-sols.pdf#p2).
- **Quiz 1 P1(c):** one coordinate erased uniformly per sample → every pair is still jointly observed in about a third of the samples → pairwise $\hat I$ still computable → Chow-Liu still works (sources/6.7810/quiz1-2025-sols.pdf#p3).
- **Quiz 1 P2(e):** tree factorization in node and edge marginals by induction, removing a leaf $N$ with parent $N-1$: $p(x_N|x_{N-1})=p(x_N)\frac{p(x_N,x_{N-1})}{p(x_N)p(x_{N-1})}$ (sources/6.7810/quiz1-2025-sols.pdf#p5).
- **Quiz 1 P3(b)(i):** symmetric binary $\pm1$: $P(\pm1,\pm1)=\frac{1+\rho}4$, $P(\pm1,\mp1)=\frac{1-\rho}4$ → $I=\ln2-H_b(\frac{1+|\rho|}2)$, monotone in $|\rho|$ (sources/6.7810/quiz1-2025-sols.pdf#p6).
- **Quiz 1 P3(b)(ii):** homogeneous noise → $\rho^X=p^2\rho^Z$ with $p=1-2\epsilon$ → $I^Z=f(I^X)$ with $f$ increasing → Chow-Liu on observed MI gives the latent tree (sources/6.7810/quiz1-2025-sols.pdf#p6, sources/6.7810/quiz1-2025-sols.pdf#p7).
- **Quiz 1 P3(b)(iii):** heterogeneous noise counterexample: $\rho^Z_{12}=\rho^Z_{23}=\frac13$, $\rho^Z_{13}=\frac19$, $p_1=1,p_2=p_3=\frac14$ → $\rho^X_{12}=\frac1{12}$, $\rho^X_{13}=\frac1{36}$, $\rho^X_{23}=\frac1{48}$ → observed tree $2-1-3$ instead of $1-2-3$ (sources/6.7810/quiz1-2025-sols.pdf#p7, sources/6.7810/quiz1-2025-sols.pdf#p8).

Note (errata): rec04 eqs. (28)-(29) swap the labels: from the listed entropies, $\hat H(X_2)+\hat H(X_3)-\hat H(X_2,X_3)=0.6109+0.6687-1.2688\approx0.0108=\hat I(X_2;X_3)$ and $\hat H(X_1)+\hat H(X_3)-\hat H(X_1,X_3)\approx0.0003=\hat I(X_1;X_3)$. The rest of the example (the figure, the Kruskal steps) uses the correct values (sources/6.7810/rec04.pdf#p8).

## Facets

- statement
- derivation
- recognition
- applications
- tree-score-sum-of-edge-mi
- root-independence-of-score
- kruskal-greedy-mwst
- tree-factorization-marginals
- consistency-data-processing
- monotone-transform-invariance
- mi-vs-correlation-binary-symmetric
- latent-tree-attenuation
- heterogeneous-noise-counterexample
- erased-coordinates-pairwise-marginals
- chow-liu-vs-ci-testing
- common-cause-is-middle-node

## Miss notes

<!-- lg.py and Claude append short notes here about what went wrong in reviews. -->
