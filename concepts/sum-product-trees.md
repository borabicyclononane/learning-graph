---
id: sum-product-trees
title: Sum-product on trees (incl. parallel/flooding)
areas: [6.7810]
prereqs: [variable-elimination, leaf-peeling-induction]
confusable: [variable-elimination, bethe-sum-product]
shares_idea: [forward-backward-chains, junction-tree-algorithm, tree-reparameterization, bethe-sum-product, leaf-peeling-induction]
sources: [sources/6.7810/lec13-sum-product.pdf#p1, sources/6.7810/lec13-sum-product.pdf#p4, sources/6.7810/lec13-sum-product.pdf#p5, sources/6.7810/lec13-sum-product.pdf#p6, sources/6.7810/lec13-sum-product.pdf#p7, sources/6.7810/lec13-sum-product.pdf#p8, sources/6.7810/lec13-sum-product.pdf#p9, sources/6.7810/lec13-sum-product.pdf#p10, sources/6.7810/lec13-sum-product.pdf#p11, sources/6.7810/lec13-sum-product.pdf#p12, sources/6.7810/quiz1-2025-practice-sols.pdf#p8, sources/6.7810/quiz1-2025-practice-sols.pdf#p14, sources/6.7810/quiz1-2025-sols.pdf#p5]
---

## Statement

An algorithm: all node marginals of a tree model in $O(N|\mathcal X|^2)$ by computing each elimination message once and reusing it.

Model (redundant factorization, singleton potentials hold evidence):
$$p_x(x)=\frac1Z\prod_{i\in V}\phi_i(x_i)\prod_{(i,j)\in E}\psi_{ij}(x_i,x_j).\tag{13.1}$$
**Messages and marginals:**
$$m_{i\to j}(x_j)=\sum_{x_i}\phi_i(x_i)\,\psi_{ij}(x_i,x_j)\prod_{k\in N(i)\setminus\{j\}}m_{k\to i}(x_i),\tag{13.5}$$
$$\boxed{p_{x_i}(x_i)\propto\phi_i(x_i)\prod_{j\in N(i)}m_{j\to i}(x_i)}\tag{13.6}$$
**Serial schedule:** pick a root; send leaves → root (this is elimination with a leaf-first order), then root → leaves. $2(N-1)$ messages, one per direction per edge.

**Parallel (flooding) schedule:** $m^0_{i\to j}\equiv1$; update all messages simultaneously by (13.7) ($=$ (13.5) with $m^t$ on the right, $m^{t+1}$ on the left). **Theorem 13.1:** on a tree of diameter $d$ all messages are correct after $d$ iterations.

Cost: serial $O(N|\mathcal X|^2)$ with the $\mu_i$ trick; parallel $O(N|\mathcal X|^2)$ per iteration, $O(N|\mathcal X|^2d)$ total.

Read it as: $m_{i\to j}$ is the elimination message summarizing the whole subtree hanging off $i$ away from $j$; it doesn't depend on which marginal you want, so compute it once.

## Why it works

**Elimination on a tree** ([[variable-elimination]]). A leaf has one neighbour, so leaf-first orders add no fill and every message is a function of one variable. Fig. 13.1 (edges $12,13,24,25$), order $(4,5,3,2,1)$: $m_4(x_2)=\sum_{x_4}\phi_4\psi_{24}$, $m_5(x_2)=\sum_{x_5}\phi_5\psi_{25}$, $m_3(x_1)=\sum_{x_3}\phi_3\psi_{13}$, $m_2(x_1)=\sum_{x_2}\phi_2\psi_{12}m_4m_5$, $p_{x_1}\propto\phi_1m_2m_3$. For $p_{x_3}$ with order $(5,4,2,1,3)$, $m_5,m_4,m_2$ are identical; only $m_{1\to3}$ is new.

**Correctness (subtree claim, by [[leaf-peeling-induction]] on depth).** For $s\in N(t)$ let $T_s=(V_s,E_s)$ be $s$'s side after cutting $(s,t)$. Then
$$m^*_{s\to t}(x_t)=\sum_{x_{V_s}}\psi_{st}(x_s,x_t)\prod_{i\in V_s}\phi_i(x_i)\prod_{(i,j)\in E_s}\psi_{ij}(x_i,x_j).$$
Base: $s$ a leaf, empty product. Step: the child subtrees $T_k$, $k\in N(s)\setminus t$, are disjoint, so the product of their sums is the sum over their union. **Marginal:** removing $s$ splits the tree into disjoint subtrees $T_t$, $t\in N(s)$, so $\sum_{x_{V\setminus s}}$ of the product factorizes into $\prod_{t\in N(s)}m^*_{t\to s}(x_s)$.

**Parallel version** (fixed-point iteration $z^{t+1}=f(z^t)$ on (13.5)). (1) Leaves send correct messages from $t=1$; (2) $m^{t+1}_{i\to j}$ is correct if all $m^t_{k\to i}$, $k\neq j$, are; (3) once correct, always correct; (4) $m_{i\to j}$ is correct from $t=d_{i\to j}+1$ where $d_{i\to j}$ is the depth of $T_{i\to j}$ hung from $i$, and $\max(d_{i\to j}+1)=d$. Formal proof by stripping all leaves (diameter drops by 2) — see [[leaf-peeling-induction]].

**Cost and the $\mu_i$ trick.** Each message has $|\mathcal X|$ entries, each a sum of $|\mathcal X|$ terms. Naively the products cost $O(|\mathcal X|^2\sum_id_i^2)$ (star rooted at the centre: $\approx|\mathcal X|^2N^2$). Instead form $\mu_i(x_i)=\phi_i(x_i)\prod_{k\in N(i)}m_{k\to i}(x_i)$ once (13.8) and send $m_{i\to j}(x_j)=\sum_{x_i}\psi_{ij}(x_i,x_j)\,\mu_i(x_i)/m_{j\to i}(x_i)$ (13.9): $O(|\mathcal X|\sum_id_i)=O(|\mathcal X|N)$ for the $\mu$'s, $O(|\mathcal X|^2N)$ overall.

## Variants and scaling up

- **Evidence:** put $\phi_i=\mathbb 1_{x_i=a}$ or a likelihood $p(y_i|x_i)$ in the singleton potential; the tree is unchanged.
- **Partition function:** $Z=\sum_{x_i}\phi_i(x_i)\prod_{j\in N(i)}m_{j\to i}(x_i)$ at any node (with unnormalized messages).
- **Edge marginals** (standard extension, not written in lec13; needed for moment matching / EM): $p_{x_i,x_j}\propto\phi_i\phi_j\psi_{ij}\prod_{k\in N(i)\setminus j}m_{k\to i}\prod_{l\in N(j)\setminus i}m_{l\to j}$.
- **Max instead of sum:** max-product (homework), Viterbi on chains; same schedule, keep argmaxes ([[variable-elimination]] max version).
- **Chains / continuous:** [[forward-backward-chains]] (HMM $\alpha,\beta$; Gaussian chains with integrals).
- **Loopy graphs:** run (13.7) anyway = loopy BP; no finite-time guarantee; fixed points are Bethe stationary points ([[bethe-sum-product]]).
- **General graphs exactly:** sum-product on a junction tree ([[junction-tree-algorithm]]).
- **Fixed point = tree reparameterization:** $p=\prod_ip(x_i)\prod_{(i,j)\in E}\frac{p(x_i,x_j)}{p(x_i)p(x_j)}$ ([[tree-reparameterization]]).
- **Famous special cases** (lec13 p1): forward-backward, Viterbi, Kalman filter, DP shortest paths, FFT, tridiagonal linear solves.
- Messages are defined up to scale; normalize freely.

## Recognition

- Tree or chain + "all marginals" / "marginals for several nodes" / "likelihood of a sample" / "E-step expectations" → sum-product, not repeated elimination.
- "Complexity in $N$, $|\mathcal X|$ on a tree" → $O(N|\mathcal X|^2)$; mention the $\mu_i$ trick if high-degree nodes appear.
- "How many parallel iterations until exact?" → diameter. "Which messages are correct after $t$ steps?" → depth of $T_{i\to j}$ plus one.
- A message from $i$ to $j$ must exclude what $j$ sent to $i$.

## Applications

- Fig. 13.1 messages for $p_{x_1}$ and reuse for $p_{x_3}$ (sources/6.7810/lec13-sum-product.pdf#p5, sources/6.7810/lec13-sum-product.pdf#p6).
- Parallel wave on Fig. 13.1, Fig. 13.7 ($d=3$): $t=1$: $m_{4\to2},m_{5\to2},m_{3\to1}$; $t=2$: $m_{2\to1},m_{1\to2}$; $t=3$: $m_{2\to4},m_{2\to5},m_{1\to3}$ (sources/6.7810/lec13-sum-product.pdf#p8, sources/6.7810/lec13-sum-product.pdf#p9).
- Star cost and $\mu_i$ trick (sources/6.7810/lec13-sum-product.pdf#p10).
- Correctness proof via subtree claim (sources/6.7810/lec13-sum-product.pdf#p11, sources/6.7810/lec13-sum-product.pdf#p12).
- Practice quiz P3(c): likelihood of a tree Ising model: one sum-product pass per sample, $O(k|\mathcal X|^2)=O(k)$, so $O(nk)$ for $n$ samples (sources/6.7810/quiz1-2025-practice-sols.pdf#p14).
- Practice quiz P2(b)(ii): EM on a $3\times3$ grid with the middle row observed: hidden top/bottom rows are chains given $Y$, so E-step node/edge marginals by sum-product, $M^2$ (sources/6.7810/quiz1-2025-practice-sols.pdf#p8).
- Quiz 1 P2(f): "think about applying sum-product to $\tilde q$; it computes the correct marginals" (sources/6.7810/quiz1-2025-sols.pdf#p5).
- Rec 8 Ex. 2.1: serial sum-product on a Gaussian chain with root $x_1$ (sources/6.7810/rec08.pdf#p1).

## Facets

- statement
- derivation
- recognition
- applications
- message-update-rule
- marginal-from-messages
- two-pass-schedule
- message-reuse-2n-minus-2
- subtree-claim-induction
- singleton-potentials-for-evidence
- complexity-n-x-squared
- divide-out-trick-mu
- partition-function-from-messages
- edge-marginals
- parallel-fixed-point-view
- diameter-convergence
- subtree-depth-timing
- parallel-vs-serial-cost
- bridge-to-loopy-bp
- famous-special-cases

## Miss notes

<!-- lg.py and Claude append short notes here about what went wrong in reviews. -->
