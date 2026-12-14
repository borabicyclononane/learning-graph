---
id: junction-tree-algorithm
title: Junction tree algorithm
areas: [6.7810]
prereqs: [junction-tree-construction, sum-product-trees, elimination-graph-chordality]
confusable: [variable-elimination]
shares_idea: [sum-product-trees, variable-elimination, forward-backward-chains, tree-reparameterization, moment-matching]
sources: [sources/6.7810/lec14-junction-tree.pdf#p1, sources/6.7810/lec14-junction-tree.pdf#p3, sources/6.7810/lec14-junction-tree.pdf#p4, sources/6.7810/lec14-junction-tree.pdf#p5, sources/6.7810/lec14-junction-tree.pdf#p6, sources/6.7810/rec08.pdf#p5, sources/6.7810/rec08.pdf#p8, sources/6.7810/quiz1-2025-practice-sols.pdf#p4, sources/6.7810/quiz1-2025-practice-sols.pdf#p6, sources/6.7810/quiz1-2025-practice-sols.pdf#p7]
---

## Statement

An algorithm: exact node marginals on any undirected graph, by turning it into a tree of supernodes and running sum-product. Input: graph + elimination ordering. Output: all node marginals.

1. Chordalize with the elimination algorithm ([[elimination-graph-chordality]]).
2. Find the maximal cliques of the chordal graph.
3. Build the weighted clique graph (separator sizes).
4. Maximum-weight spanning tree → junction tree $T=(\mathcal C,F)$ ([[junction-tree-construction]]).
5. Assign node and edge potentials (below).
6. Run [[sum-product-trees]] on $T$ → clique marginals.
7. Marginalize each clique marginal down to node marginals.

**Supernode reparameterization (14.4).** For $p_x(x)\propto\prod_{C\in\mathcal C}\psi_C(x_C)$ give each clique a variable $y_C\in\mathcal X^{|C|}$ (its own copy of $x_C$) and set
$$\boxed{p_y(y)\propto\prod_{C\in\mathcal C}\phi'_C(y_C)\prod_{(U,W)\in F}\mathbb 1_{[y_U]_S=[y_W]_S},\qquad\phi'_C(y_C)=\psi_C(y_C),\ S=U\cap W.}$$
**Cost:** exponential in the treewidth: a clique node has alphabet $|\mathcal X|^{|C|}$, so with the best ordering the largest supernode has $|\mathcal X|^{\text{treewidth}+1}$ values.

Read it as: no free lunch: you do get a tree, so sum-product is exact, but its nodes are cliques with exponentially large alphabets.

## Why it works

- **Same distribution.** Each original factor is assigned to exactly one clique containing it (fill edges add no factors), so on configurations where all copies agree, $\prod_C\phi'_C$ is the original product. Inconsistent $y$ get probability 0.
- **Local ⇒ global agreement.** Edge indicators only force agreement across separators. By the junction tree property each $C_v$ is a connected subtree, so agreement propagates along the tree path between any two cliques containing $v$: all copies of $x_v$ agree. Hence consistent $y\leftrightarrow x$ bijectively and $p_y=p_x$.
- **Exactness.** $T$ is a tree, so sum-product gives exact clique marginals (subtree claim); step 7 sums out the rest of each clique (expensive if the clique is large).
- It is the reuse version of [[variable-elimination]] on general graphs, exactly as sum-product is on trees.

**Fig. 14.1 example.** $p\propto\psi_{134}\psi_{124}\psi_{245}$, JT $134-124-245$: $\phi'_{134}(y_{134})=\psi_{134}([y_{134}]_1,[y_{134}]_3,[y_{134}]_4)$ etc., $\psi'_{134,124}=\mathbb 1_{[y_{134}]_1=[y_{124}]_1}\mathbb 1_{[y_{134}]_4=[y_{124}]_4}$, $\psi'_{124,245}=\mathbb 1_{[y_{124}]_2=[y_{245}]_2}\mathbb 1_{[y_{124}]_4=[y_{245}]_4}$. Each supernode takes $|\mathcal X|^3$ values.

## Variants and scaling up

- **Evidence:** fix observed variables first (preprocessing), as in elimination.
- **Implementations:** exploiting the indicator edge potentials (messages only depend on separators) gives **Shafer–Shenoy**; extra bookkeeping to avoid re-multiplying messages gives **Hugin**.
- **Max instead of sum** on the JT → MPC on general graphs.
- **Hardness:** 3-colouring is an inference problem on an undirected graph, so no polynomial algorithm for all graphs unless P = NP; exponential-in-treewidth is expected.
- **Factor trees:** Fig. 14.1's graph is a factor tree, but not every chordal graph is (Fig. 14.2), so JT is genuinely more general.
- **Clique-separator form** of the result: at the end $p=\prod_Cp_C/\prod_Sp_S$, the JT analogue of [[tree-reparameterization]].
- **Learning:** gradient ascent on an MRF log-likelihood needs $E_\theta[\phi(X)]$, i.e. node and edge marginals → run JT each step ([[moment-matching]]).

## Recognition

- "Exact marginals on a loopy graph" / "all marginals on a non-tree" → junction tree.
- "Complexity in $M$" for a grid or loopy model → size of the largest clique after triangulation.
- "Write the junction-tree distribution / where do the original factors live?" → copies + indicator edges, each factor in exactly one containing clique.

## Applications

- Overview and Fig. 14.1 reparameterization (14.1)–(14.4) (sources/6.7810/lec14-junction-tree.pdf#p1, sources/6.7810/lec14-junction-tree.pdf#p3).
- 7 steps, Shafer–Shenoy/Hugin, treewidth complexity (sources/6.7810/lec14-junction-tree.pdf#p5).
- NP-hardness remark and Fig. 14.2 (sources/6.7810/lec14-junction-tree.pdf#p6).
- Rec 8 Ex. 3.1(d): JT distribution with copies $y_K=(x^K_j)_{j\in K}$, $\eta_{KL}=\prod_{j\in K\cap L}\mathbb 1\{x^K_j=x^L_j\}$, factor assignment e.g. $\Phi_A=\psi_{13}\psi_{36}$, $\Phi_D=\psi_{457}\psi_{56}$, $\Phi_G=\psi_{7,10}\psi_{9,10}$ (sources/6.7810/rec08.pdf#p5, sources/6.7810/rec08.pdf#p8).
- Practice quiz P2(a)(iii): MLE for a $3\times3$ grid Ising-type model by gradient ascent; gradient $\hat\mu-E_\theta[\phi]$ needs node and edge marginals; triangulate → clique graph → MWST → sum-product; cost $M^4$ (max clique 4) (sources/6.7810/quiz1-2025-practice-sols.pdf#p6, sources/6.7810/quiz1-2025-practice-sols.pdf#p7).
- Practice quiz P1(e)–(f): order-$p$ chain → line JT, a first-order chain on stacked states (sources/6.7810/quiz1-2025-practice-sols.pdf#p4).

## Facets

- statement
- derivation
- recognition
- applications
- seven-steps
- supernode-reparameterization
- indicator-edge-potentials
- copies-notation
- assign-each-factor-once
- local-to-global-consistency
- clique-to-node-marginalization
- complexity-exponential-in-treewidth
- np-hardness-remark
- shafer-shenoy-hugin
- jt-for-mle-moments

## Miss notes

<!-- lg.py and Claude append short notes here about what went wrong in reviews. -->
