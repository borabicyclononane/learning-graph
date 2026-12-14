---
id: variable-elimination
title: Variable elimination (distributive law, sum and max)
areas: [6.7810]
prereqs: [clique-factorization-mrf, inference-tasks-marginals-map, moralization]
confusable: [sum-product-trees, junction-tree-algorithm]
shares_idea: [elimination-graph-chordality, sum-product-trees, junction-tree-algorithm, forward-backward-chains, gaussian-elimination-schur]
sources: [sources/6.7810/lec12-elimination.pdf#p3, sources/6.7810/lec12-elimination.pdf#p4, sources/6.7810/lec12-elimination.pdf#p5, sources/6.7810/lec12-elimination.pdf#p6, sources/6.7810/lec12-elimination.pdf#p10, sources/6.7810/lec12-elimination.pdf#p12, sources/6.7810/rec06.pdf#p4, sources/6.7810/rec06.pdf#p5, sources/6.7810/rec06.pdf#p6, sources/6.7810/rec06.pdf#p8, sources/6.7810/rec07.pdf#p9, sources/6.7810/quiz1-2025-practice-sols.pdf#p12, sources/6.7810/quiz1-2025-sols.pdf#p5, sources/6.7810/quiz1-2025-sols.pdf#p6]
---

## Statement

The move: faced with a sum (or max) over many variables of a product of local factors, **push each sum past every factor that does not depend on the summed variable**, sum one variable at a time, and give each intermediate table a name (a "message"). It turns an $O(|\mathcal X|^N)$ sum into a sequence of small sums whose size is set by how many variables each intermediate table couples.

The precise algorithm (**Algorithm 12.1**). Input: $p_{x_V}(x_V)=\frac1Z\prod_{C\in cl^*(G)}\psi_C(x_C)$ on $V=\{1,\dots,N\}$, common alphabet $\mathcal X$, a target set $A$, an elimination ordering $I$.

1. Active potentials $T\leftarrow$ all input potentials.
2. For each $i\in I$, $i\notin A$: $S_i$ = nodes other than $i$ appearing in a potential of $T$ that involves $x_i$; $T_i$ = the potentials of $T$ involving $x_i$; compute
$$m_i(x_{S_i})=\sum_{x_i}\prod_{\psi\in T_i}\psi(x_{\{i\}\cup S_i});$$
remove $T_i$ from $T$, add $m_i$.
3. $p_{x_A}(x_A)\propto\prod_{\psi\in T}\psi(x_A)$; normalize.

The one identity everything rests on (distributive law), for factors $f$ not depending on $x_i$:
$$\boxed{\sum_{x_i}\Big(\prod_{\psi\notin T_i}\psi\Big)\Big(\prod_{\psi\in T_i}\psi\Big)=\Big(\prod_{\psi\notin T_i}\psi\Big)\,m_i(x_{S_i})}$$
and the same with $\max$ in place of $\sum$ (since $\max_x c f(x)=c\max_x f(x)$ for $c\ge0$).

Cost: step $i$ fills $|\mathcal X|^{|S_i|}$ entries, each a sum of $|\mathcal X|$ products of $|T_i|$ terms, so the total is $\sum_iO(|T_i|\,|\mathcal X|^{|S_i|+1})=O\big(NC|\mathcal X|^{\max_i|S_i|+1}\big)$ with $C=|cl^*(G)|$.

Read it as: a message $m_i(x_{S_i})$ is what node $i$ tells its current neighbours after being summed out; everything hinges on $\max_i|S_i|$, which depends on the ordering ([[elimination-graph-chordality]]).

## Why it works

**Invariant.** After eliminating a set $D$ of variables, $\prod_{\psi\in T}\psi=\sum_{x_D}\prod_C\psi_C$: the active list is always the unnormalized marginal of the variables not yet eliminated. One step preserves it by the boxed identity (the factors outside $T_i$ do not involve $x_i$, so they come out of the sum). At the end only $x_A$ remains, and normalizing over $x_A$ divides out $Z$. The partition function is just the "zeroth-order" marginal: eliminate everything (lec12 footnote 1).

**Running example** (Fig. 12.1, $p\propto\psi_{12}\psi_{13}\psi_{25}\psi_{345}$, $A=\{1\}$, $I=(5,4,3,2,1)$), traced as (12.5a–n):
- $m_5(x_2,x_3,x_4)=\sum_{x_5}\psi_{25}\psi_{345}$: $S_5=\{2,3,4\}$, $T_5=\{\psi_{25},\psi_{345}\}$; this is the $O(|\mathcal X|^4)$ step.
- $m_4(x_2,x_3)=\sum_{x_4}m_5$; $m_3(x_1,x_2)=\sum_{x_3}\psi_{13}m_4$; $m_2(x_1)=\sum_{x_2}\psi_{12}m_3$.
- $p_{x_1}=m_2/\sum_{x_1'}m_2(x_1')$. So $\max|S_i|=3$, $\max|T_i|=2$: $O(|\mathcal X|^4)$ vs $O(|\mathcal X|^5)$ naive. The order $(4,5,3,2,1)$ gets $O(|\mathcal X|^3)$.

**Max version (MPC elimination).** Replace $\sum$ by $\max$ and also store a **companion** $a_i(x_{S_i})\in\arg\max_{x_i}\prod_{\psi\in T_i}\psi$. After the last variable, **trace back** in reverse elimination order: $\hat x_i=a_i(\hat x_{S_i})$. This is correct because every $S_i$ consists of variables eliminated *later*, so they are fixed before $x_i$ is read off, and $m_i(x_{S_i})$ is the best value of the $x_i$-factors given $x_{S_i}$. Same cost as sum elimination; never needs $Z$; log domain gives max-sum.

## Variants and scaling up

- **Evidence.** For $p_{x_1|x_3}(\cdot|a)$: treat $a$ as a constant and drop $x_3$ from the ordering (12.6). Equivalently the **reduced graph** (delete observed nodes and incident edges, absorb $a$: $\psi_{12}(x_1,x_2)\psi_{13}(x_1,a)=:\psi'_{12}$, $\psi_{345}(a,x_4,x_5)=:\psi'_{45}$), or multiply a **Kronecker singleton potential** $\phi_3(x_3)=\mathbb 1_{x_3=a}$ into any potential containing $x_3$.
- **Two kinds of smaller graph:** elimination graphs (marginalizing: *add* edges among neighbours) vs reduced graphs (conditioning: *remove* the node and its edges). Don't mix them up.
- **Directed models:** $p=\prod_ip_{x_i|x_{\pi_i}}$ is a product of potentials on $\{i\}\cup\pi_i$, so parents get joined: run elimination on the [[moralization]].
- **Trees:** leaf-first orderings add no fill, $O(N|\mathcal X|^2)$; reusing messages across queries is [[sum-product-trees]]; on a chain it is [[forward-backward-chains]]; on general graphs the reuse is the [[junction-tree-algorithm]].
- **Continuous / Gaussian:** sums become integrals; integrating out a Gaussian variable is a Schur complement ([[gaussian-elimination-schur]]).
- **Ties in max-elimination:** companions may break ties arbitrarily (e.g. $a_5(0)\in\{0,1\}$ in rec06); any consistent choice gives *an* MPC.
- Square lattice on $N$ nodes: best order costs $O(|\mathcal X|^{\sqrt N})$ (lec13 intro), still exponential.

## Recognition

- "Compute $p_{x_i}$, $Z$, $p_{x_i|x_B}$, or a pairwise marginal for this factorization", especially with a given ordering or "cost in $|\mathcal X|$".
- A sum over many variables of a product of local factors in a proof: rearrange the sums inward, name the inner sums. Often the inner sums are 1 (conditional probabilities summing to 1), which kills whole branches.
- "Most likely assignment / decode / MAP": same move with max, keep companions, trace back.
- "Take the argmax of each marginal" offered as an MPC: suspect it; look for a counterexample with zeros or near-ties.
- Summing out latent variables: the message couples all their neighbours, so the observed marginal gains higher-order interactions.

## Applications

- Five-node marginal $p_{x_1}$: distributive law, messages $m_5,\dots,m_2$, trace (12.5) and $O(NC|\mathcal X|^{\max|S_i|+1})$ (sources/6.7810/lec12-elimination.pdf#p3, sources/6.7810/lec12-elimination.pdf#p6). Recitation recap: sources/6.7810/rec07.pdf#p9.
- Conditioning: drop the observed variable, or reduced graph / Kronecker potential, Fig. 12.4 (sources/6.7810/lec12-elimination.pdf#p10).
- Directed models: CPDs as potentials → moralize → eliminate (sources/6.7810/lec12-elimination.pdf#p12).
- MPC ≠ argmax of marginals (rec06 Ex. 3.1): $p(1,0,0)=p(0,1,0)=0.3$, $p(0,0,1)=0.4$; each marginal argmax is 0 but $p(0,0,0)=0$; MPC $(0,0,1)$ (sources/6.7810/rec06.pdf#p4).
- MPC elimination (rec06 Ex. 3.2): $p\propto e^{x_1x_2-x_1x_3-x_2x_4+x_3x_4+x_3x_5}$, order $(5,4,3,2,1)$: $m_5=e^{x_3}$, $a_5=1$; $m_4=e^{x_3(1-x_2)}$, $a_4=1-x_2$; $m_3=e^{2-x_1-x_2}$, $a_3=1$; $m_2=1$, $a_2=0$; $a_1=0$ → traceback $\hat x=(0,0,1,1,1)$, value $e^2$ (sources/6.7810/rec06.pdf#p6, sources/6.7810/rec06.pdf#p8).
- Practice quiz P3(b)(i): pairwise marginal of a path model $\frac12\prod q_{\gamma_i}(x_i,x_{i+1})$: eliminate $x_k,x_{k-1},\dots,x_{j+2}$ then $x_1,\dots,x_{j-1}$; each inner sum $\sum_{x_{i+1}}q_{\gamma_i}(x_i,x_{i+1})=1$, leaving $\frac12q_{\gamma_j}(x_j,x_{j+1})$ (sources/6.7810/quiz1-2025-practice-sols.pdf#p12).
- Quiz 1 P2(f): "an elimination argument" (sum out a leaf: $\sum_{x_N}q(x_N)\frac{q(x_{N-1},x_N)}{q(x_{N-1})q(x_N)}=1$ by consistency) shows the tree product $\tilde q$ normalizes with the right marginals (sources/6.7810/quiz1-2025-sols.pdf#p5); see [[leaf-peeling-induction]], [[tree-reparameterization]].
- Quiz 1 P3(a): summing out latent $Z$ from an Ising prior times noisy channels gives a non-pairwise marginal on $X$ (sources/6.7810/quiz1-2025-sols.pdf#p6).

Note (errata): lec12 p4 says each of the other summations was "cheaper, i.e., $O(|\mathcal X|^4)$"; they are $O(|\mathcal X|^3)$ or less ($m_4$: $|\mathcal X|^3$, $m_3$: $|\mathcal X|^3$, $m_2$: $|\mathcal X|^2$). Note (errata): rec06 Fig. 3 labels $m_4=e^{x_2(1-x_3)}$; the text's $m_4(x_2,x_3)=e^{x_3(1-x_2)}$ is correct.

## Facets

- statement
- derivation
- recognition
- applications
- distributive-law
- active-potential-invariant
- complexity-n-c-x-power
- running-example-order-54321
- partition-function-as-zeroth-marginal
- evidence-reduced-graph
- kronecker-evidence-potential
- elimination-vs-reduced-graphs
- directed-via-moralization
- marginalizing-latents-couples-neighbours
- inner-sums-equal-one
- mpc-not-marginal-argmax
- max-distributes-over-product
- companion-messages-traceback
- mpc-example-rec06
- tie-breaking

## Miss notes

<!-- lg.py and Claude append short notes here about what went wrong in reviews. -->
