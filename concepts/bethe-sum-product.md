---
id: bethe-sum-product
title: Bethe approximation and sum-product as its Lagrangian method
areas: [6.7810]
prereqs: [variational-representation-logz, tree-reparameterization, sum-product-trees, lagrangian-derivation]
confusable: [naive-mean-field]
shares_idea: [lagrangian-derivation, naive-mean-field, tree-reparameterization]
sources: [sources/6.7810/lec16-bethe-sum-product.pdf#p1, sources/6.7810/lec16-bethe-sum-product.pdf#p2, sources/6.7810/lec16-bethe-sum-product.pdf#p3, sources/6.7810/lec16-bethe-sum-product.pdf#p4, sources/6.7810/lec16-bethe-sum-product.pdf#p5, sources/6.7810/lec16-bethe-sum-product.pdf#p6, sources/6.7810/lec16-bethe-sum-product.pdf#p7]
---

## Statement

Procedure (what it computes: on a tree, exact marginals and $\log Z$; on a loopy graph, stationary points of an approximate free energy, i.e. loopy BP fixed points / pseudo-marginals).

**Bethe variational problem (BVP).** Pairwise MRF $F = \sum_jF_j + \sum_{(j,k)\in E}F_{jk}$. Maximize over $\vec q = (\{q_j\}_{j=1}^N,\{q_{jk}\}_{(j,k)\in E})$
$$G(\vec q) = \sum_j\mathbb E_{q_j}[F_j(X_j)] + \sum_{(j,k)\in E}\mathbb E_{q_{jk}}[F_{jk}(X_j,X_k)] + \underbrace{\sum_jH(q_j) - \sum_{(j,k)\in E}I(q_{jk})}_{H_{\text{Bethe}}}\qquad(16.4)$$
s.t. nonnegativity, normalization $\sum_{x_j}q_j(x_j) = 1$ (16.5a), marginalization $\sum_{x_k}q_{jk}(x_j,x_k) = q_j(x_j)$ for each $x_j$, $k\in N(j)$ (16.5b).

**Theorem (Yedidia–Freeman–Weiss).** Multipliers $\lambda_j$ for (16.5a), $\lambda_{k\mapsto j}(x_j)$ for (16.5b); stationarity gives, with $M_{k\mapsto j}(x_j) = e^{\lambda_{k\mapsto j}(x_j)}$,
$$q_j(x_j)\propto e^{F_j(x_j)}\prod_{k\in N(j)}M_{k\mapsto j}(x_j)\qquad(16.7a)$$
$$q_{jk}(x_j,x_k)\propto e^{F_j(x_j)+F_k(x_k)+F_{jk}(x_j,x_k)}\prod_{\ell\in N(j)\setminus k}M_{\ell\mapsto j}(x_j)\prod_{\ell\in N(k)\setminus j}M_{\ell\mapsto k}(x_k)\qquad(16.7b)$$
and imposing (16.5b) forces
$$\boxed{M_{k\mapsto j}(x_j)\propto\sum_{x_k}e^{F_k(x_k)+F_{jk}(x_j,x_k)}\prod_{\ell\in N(k)\setminus\{j\}}M_{\ell\mapsto k}(x_k)}$$
— exactly the sum-product update. On a tree the BVP *is* the exact variational principle; on any graph, sum-product fixed points = stationary points of the BVP.

Read it as: messages are exponentiated Lagrange multipliers enforcing "edge marginal agrees with node marginal". Loopy BP is searching for stationary points of a specific approximate free energy: the tree entropy formula applied to a graph that is not a tree.

## Why it works

Uses [[variational-representation-logz]] + [[tree-reparameterization]] + [[lagrangian-derivation]].

1. **Tree ⇒ exact local problem**: the energy in (16.1) only needs $q_j,q_{jk}$; on a tree $H(q) = \sum_jH(q_j) - \sum_EI(q_{jk})$ and any locally consistent $\vec q$ is realizable, so (16.1) is exactly (16.4)–(16.5).
2. **Partial Lagrangian** (16.6): handle $q\ge 0$ directly; $C_j = \sum_{x_j}q_j(x_j) - 1$, $C_{k\mapsto j}(x_j) = q_j(x_j) - \sum_{x_k}q_{jk}(x_j,x_k)$; $L = G + \sum_{k\mapsto j}\sum_{x_j}\lambda_{k\mapsto j}(x_j)C_{k\mapsto j} + \sum_j\lambda_jC_j$. Entropy gradients blow up at 0, so the maximizer is strictly positive: just set $\nabla_{\vec q}L = 0$.
3. $\partial L/\partial q_j(x_j) = -\log q_j(x_j) + F_j(x_j) + \sum_{k\in N(j)}\lambda_{k\mapsto j}(x_j) + \lambda_j + C = 0$ ⇒ (16.7a).
4. $\partial L/\partial q_{jk} = -\log\frac{q_{jk}}{q_jq_k} + F_{jk} - \lambda_{j\mapsto k}(x_k) - \lambda_{k\mapsto j}(x_j) + C' + \Delta(\vec q)$, $\Delta = 0$ under marginalization ⇒ $q_{jk}\propto q_jq_ke^{F_{jk}}/(e^{\lambda_{j\mapsto k}(x_k)}e^{\lambda_{k\mapsto j}(x_j)})$. Substituting (16.7a) for $q_j,q_k$ cancels the partner's message: (16.7b).
5. Sum (16.7b) over $x_k$ and match (16.7a): the common factor $e^{F_j}\prod_{\ell\in N(j)\setminus k}M_{\ell\mapsto j}$ cancels, leaving the boxed message equation. **Nothing in 2–5 used that the graph is a tree.**

**Loopy consequences** (§16.2):
- *Existence*: with strictly positive compatibilities, the BVP always has a local optimum satisfying the Lagrangian conditions ⇒ sum-product has at least one fixed point.
- *Multiplicity*: $H_{\text{Bethe}}$ is not concave on graphs with cycles ⇒ BVP not a concave program ⇒ possibly several fixed points.
- *Example* (§16.2.1): every edge $q_{12} = \begin{pmatrix}\alpha&\mu-\alpha\\(1-\mu)-\alpha&\alpha\end{pmatrix}$, node marginals with entropy $H(\mu)$. Using $I = 2H(\mu) - H(q_{12})$: $H_{\text{Bethe}}(\mu) = NH(\mu) - |E|(2H(\mu) - H(q_{12})) = |E|H(q_{12}) + (N-2|E|)H(\mu)$. Tree ($N=5$, $|E| = 4$): concave, max at $\mu = 0.5$. Complete graph $K_5$ ($|E| = 10$): $10H(q_{12}) - 15H(\mu)$, non-concave with two global maxima ($\alpha = 0.1$, Fig. 16.1).
- *Wrong feasible set too*: (16.5) admits pseudo-marginals that no joint realizes (3-cycle). So on loopy graphs Bethe errs in both the entropy and the constraint set.

Note (errata): (16.5b) in the notes is printed as $\sum_{x_k}q_{jk}(x_k,x_k) = q_j(x_j)$; it should be $q_{jk}(x_j,x_k)$.

## Variants and scaling up

- Message normalization ($\propto$) is free: absorbed by $\lambda_j$.
- The template generates new algorithms: change the entropy approximation or the constraint set, re-derive the Lagrangian stationarity, read off message updates (the lecture's "new avenues").
- **vs naive mean field**: MF = exact entropy on a restricted (inner) family ⇒ guaranteed lower bound, non-concave via the energy; Bethe = full local (outer) constraint set + approximate entropy ⇒ no bound in general, exact on trees, non-concave via the entropy ([[naive-mean-field]]).
- Notation: lec13 writes messages $m_{i\to j}$ with potentials $\psi$; lec16 writes $M_{k\mapsto j}$ with $e^{F_j}$, $e^{F_{jk}}$ ([[sum-product-trees]]).

## Recognition

- "Show sum-product is a Lagrangian method" / "derive BP from an optimization problem".
- Loopy BP questions: do fixed points exist (yes), are they unique (not necessarily — Bethe entropy non-concave), what are the beliefs (pseudo-marginals), why can it fail.
- An objective with $\sum H(q_j) - \sum I(q_{jk})$ on a graph with cycles.
- Comparing BP with mean field: inner vs outer, exact vs approximate entropy.

## Applications

- Tree variational problem in local form (16.4)–(16.5) (sources/6.7810/lec16-bethe-sum-product.pdf#p1, #p2).
- Messages = exponentiated multipliers: partial Lagrangian, (16.7a), (16.7b), message equation (sources/6.7810/lec16-bethe-sum-product.pdf#p3, #p4).
- Loopy BP: existence and non-uniqueness of fixed points from the unchanged derivation (sources/6.7810/lec16-bethe-sum-product.pdf#p4, #p5).
- Bethe entropy tree vs complete-graph example, Fig. 16.1 (sources/6.7810/lec16-bethe-sum-product.pdf#p5, #p6).
- Pseudo-marginals as BVP feasible points (sources/6.7810/lec16-bethe-sum-product.pdf#p7).
- Loopy BP in turbo codes / LDPC decoding (sources/6.7810/lec16-bethe-sum-product.pdf#p4).

## Facets

- statement
- derivation
- recognition
- applications
- tree-case-exact
- partial-lagrangian-setup
- positivity-from-entropy-barrier
- messages-are-exp-multipliers
- edge-marginal-cancellation-step
- loopy-fixed-point-existence
- bethe-entropy-non-concave
- bethe-entropy-example-tree-vs-complete
- pseudo-marginal-feasible-set
- bethe-vs-mean-field-inner-outer

## Miss notes

<!-- lg.py and Claude append short notes here about what went wrong in reviews. -->
