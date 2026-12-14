---
id: naive-mean-field
title: Naive mean field
areas: [6.7810]
prereqs: [variational-representation-logz, clique-factorization-mrf, lagrangian-derivation]
confusable: [gibbs-sampling, bethe-sum-product]
shares_idea: [lagrangian-derivation, spectral-contraction, gibbs-sampling]
sources: [sources/6.7810/lec15-variational-mean-field.pdf#p4, sources/6.7810/lec15-variational-mean-field.pdf#p5, sources/6.7810/lec15-variational-mean-field.pdf#p6, sources/6.7810/lec15-variational-mean-field.pdf#p7, sources/6.7810/lec15-variational-mean-field.pdf#p8, sources/6.7810/rec09.pdf#p2, sources/6.7810/rec09.pdf#p3, sources/6.7810/rec09.pdf#p4, sources/6.7810/rec09.pdf#p5, sources/6.7810/rec09.pdf#p6, sources/6.7810/rec09.pdf#p7]
---

## Statement

Algorithm (computes a lower bound on $\log Z$ and approximate node marginals). Pairwise MRF $F(x;\theta) = \sum_{j=1}^NF_j(x_j;\theta) + \sum_{(j,k)\in E}F_{jk}(x_j,x_k;\theta)$ (15.8). Restrict the variational principle to product distributions $q_{\text{prod}} = \prod_jq_j(x_j)$:
$$\log Z(\theta)\ \ge\ \max_{q_{\text{prod}}}\underbrace{\Big\{\sum_j\mathbb E_{q_j}[F_j(X_j;\theta)] + \sum_{(j,k)\in E}\mathbb E_{q_jq_k}[F_{jk}(X_j,X_k;\theta)] + \sum_jH(q_j)\Big\}}_{G(q_1,\dots,q_N)}\qquad(15.9)$$
and attack it by block coordinate ascent (15.10): cycle (fixed or random order) over nodes, replacing $q_j$ by
$$q_j'(x) = \frac{\exp\big(F_j(x) + \sum_{k\in N(j)}\mathbb E_{q_k}[F_{jk}(x,X_k)]\big)}{\sum_{y\in\mathcal X_j}\exp\big(F_j(y) + \sum_{k\in N(j)}\mathbb E_{q_k}[F_{jk}(y,X_k)]\big)}.$$

**Ising, spins $x_j\in\{-1,+1\}$** (rec09): $F = \sum_j\theta_jx_j + \sum_E\theta_{jk}x_jx_k$, $m_j = \mathbb E_{q_j}[x_j]$, $q_j(\pm1) = \frac{1\pm m_j}{2}$:
$$G(m) = \sum_j\theta_jm_j + \sum_E\theta_{jk}m_jm_k + \sum_js(m_j),\quad s(m) = -\tfrac{1+m}{2}\log\tfrac{1+m}{2} - \tfrac{1-m}{2}\log\tfrac{1-m}{2},$$
$$\boxed{m_j = \tanh\Big(\theta_j + \sum_{k\in N(j)}\theta_{jk}m_k\Big)}$$
(Lecture version $x_j\in\{0,1\}$, $\mu_j = q_j(X_j=1)$: maximize $\sum_j\theta_j\mu_j + \sum_E\theta_{jk}\mu_j\mu_k + \sum_jH(\mu_j)$ (15.11b); the update is $\mu_j = \sigma(\theta_j + \sum_k\theta_{jk}\mu_k)$, the logistic sigmoid of the same local field.)

Read it as: pretend the nodes are independent; then each node sees its neighbours only through their **means** and responds like a single spin in the averaged local field.

## Why it works

- **Bound**: restriction of [[variational-representation-logz]] to a subset ⇒ lower bound (15.7).
- **Tractable entropy**: $H(\prod_jq_j) = \sum_jH(q_j)$ — cost $\sum_j|\mathcal X_j|$ instead of exponential.
- **Tractable energy**: linearity of expectation + independence: $\mathbb E_{q_{\text{prod}}}[F_{jk}]$ only needs $q_jq_k$; for Ising $\mathbb E[x_jx_k] = m_jm_k$.
- **Update by a Lagrangian** ([[lagrangian-derivation]]): with others fixed, $L(q_j,\lambda) = G(q) + \lambda(\sum_xq_j(x) - 1)$,
$$\frac{\partial L}{\partial q_j(x)} = F_j(x) + \sum_{k\in N(j)}\mathbb E_{q_k}[F_{jk}(x,X_k)] - \log q_j(x) - 1 + \lambda = 0\ \Rightarrow\ q_j'\propto\exp(\cdot).$$
Since $q_j'(x)\in(0,1)$, the dropped nonnegativity constraints are inactive: this is the constrained maximizer. Each block step can only increase $G$.
- **Ising tanh**: $s'(m) = \frac12\log\frac{1-m}{1+m} = -\operatorname{arctanh}m$, so $\partial G/\partial m_j = \theta_j + \sum_k\theta_{jk}m_k - \operatorname{arctanh}m_j = 0$; $\partial^2G/\partial m_j^2 = -1/(1-m_j^2) < 0$, so the one-coordinate problem is strictly concave and its maximizer is the tanh.
- **Not jointly concave**: $\sum_jH(\mu_j)$ is concave but $\sum_E\theta_{jk}\mu_j\mu_k$ is an indefinite quadratic in general. So coordinate ascent can stop at a local maximum (weaker bound) and there can be multiple fixed points (physics: spontaneous symmetry breaking).
- **Uniqueness by contraction** (rec09 Prop 4.1; [[spectral-contraction]] has the same "contraction ⇒ unique fixed point + geometric convergence" shape): $J_{jk} = \theta_{jk}$ on edges, $J_{jj} = 0$, $T_j(m) = \tanh(\theta_j + \sum_kJ_{jk}m_k)$. Since $|\tanh'|\le 1$, $|T_j(m) - T_j(\tilde m)|\le\sum_k|J_{jk}||m_k - \tilde m_k|$, so $\|T(m) - T(\tilde m)\|_\infty\le\|J\|_\infty\|m - \tilde m\|_\infty$. If $c = \|J\|_\infty = \max_j\sum_k|J_{jk}| < 1$, Banach gives a unique fixed point (= unique global max of $G$) and $\|m^{(t)} - m^\star\|_\infty\le c^t\|m^{(0)} - m^\star\|_\infty$ for the parallel iteration.

Note (errata): rec09 states Prop 4.1 with $\|J\|_\infty\le 1$ but only proves the strict case $c<1$ (the proof says so); the error bound needs $c<1$.

## Variants and scaling up

- **Structured mean field** (§15.4.2): $\tilde{\mathcal Q}$ = distributions Markov on a spanning subtree $T\subseteq G$, $q = \prod_jq_j\prod_{(j,k)\in E(T)}\frac{q_{jk}}{q_jq_k}$. Better bound; entropy via the tree formula ([[tree-reparameterization]]); tree edges' energies are local; each non-tree edge $(j,k)\in E(T^c)$ needs $\mathbb E_q[F_{jk}]$, a "tree plus single cycle" computation.
- **Exact means vs mean field** (rec09 §3): exact $\mu_j = \mathbb E_p[\tanh(\theta_j + \sum_k\theta_{jk}x_k)]$ (tower rule on the single-site conditional) vs MF $m_j = \tanh(\theta_j + \sum_k\theta_{jk}m_k)$: MF pushes the expectation inside the nonlinearity. They agree to first order when local fields are small ($\tanh a\approx a$ gives the same linear system); a small *average* field is not enough (large fields can cancel on average).
- **vs Gibbs sampling** (rec09 §5): same local field; Gibbs draws a random spin from current neighbouring *spins*, MF deterministically uses current neighbouring *means* ([[gibbs-sampling]]).
- **vs Bethe**: MF is inner (exact entropy, restricted set, valid bound); Bethe is outer (approximate entropy, local constraint set, exact on trees) ([[bethe-sum-product]]).

## Recognition

- "Derive the mean-field / coordinate-ascent updates": per-node Lagrangian, answer $q_j\propto\exp(\text{own potential} + \text{neighbour potentials averaged under }q_k)$.
- Ising with $\pm1$ spins ⇒ tanh of the local field; $\{0,1\}$ spins ⇒ sigmoid.
- "Can MF have several solutions?" ⇒ look at the indefinite quadratic; "show the fixed point is unique" ⇒ contraction in $\|\cdot\|_\infty$ with $\|J\|_\infty<1$.
- An update rule that looks like Gibbs but uses means: that's MF.
- Need a cheap guaranteed lower bound on $\log Z$.

## Applications

- General naive MF bound (15.9) and update via Lagrangian (sources/6.7810/lec15-variational-mean-field.pdf#p4, #p5, #p6).
- Ising MF in $\{0,1\}$ form, non-concavity and multiple solutions (sources/6.7810/lec15-variational-mean-field.pdf#p6, #p7).
- Structured (tree) mean field (sources/6.7810/lec15-variational-mean-field.pdf#p7, #p8).
- rec09 Ex 2.1: Ising MF in $\pm1$ form — objective, stationarity via $s'(m) = -\operatorname{arctanh}m$, coordinate update (sources/6.7810/rec09.pdf#p2, #p3, #p4).
- rec09 §3: exact-means equation vs MF equation, small-field linearization (sources/6.7810/rec09.pdf#p4, #p5).
- rec09 Prop 4.1: unique fixed point and geometric convergence via contraction (sources/6.7810/rec09.pdf#p6).
- rec09 §5: Gibbs update vs MF update (sources/6.7810/rec09.pdf#p6, #p7).

## Facets

- statement
- derivation
- recognition
- applications
- product-entropy-additive
- coordinate-update-lagrangian
- ising-tanh-fixed-point
- arctanh-entropy-derivative
- non-concavity-multiple-fixed-points
- contraction-uniqueness-condition
- exact-means-vs-mean-field
- mean-field-vs-gibbs-sampling
- structured-mean-field-tree

## Miss notes

<!-- lg.py and Claude append short notes here about what went wrong in reviews. -->
