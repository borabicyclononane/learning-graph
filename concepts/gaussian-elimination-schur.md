---
id: gaussian-elimination-schur
title: "Gaussian models: elimination as Schur complement"
areas: [6.7810]
prereqs: [conditional-independence, undirected-graph-separation]
confusable: []
shares_idea: [variable-elimination, forward-backward-chains, elimination-graph-chordality, exponential-family]
sources: [sources/6.7810/rec02.pdf#p4, sources/6.7810/rec02.pdf#p5, sources/6.7810/rec02.pdf#p6, sources/6.7810/rec02.pdf#p7, sources/6.7810/rec02.pdf#p8, sources/6.7810/rec02.pdf#p9, sources/6.7810/rec02.pdf#p10, sources/6.7810/rec02.pdf#p11, sources/6.7810/rec02.pdf#p12, sources/6.7810/rec02.pdf#p13, sources/6.7810/rec08.pdf#p5, sources/6.7810/lec13-sum-product.pdf#p1]
---

## Statement

The move: for jointly Gaussian variables, **do inference on the parameters, not on densities.** Write the density in information form, then
- **condition** = read off (delete rows/columns, shift $h$);
- **marginalize** (integrate out a block) = complete the square = **Schur complement** = one step of block Gaussian elimination on $J$.

Information form $\mathbf x\sim\mathcal N^{-1}(h,J)$: $p(\mathbf x)\propto\exp(-\frac12\mathbf x^\top J\mathbf x+h^\top\mathbf x)$, $J=\Lambda^{-1}$, $h=J\mu$, normalizer $Z=(2\pi)^{N/2}|J|^{-1/2}\exp(\frac12h^\top J^{-1}h)$ (2b). For $\mathbf x=(\mathbf x_1,\mathbf x_2)$:
$$\mathbf x_1\mid\mathbf x_2=x_2\ \sim\ \mathcal N^{-1}\big(h_1-J_{12}x_2,\ J_{11}\big)\qquad\text{(read off)}$$
$$\boxed{\mathbf x_1\ \sim\ \mathcal N^{-1}\big(h_1-J_{12}J_{22}^{-1}h_2,\ \ J_{11}-J_{12}J_{22}^{-1}J_{21}\big)}\qquad\text{(Schur complement }J/J_{22})$$
Dually in covariance form: marginal = read off ($\mathcal N(\mu_1,\Lambda_{11})$), conditional = Schur complement ($\mathcal N(\mu_1+\Lambda_{12}\Lambda_{22}^{-1}(x_2-\mu_2),\ \Lambda_{11}-\Lambda_{12}\Lambda_{22}^{-1}\Lambda_{21})$).

Structure: $\mathbf x_1\perp\!\!\!\perp\mathbf x_2\iff\Lambda_{12}=0$; $\mathbf x_1\perp\!\!\!\perp\mathbf x_2\mid\mathbf x_3\iff J_{12}=0$. So the undirected graph of a Gaussian is the sparsity pattern of $J$.

Read it as: information form is easy for conditioning, covariance form for marginalizing; each operation that is hard in one form is a Schur complement there.

## Why it works

**Conditioning.** Fix $x_2$ in the exponent: the $x_1$-terms are $-\frac12x_1^\top J_{11}x_1+(h_1-J_{12}x_2)^\top x_1$.

**Marginalizing = completing the square.** $\int\exp(-\frac12x_2^\top J_{22}x_2+\tilde h_2^\top x_2)\,dx_2\propto\exp(+\frac12\tilde h_2^\top J_{22}^{-1}\tilde h_2)$ by (2b), with $\tilde h_2=h_2-J_{21}x_1$. Expanding, $\frac12x_1^\top J_{12}J_{22}^{-1}J_{21}x_1-h_2^\top J_{22}^{-1}J_{21}x_1+$const; adding the $x_1$-only terms gives the boxed $J',h'$.

**Same thing as block Gaussian elimination (rec02 (12)–(16)).** $\begin{psmallmatrix}I&-J_{12}J_{22}^{-1}\\0&I\end{psmallmatrix}J=\begin{psmallmatrix}J'&0\\J_{21}&J_{22}\end{psmallmatrix}$; right-multiply by $\Lambda$ and match the top-left block: $J'=\Lambda_{11}^{-1}$. Apply the same row operation to $J\mu=h$: $J'\mu_1=h_1-J_{12}J_{22}^{-1}h_2=h'$. The covariance-form conditional is the mirror image ($\Lambda'=J_{11}^{-1}$, (21)–(29)).

**Why it is "elimination".** Integrating out one scalar $x_i$ updates only the block of its neighbours $S_i=\{j:J_{ij}\neq0\}$: $J_{S_iS_i}\leftarrow J_{S_iS_i}-J_{S_ii}J_{ii}^{-1}J_{iS_i}$. This is generally dense on $S_i$: the neighbours become a clique, exactly the fill edges of graph elimination ([[elimination-graph-chordality]], [[variable-elimination]] with $\int$ for $\sum$). Elimination orders that add no fill keep $J$ sparse.

**Worked example (scalar pair).** $J=\begin{psmallmatrix}a&b\\b&c\end{psmallmatrix}$. Marginal precision of $x_1$: $a-b^2/c$. Check: $\Lambda=J^{-1}$ has $\Lambda_{11}=c/(ac-b^2)$, and $1/\Lambda_{11}=(ac-b^2)/c=a-b^2/c$. Conditional precision of $x_1$ given $x_2$: just $a$ (always $\ge$ marginal precision: conditioning can only add information).

**Independence.** $\Lambda_{12}=0$ makes the marginal density of $(x_1,x_2)$ split. For CI, $p(x_1,x_2|x_3)$ factors iff no exponent term couples $x_1,x_2$, i.e. $J_{12}=J_{21}^\top=0$.

## Variants and scaling up

- **Gaussian chains / Kalman:** sum-product messages stay Gaussian; each backward step is a Schur complement (integrate out $x_{i+1}$), and combining messages at a node adds precisions: the posterior in rec08 has $\hat V_i^{-1}=V_i^{-1}+A_i^2/S_i$, $\hat\mu_i=\hat V_i(\mu_i/V_i+A_iz/S_i)$: prior information plus the information from $z=A_ix_i+\text{noise}(S_i)$ ([[forward-backward-chains]]).
- **Tridiagonal solves** (a special case listed in lec13): Gaussian elimination on a tridiagonal $J$ along the chain is sum-product on a Gauss–Markov chain; no fill.
- **Conditional marginals** (marginalize $x_3$, then condition): a Schur complement is unavoidable in either form without structure (rec02 §2.3.3); that is what structured inference saves.
- Information form handles singular $\Lambda$ (deterministic linear relations); covariance form doesn't.
- Directed Gaussian models: linear-Gaussian CPDs (mean linear in parents, covariance independent of parents); prune by zeros of $\Lambda$ / regressions. Undirected: zeros of $J$.
- Gaussian MRF is an exponential family with statistics $(x,xx^\top)$ ([[exponential-family]]).
- Conditional mean is the MMSE estimate, affine in $x_2$; the error covariance $\Lambda'$ doesn't depend on $x_2$.

## Recognition

- Continuous variables with linear relations and Gaussian noise; "marginal / conditional / posterior of a Gaussian".
- Need a conditional → information form (read off); need a marginal → covariance form (read off); otherwise expect a Schur complement.
- "Draw the undirected graph of this Gaussian" → zeros of $J$; "which pairs are independent" → zeros of $\Lambda$.
- Integrating $\exp(\text{quadratic})$ over some variables → complete the square, write $J/J_{22}$.
- Linear chain $x_{i+1}=a_ix_i+\epsilon_i$ → messages Gaussian, precisions add.

## Applications

- Marginal in information form: completing the square (8)–(10) and block elimination (11)–(16) (sources/6.7810/rec02.pdf#p6, sources/6.7810/rec02.pdf#p7).
- Conditional in information form (18)–(20), in covariance form via the mirror Schur complement (21)–(29) (sources/6.7810/rec02.pdf#p8, sources/6.7810/rec02.pdf#p9).
- MMSE interpretation and conditional marginals (sources/6.7810/rec02.pdf#p10).
- $\Lambda_{12}=0\iff$ independence; $J_{12}=0\iff$ CI; building directed/undirected Gaussian graphs (sources/6.7810/rec02.pdf#p11, sources/6.7810/rec02.pdf#p12, sources/6.7810/rec02.pdf#p13).
- Rec 8 Ex. 2.1(f): Gaussian chain posterior, precisions add (sources/6.7810/rec08.pdf#p5).
- Kalman filter and tridiagonal solves as sum-product special cases (sources/6.7810/lec13-sum-product.pdf#p1).

Note (errata): rec02 (9) writes $\tilde h_2(x_1)=h_2-x_1J_{12}$ (should be $h_2-J_{21}x_1$), and (10) writes $\phi(x_1)\propto\exp(-\frac12\tilde h_2^\top J_{22}^{-1}\tilde h_2)$; by (2b) the sign is $+\frac12$, which is what produces $J'=J_{11}-J_{12}J_{22}^{-1}J_{21}$. Also rec02 (34) writes $-\sum_ih_i^\top x_i$ in the exponent (should be $+$; irrelevant to the CI argument).

## Facets

- statement
- derivation
- recognition
- applications
- covariance-vs-information-form
- conditional-read-off-information-form
- marginal-schur-complement
- complete-the-square
- block-gaussian-elimination
- conditional-covariance-form-schur
- elimination-fill-on-j
- precision-zero-iff-conditional-independent
- covariance-zero-iff-independent
- precisions-add-gaussian-chain
- mmse-is-conditional-mean

## Miss notes

<!-- lg.py and Claude append short notes here about what went wrong in reviews. -->
