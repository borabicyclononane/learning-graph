---
id: janson-inequality
title: Positive correlation and Janson's lower-tail inequality
areas: [6.7720]
prereqs: [chernoff-mgf-method, martingale-concentration]
confusable: [martingale-concentration]
shares_idea: [chernoff-mgf-method, real-stable-polynomials-negative-dependence, second-moment-method]
sources: [sources/6.7720/lec13.pdf#p1, sources/6.7720/lec13.pdf#p2, sources/6.7720/lec13.pdf#p3, sources/6.7720/lec13.pdf#p4]
---

Target level 2. Builds on: [[chernoff-mgf-method]] (bound the MGF of $-X$, optimise $s$) and [[martingale-concentration]] (the McDiarmid baseline it beats).

## Statement

The move: for a count of "all-ones" patterns $X=\sum_{A\in\mathcal F}I_A$ over a product measure on $\{0,1\}^n$, increasing events are positively correlated (**Harris-Kleitman**: $\mathbb{E}[fg]\ge\mathbb{E}f\,\mathbb{E}g$ for increasing $f,g$), and this correlation feeds a Chernoff argument whose error term is the *overlapping* pair mass $\Delta=\sum_{A}\sum_{B:A\cap B\ne\emptyset}\mathbb{E}[I_AI_B]$ (including $B=A$).

$$\boxed{\Pr[X\le\mu-t]\le\exp\!\Big(-\frac{t^2}{2\Delta}\Big),\quad 0\le t\le\mu=\mathbb{E}X}\qquad(\text{Janson, Thm 2.1})$$

Read it as: the lower tail looks as good as a sum of independent terms, with variance proxy $\Delta$ instead of the Lipschitz-sum $\sum c_i^2$, and it exploits that the pieces overlap only a little.

## Why it works

Let $\psi(s)=-\log\mathbb{E}e^{-sX}$. Key claim (Prop 2.2): $\psi'(s)\ge\mu\,e^{-s\Delta/\mu}$. Write $\psi'(s)=\mathbb{E}[Xe^{-sX}]/\mathbb{E}[e^{-sX}]$; for each $A$ split $X=Y_A+Z_A$ (patterns meeting $A$, patterns disjoint from $A$), condition on $x_A\equiv1$ (still a product measure), apply Harris-Kleitman to $e^{-sY_A},e^{-sZ_A}$ (both decreasing, so correlated positively), use independence of $Z_A$ from coordinates in $A$ and $Z_A\le X$ to get $\ge\Pr[I_A=1]\mathbb{E}_{\nu_A}[e^{-sY_A}]\mathbb{E}[e^{-sX}]$, then Jensen twice: $\ge\mu\exp(-\frac s\mu\sum_A\mathbb{E}[I_AY_A])=\mu e^{-s\Delta/\mu}$. Integrate: $\psi(s)\ge\frac{\mu^2}\Delta(1-e^{-s\Delta/\mu})$; Markov with optimal $s$ gives $\exp(-h(-t/\mu)\mu^2/\Delta)$, $h(z)=(1+z)\ln(1+z)-z\ge z^2/2$ on $[-1,0]$.

## Variants and scaling up

- Harris-Kleitman generalises to FKG, Holley, Ahlswede-Daykin four functions (named in lec13 Remark 1; the Holley inequality also appears in [[coupling-method]], pset6).
- Only the **lower** tail: the upper tail can be fatter (a planted clique of size $\Theta(np)$ costs only $e^{-\Theta(n^2p^2\log(1/p))}$).

## Recognition

- Lower-tail (or "no copy appears") bounds for counts of small subgraphs in $G(n,p)$ where McDiarmid is vacuous.
- Statement "conditioned on a monotone event, another monotone quantity only goes up".

## Applications

- **Triangles in $G(n,p)$**: McDiarmid ($n-2$ Lipschitz per edge) is meaningful only for $p\gg n^{-1/3}$; Janson with $\Delta\asymp p^3n^3+p^5n^4$ gives $\exp(-\Theta_\delta(p^3n^3))$ for $p\lesssim n^{-1/2}$ and $\exp(-\Theta_\delta(pn^2))$ above, matching $\Pr[T=0]$: sources/6.7720/lec13.pdf#p2, sources/6.7720/lec13.pdf#p3.
- Conditional statements: $\Pr[\text{Hamiltonian}\mid\text{perfect matching}]\ge\Pr[\text{Hamiltonian}]$: sources/6.7720/lec13.pdf#p1.

Note (errata): lec13 p2 defines $\Delta$ as a sum over $A\cap B=\emptyset$ (checked on the rendered PDF, not an extraction artifact); the proof ($\sum_A\mathbb{E}[I_AY_A]$) and the triangle computation ($p^3$ diagonal term plus $p^5$ terms) need $A\cap B\ne\emptyset$.

## Facets

- statement
- derivation
- recognition
- applications
- harris-kleitman
- increasing-functions-product-measure
- overlap-delta
- y-z-decomposition
- jensen-twice
- lower-tail-only

## Miss notes

<!-- lg.py and Claude append short notes here about what went wrong in reviews. -->
