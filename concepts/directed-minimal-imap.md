---
id: directed-minimal-imap
title: Directed minimal I-map construction
areas: [6.7810]
prereqs: [imap-pmap, dag-factorization]
confusable: [undirected-minimal-imap]
shares_idea: [chordalization]
sources: [sources/6.7810/lec04-model-relationships-expfam.pdf#p5]
---

## Statement

Fix an ordering $1,\dots,N$. Write the chain rule $p = \prod_i p_{x_i|x_{1..i-1}}$ (the complete DAG in this order). For each $i$, choose the smallest $\pi_i\subseteq\{1,\dots,i-1\}$ with
$$x_i\perp\!\!\!\perp x_{\{1,\dots,i-1\}\setminus\pi_i}\mid x_{\pi_i}.$$
The resulting DAG is a directed minimal I-map. **Different orderings can give different minimal I-maps**, with different edge counts.

## Why it works

I-map: by construction $p = \prod_i p_{x_i|x_{\pi_i}}$, so $p$ factorizes over the DAG ([[dag-factorization]]). Minimal: removing any parent of $i$ would assert a CI $p$ does not satisfy ($\pi_i$ was smallest).

## Variants and scaling up

- Applied to the CI list of an undirected graph (instead of a distribution), this converts MRF → DAG; the result is chordal ([[chordalization]]).
- Good orderings follow causal/topological structure; bad ones produce dense graphs.
- Contrast [[undirected-minimal-imap]]: order-free and unique.

## Recognition

- "Construct a DAG representing $p$ given these CIs / this ordering" → chain rule + prune.
- "Is the minimal I-map unique?" → directed: no, depends on ordering.

## Applications

- Example 4.4: 4-cycle MRF $f_1(x,w)f_2(w,y)f_3(y,z)f_4(z,x)$; order $w,x,y,z$ uses $w\perp\!\!\!\perp z\mid\{x,y\}$ to get $p_{z|y,x}$; order $x,w,z,y$ uses $x\perp\!\!\!\perp y\mid\{z,w\}$ to get $p_{y|z,w}$ — two different minimal I-maps, each with a chord (sources/6.7810/lec04-model-relationships-expfam.pdf#p5).
- Converting undirected to directed models (sources/6.7810/lec04-model-relationships-expfam.pdf#p10).
- rec01 Ex 2.1: $z=\min(x,y)$ with $x,y$ i.i.d. uniform on $\{0,1,2\}$. Order $x,y,z$: $x\perp\!\!\!\perp y$ drops the $x$–$y$ edge, giving the v-structure $x\to z\leftarrow y$; it captures $x\perp\!\!\!\perp y$, which the minimal UGM (triangle) cannot (sources/6.7810/rec01.pdf#p2).
- rec02 recap: undirected → directed is the greedy procedure run on the CIs of the undirected model (equivalently, chordalization); a distribution can have many minimal I-maps (sources/6.7810/rec02.pdf#p1).

## Facets

- statement
- derivation
- recognition
- applications
- chain-rule-then-prune
- order-dependence
- example-4-4-four-cycle

## Miss notes

<!-- lg.py and Claude append short notes here about what went wrong in reviews. -->
