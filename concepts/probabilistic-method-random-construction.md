---
id: probabilistic-method-random-construction
title: Probabilistic method: random construction, expectation, volume counting
areas: [6.7720]
prereqs: [entropy-kl-mi, union-bound-epsilon-net, chernoff-mgf-method]
confusable: [second-moment-method]
shares_idea: [second-moment-method, local-lemma, union-bound-epsilon-net]
sources: [sources/6.7720/lec04.pdf#p2, sources/6.7720/lec05.pdf#p2, sources/6.7720/lec05.pdf#p3, sources/6.7720/lec05.pdf#p4, sources/6.7720/lec05.pdf#p5, sources/6.7720/lec12.pdf#p1]
---

Target level 2. Builds on: [[entropy-kl-mi]] ($H(p)$ as the log-volume of a Hamming ball), [[union-bound-epsilon-net]] (union over competing codewords), [[chernoff-mgf-method]] (concentration of the noise weight).

## Statement

The move: to prove something exists, **choose it at random and show the failure probability (or the expected defect) is small**; to prove nothing exists, count (volume) and compare with the total space. Averaging argument: if $\mathbb{E}_{Enc}\,\mathbb{E}_m[\mathrm{err}]\le\eta$, some fixed encoder has average error $\le\eta$; then discard the worst half of messages (expurgation: by Markov at least half have error $\le2\eta$, and dropping them costs one bit of rate; lec05 p5 sets this up, the closing lines are cut off in Aryan's copy, so this step is taught directly) to get a worst-case guarantee.

$$\boxed{\text{BSC}_p:\ r<1-H(p)\Rightarrow\exists\text{ code with }\max_m\Pr[\text{err}]=o(1);\quad r>1-H(p)\Rightarrow\text{every code has }\max_m\Pr[\text{err}]\ge1-o(1)}\qquad(\text{Shannon, Thm 1.1})$$

Read it as: $1-H(p)$ is the exponent bookkeeping: the noise puts the received word in a Hamming ball of volume $2^{H(p)n}$, so $2^n/2^{H(p)n}=2^{(1-H(p))n}$ messages can have disjoint balls.

## Why it works

Volume of a Hamming ball: $\sum_{k\le pn}\binom nk\le2^{H(p)n}$ for $p\le\frac12$ (from $1\ge\sum_k\binom nkp^k(1-p)^{n-k}\ge2^{-H(p)n}\sum_{k\le pn}\binom nk$).

**Converse (volume).** A message with success probability $\ge\epsilon$ has $\ge2^{(H(p)-o(1))n}$ decoding preimages (the channel lands in the typical shell of weight $\approx pn$ by the weak law of large numbers, and those $\ge\frac\epsilon2$ typical outputs must decode to $m$); preimages partition $\{0,1\}^n$, so $2^k\cdot2^{(H(p)-o(1))n}\le2^n$.

**Achievability.** Random $\mathrm{Enc}$ (independent uniform codewords), nearest-codeword decoder. Error needs either noise weight $>t=(p+\delta)n$ (probability $\epsilon(n)$ by the weak law) or some $m'\ne m$ with $d_H(\mathrm{BSC}(\mathrm{Enc}(m)),\mathrm{Enc}(m'))\le t$. Union bound over $m'$, swap expectations so the received word is fixed and $\mathrm{Enc}(m')$ is uniform: each term is $\Pr[\text{uniform word within }t\text{ of a fixed word}]\le2^{(H(p+\delta)-1)n}=2^{(H(p)-1+o(1))n}$ as $\delta=\delta(n)\to0$, so total $\le\epsilon(n)+2^{k}2^{(H(p)-1+o(1))n}=o(1)$ for $k=rn$, $r<1-H(p)$.

## Variants and scaling up

- General channels: replace $1-H(p)$ by capacity; Chernoff bounds give the quantitative $o(1)$ (remark in lec05).
- Expectation version: a uniformly random assignment satisfies $7/8$ of the clauses of any 3-uniform formula, so some assignment does (and conditional expectations derandomise it).
- When events are dependent and rare, [[local-lemma]] is the sharper "existence" tool; when existence needs variance control, [[second-moment-method]].

## Recognition

- "Show a code/colouring/graph with property P exists": random object plus linearity of expectation or union bound.
- "Show no object beyond size X": counting over a partition of the space.
- Average-to-worst-case upgrade needed: expurgation / Markov on the error distribution.

## Applications

- Shannon's noisy coding theorem: sources/6.7720/lec05.pdf#p2, sources/6.7720/lec05.pdf#p3, sources/6.7720/lec05.pdf#p4, sources/6.7720/lec05.pdf#p5. Worked example: $p=0.11$ gives $H(p)\approx0.5$ so rates below about $0.5$ are achievable.
- Max-3SAT $\ge7m/8$: sources/6.7720/lec04.pdf#p2.
- Ramsey lower bound $m\ge2^{k/2}$ from clique number $\approx2\log_2n$: sources/6.7720/lec12.pdf#p1.

Note (errata): lec05 p4 writes the per-codeword bound as $2^{(H(p)-1+\delta(n))n}$; the ball has radius $(p+\delta)n$, so the exponent is $H(p+\delta)-1$, which is $H(p)-1+O(\delta\log\frac1p)$, not $H(p)-1+\delta$. Harmless since $\delta(n)\to0$.

## Facets

- statement
- derivation
- recognition
- applications
- hamming-ball-volume
- typical-shell-wlln
- volume-converse
- random-encoder-ml-decoder
- swap-expectations
- expurgation
- expectation-argument-7-8

## Miss notes

<!-- lg.py and Claude append short notes here about what went wrong in reviews. -->
