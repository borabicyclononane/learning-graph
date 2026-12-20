---
id: constraint-qualifications
title: Constraint qualifications: when the linearization captures the tangent cone
areas: [6.7220]
prereqs: [tangent-normal-cone-optimality, convex-function-characterizations]
confusable: [kkt-conditions]
shares_idea: [lagrangian-duality, value-function-perturbation, interior-point-barrier, implicit-differentiation]
sources: [sources/6.7220/lec05-constraint-qualifications.pdf#p2, sources/6.7220/lec05-constraint-qualifications.pdf#p3, sources/6.7220/lec05-constraint-qualifications.pdf#p4, sources/6.7220/lec05-constraint-qualifications.pdf#p5, sources/6.7220/lec05-constraint-qualifications.pdf#p6, sources/6.7220/lec05-constraint-qualifications.pdf#p7, sources/6.7220/lec05-constraint-qualifications.pdf#p8, sources/6.7220/lec06-polar-cone-farkas-and-kkt.pdf#p5, sources/6.7220/lec06-polar-cone-farkas-and-kkt.pdf#p6, sources/6.7220/rec03.pdf#p2, sources/6.7220/rec03.pdf#p3, sources/6.7220/rec03-sol.pdf#p3, sources/6.7220/rec03-sol.pdf#p4, sources/6.7220/rec03-sol.pdf#p5, sources/6.7220/rec04-sol.pdf#p1, sources/6.7220/rec04-sol.pdf#p2, sources/6.7220/pset2.pdf#p2, sources/6.7220/pset2-sol.pdf#p4, sources/6.7220/pset2-sol.pdf#p5, sources/6.7220/pset2-sol.pdf#p6, sources/6.7220/pset2-sol.pdf#p7, sources/6.7220/pset2-sol.pdf#p8, sources/6.7220/lec12-midterm-review.pdf#p18, sources/6.7220/lec12-midterm-review.pdf#p19, sources/6.7220/lec08-saddle-points-strong-duality-and-duality-tower.pdf#p5, sources/6.7220/lec10-value-function-subdifferential-and-strong-duality.pdf#p7, sources/6.7220/lec10-value-function-subdifferential-and-strong-duality.pdf#p8, sources/6.7220/pset3-sol.pdf#p8, sources/18.335/course-pages.txt#L923, sources/18.335/github-spring19/notes/licq.pptx]
---

## Statement

The move: the tangent cone $T_\Omega(x^*)$ is hard to compute. To replace it by its **linearization**
$$F_\Omega(x^*)=\{d:\langle\nabla g_i(x^*),d\rangle\le0\ (i\in I(x^*)),\ \langle\nabla h_j(x^*),d\rangle=0\ (j\in[p])\},$$
with $I(x^*)=\{i:g_i(x^*)=0\}$ the active set, check a **constraint qualification** (CQ). Always $T_\Omega\subseteq F_\Omega$; a CQ gives equality (Abadie).

Definitions (inequality-only $\Omega=\{g_i\le0\}$, lec05 Def 4.2-4.4, 4.11):
- **Abadie**: $T_\Omega(x)=F_\Omega(x)$.
- **LICQ**: the active gradients $\{\nabla g_i(x^*)\}_{i\in I(x^*)}$ are linearly independent.
- **MFCQ**: some $d$ has $\langle\nabla g_i(x^*),d\rangle<0$ for all $i\in I(x^*)$ (so $F_\Omega$ has an interior point).
- **Slater** (convex $g_i$): some $x_s$ has $g_i(x_s)<0$ for all $i$.

$$\boxed{\text{LICQ}\Rightarrow\text{MFCQ}\Rightarrow\text{Abadie }(T_\Omega=F_\Omega),\qquad \text{Slater (convex } g_i)\Rightarrow\text{MFCQ at every feasible point}}$$
and linear constraints need no CQ at all: for $\Omega=\{Ax\le b\}$, $T=F$ everywhere (lec06 Ex 4.2).

Read it as: a CQ says the *algebraic description* of $\Omega$ is stable near $x^*$, so the first-order picture of the constraints matches the true local geometry. LICQ and MFCQ are local (checked at each candidate); Slater is global (one strictly feasible point serves every feasible point).

## Why it works

1. **$T\subseteq F$ always** (lec05 Lemma 3.7). For $d=\lim(x^k-x)/t_k$ and active $i$: $0\ge g_i(x^k)=\langle\nabla g_i(x),x^k-x\rangle+r_i(x^k)\|x^k-x\|$ since $g_i(x)=0$. Divide by $t_k$ and let $k\to\infty$: $\langle\nabla g_i(x),d\rangle\le0$.
2. **LICQ ⇒ MFCQ** (lec05 Thm 4.9). Stack the $k$ active gradients as the rows of $G\in\mathbb R^{k\times n}$. Independent rows make $d\mapsto Gd$ surjective onto $\mathbb R^k$, so $Gd=-\mathbf 1$ has a solution.
3. **MFCQ ⇒ Abadie** (lec05 (17)-(20)). Let $d^*$ be the MFCQ direction and $d\in F$. Set $d^k=t_kd^*+(1-t_k)d$ and $x^k=x^*+\tau_kd^k$. For active $i$:
   $$g_i(x^k)=\tau_k\Big((1-t_k)\underbrace{\langle\nabla g_i(x^*),d\rangle}_{\le0}+t_k\underbrace{\langle\nabla g_i(x^*),d^*\rangle}_{<0}+r_i(x^k)\|d^k\|\Big).$$
   For fixed $t_k>0$ the bracket's first two terms are strictly negative, so a small enough $\tau_k$ makes $r_i$ small and $g_i(x^k)<0$. Inactive constraints stay negative by continuity. Take $t_k=1/k$ and $\tau_k=\min(1/k,\tau_k(1/k))$: then $x^k\in\Omega$, $d^k\to d$, so $d\in T$.
4. **Slater ⇒ MFCQ** (lec05 Thm 4.14). For active $i$, the gradient inequality gives $\langle\nabla g_i(x),x_s-x\rangle\le g_i(x_s)-g_i(x)=g_i(x_s)<0$. So $d=x_s-x$ works at every feasible $x$. Convexity of $g_i$ is what makes the strict feasibility at a far-away point visible locally (interior property of convex sets, lec05 Prop 4.13).
5. **Why some CQ is needed: representation instability** (lec05 Ex 3.8). Two touching disks $(x_1\mp1)^2+x_2^2\le1$ meet only at $0$, so $T=\{0\}$, but $\nabla g_{1,2}(0)=(\mp2,0)$ gives $F=\{d_1=0\}$. Every CQ fails. The set is fine; its description is not: perturbing one radius makes the set empty or infinite.

## Variants and scaling up

- **Equality constraints** (pset2 P2). Writing $h=0$ as $h\le0,-h\le0$ makes MFCQ impossible ($\nabla h^\top d<0$ and $-\nabla h^\top d<0$). Instead require $\nabla h_j^\top d=0$, so $F$ has empty interior whenever $p\ge1$. General MFCQ: the $\nabla h_j(x^*)$ are linearly independent **and** some $d$ has $\nabla h_j^\top d=0$, $\nabla g_i^\top d<0$ for active $i$. Without independence it fails: $h_1=x$, $h_2=x+y^2$ gives $T=\{0\}\ne F=$ the $y$-axis although such a $d=(0,1)$ exists.
- **Equality CQ proofs.** LICQ ⇒ MFCQ (solve $Gd=(0,\dots,0,-1,\dots,-1)$); Slater ⇒ MFCQ for affine $h_j=a_j^\top x-b_j$ with independent $a_j$; MFCQ ⇒ Abadie when the equalities are affine (the same construction keeps $a_j^\top x^k=b_j$ exactly) (pset2-sol P2.5-2.7). For **nonlinear** equalities MFCQ ⇒ Abadie is only asserted (pset2 P3.2b); the standard proof uses the implicit function theorem to bend the sequence back onto $\{h=0\}$ (optional depth: Nocedal-Wright Lemma 12.2), which is why this concept shares an idea with [[implicit-differentiation]].
- **Reverse implications fail** (lec05 Remark 4.10(2)). Abadie without MFCQ: pset2 P1.4 below. MFCQ without LICQ: three lines through $0$ with dependent gradients (rec03 Ex 3.4). And $\mathrm{int}\,F\ne\emptyset$ does not imply MFCQ (lec05 Ex 4.6). Filled in (taught directly): $g(x)=\|x\|^2\le0$ at $0$ has $\nabla g=0$, so $F=\mathbb R^n$ but no $d$ has $\langle0,d\rangle<0$; also $T=\{0\}\ne F$, so Abadie fails too.
- **Slater for nonconvex constraints is useless** (lec05 Remark 4.15): pset2 P1 has a strictly feasible point but MFCQ fails at $0$, because $g_1=-x-y^2$ is not convex.
- **Duality meaning of Slater** (lec10 §4): $g(\hat x)<0$ puts $0$ in the interior of the domain of the value function, which gives zero duality gap and a dual optimum ([[value-function-perturbation]]). Without it multipliers can fail to exist: $\min\{x:x^2\le0\}$ has no finite multiplier (lec08 Ex 3.1), and $e^{-x}$ s.t. $x^2/y\le0$ has a duality gap (pset3 P3) ([[lagrangian-duality]]).
- **Interior-point methods** need a strictly feasible start: Slater is exactly the hypothesis that the barrier's domain is nonempty ([[interior-point-barrier]]).

## Recognition

- About to write KKT as a necessary condition at a candidate: first ask which CQ holds there. Linear constraints: none needed. Convex with a strictly feasible point: Slater. Otherwise compute active gradients and check LICQ, then MFCQ.
- A feasible set that is a single point, a cusp, or tangent curves: expect every CQ to fail and $F\supsetneq T$.
- Equality constraints in the mix: use the equality version of MFCQ (independence + $\nabla h^\top d=0$).
- "KKT must hold at the optimum" in a nonconvex problem: LICQ at that point is the usual justification (18.335's slide states exactly this).

## Applications

- **Two touching disks** (lec05 Ex 3.8, 4.8): $F=\{d_1=0\}\ne T=\{0\}$; MFCQ fails since $F$ has no interior (sources/6.7220/lec05-constraint-qualifications.pdf#p4, sources/6.7220/lec05-constraint-qualifications.pdf#p5, sources/6.7220/lec05-constraint-qualifications.pdf#p6); [rec] rec03-sol Ex 3.3 (official solution, sources/6.7220/rec03-sol.pdf#p4).
- **Quarter disk at $(-\sqrt2,0)$** (lec05 Ex 3.2, 4.7): active set $\{1,2\}$, $\nabla g_1=(-2\sqrt2,0)$, $\nabla g_2=(0,-1)$ independent, so LICQ; $T=F=\{d_1\ge0,d_2\ge0\}$ (sources/6.7220/lec05-constraint-qualifications.pdf#p3, sources/6.7220/lec05-constraint-qualifications.pdf#p6); [rec] rec03-sol Ex 3.2 (sources/6.7220/rec03-sol.pdf#p3, sources/6.7220/rec03-sol.pdf#p4).
- **[rec] MFCQ without LICQ** (rec03 Ex 3.4, official solution): three constraints through $0$ with $2\nabla g_1+\nabla g_2-3\nabla g_3=0$ and MFCQ direction $d=(-1,0)$ (sources/6.7220/rec03-sol.pdf#p5).
- **[pset] pset2 P1.4** (official solution): at $0$ for $\{-x-y^2\le0,\ x\le0\}$, $\nabla g_1=-\nabla g_2$, so LICQ and MFCQ fail, yet Abadie holds ($T=F=$ the $y$-axis). A strictly feasible point $(-1,2)$ exists but does not help: the set is not convex (sources/6.7220/pset2-sol.pdf#p4).
- **[pset] pset2 P2, CQs with equalities** (30 pt, official solution): all items above, including LICQ ⇒ MFCQ, Slater ⇒ MFCQ, MFCQ ⇒ Abadie with affine equalities (sources/6.7220/pset2-sol.pdf#p5, sources/6.7220/pset2-sol.pdf#p6, sources/6.7220/pset2-sol.pdf#p7, sources/6.7220/pset2-sol.pdf#p8).
- **[rec] Interior property and Slater ⇒ MFCQ** (rec04 Ex 1.3, 1.5, official solution): $(x,y]\subseteq\mathrm{int}\,S$ for $y\in\mathrm{int}\,S$ via the scaled ball $B(x(\lambda),\lambda\epsilon)$ (sources/6.7220/rec04-sol.pdf#p1, sources/6.7220/rec04-sol.pdf#p2; lec05 Prop 4.13, sources/6.7220/lec05-constraint-qualifications.pdf#p8).
- **Linear constraints need no CQ** (lec06 Ex 4.2, sources/6.7220/lec06-polar-cone-farkas-and-kkt.pdf#p5); used in midterm P2.3 to make KKT necessary ([[kkt-conditions]]).
- **Slater for convex KKT necessity** (lec06 Prop 4.6, Thm 4.7, sources/6.7220/lec06-polar-cone-farkas-and-kkt.pdf#p6); review slides (sources/6.7220/lec12-midterm-review.pdf#p18, sources/6.7220/lec12-midterm-review.pdf#p19).
- **Slater failure ⇒ no multiplier / duality gap**: $\min\{x:x^2\le0\}$ (sources/6.7220/lec08-saddle-points-strong-duality-and-duality-tower.pdf#p5) and pset3 P3 (sources/6.7220/pset3-sol.pdf#p8); Slater as $0\in\mathrm{int}\,\mathrm{dom}\,\phi$ (sources/6.7220/lec10-value-function-subdifferential-and-strong-duality.pdf#p7, sources/6.7220/lec10-value-function-subdifferential-and-strong-duality.pdf#p8).
- **18.335 (cross-course)**: KKT holds at a local optimum under LICQ even without strong duality; Slater (affine constraints may hold with equality) for convex problems; a cusp of two constraints as the picture of LICQ failing (18.335 Lecture 29 summary, sources/18.335/course-pages.txt#L923; one-slide summary by S. G. Johnson, sources/18.335/github-spring19/notes/licq.pptx).

Note (errata): lec05 Prop 4.5 (as updated Feb 21) proves only MFCQ ⇒ $\mathrm{int}\,F\ne\emptyset$; the converse is false (example above). lec05 Remark 4.10(1)'s "MFCQ ⇒ $\Omega$ has nonempty interior" holds for inequality-only sets only. pset2-sol P2.1 writes "$\nabla h_i(x^*)<0$" for $\nabla h_i(x^*)^\top d<0$ (p5); P2.5(b) writes $b\in\mathbb R^k$ for $\mathbb R^{k+p}$ (p6); (27)-(28) drop the $\nabla$ (p7). pset2-sol P1.4(c) says Slater "does not hold because the problem is nonconvex"; more precisely, a strictly feasible point exists, but the Slater ⇒ MFCQ implication needs convex $g_i$. rec03 is dated Feb 13 but covers lec05.

## Facets

- statement
- derivation
- recognition
- applications
- active-set
- linearized-cone
- T-subset-F
- abadie
- licq
- mfcq
- mfcq-means-F-has-interior
- mfcq-implies-abadie-construction
- licq-implies-mfcq-surjectivity
- slater-implies-mfcq
- slater-is-a-global-cq
- linear-constraints-need-no-cq
- equality-constraints-version
- reverse-implications-fail
- representation-instability
- interior-property-convex-sets

## Miss notes

<!-- lg.py and Claude append short notes here about what went wrong in reviews. -->
