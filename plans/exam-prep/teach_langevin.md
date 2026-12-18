# Teaching sequence: mixing (χ², spectral), Langevin/ULA, W2 coupling, score matching, Tweedie, diffusion

For: Aryan, 6.7810 final. These topics are new to him: lec19 spectral/χ², lec21 LD, lec22 LS, lec23 FB.
He already has: Markov chains, MH, detailed balance, TV coupling (hypercube), ∇log Z = E f, Cramér–Rao, integration by parts in general.
Mode: Socratic. Each unit gives a short framing, one question that makes him derive the key step, follow-ups that narrow it if he is stuck, and then one exam-style application.
Notation follows the notes: p⋆ ∝ e^{−f}, ULA step δ, W^k ~ N(0, I), W_2, s_p = ∇_x log p, D_F, ψ = denoiser, h^{k+1} = reverse drift.
Formulas were checked against lec19/21/22/23 and the concept-file errata. Corrections are flagged with "(errata)".

## How to run it

- Before each unit, ask its one-line **Diagnostic**. If he answers it cleanly in under about 30 s, skip the framing and go straight to (b), or even straight to (e).
- Each "expected time" is the private estimate for the Socratic question. A big miss in either direction is a signal: a much longer time means he is re-deriving something he should be recalling, and a much shorter time means skip ahead.
- Total is about 2–2.5 h if done fully. Order: U1–U2 (mixing), U3–U5 (ULA), U6–U8 (W2 and contraction), U9–U11 (scores and diffusion), U12 (timed capstone, no hints).
- If time runs short, protect U3, U4, U7, U8, U10 and U11. Those six carry the final-practice problems. U5 (MALA) can be done at vocabulary level only.
- Feedback-note points: (1) after U2, before switching to continuous chains; (2) after U8, before switching to scores.

What the practice finals require from this block (this is what the sequence is aiming at):
- FP1 7.1: ULA for a Bayesian posterior; whether you need the covariate law; Hessian and strong-convexity condition.
- FP1 7.2: importance sampling of Z; its variance (which is a χ² quantity); a tree proposal.
- FP1 7.3: a variance-preserving noising chain; invariance of N(0, I); synchronous-coupling W2 contraction; Tweedie for the noised marginal.
- FP2 7.1: W2 under Lipschitz and inverse-Lipschitz maps; triangle inequality; the Gaussian W2 formula with plug-in estimation.

---

## U1. χ² divergence: the L²(π) distance hiding in the spectral proof and in importance sampling

**Diagnostic.** "Define χ²(μ‖π). How does it relate to TV?" If he gives Σ(μ−π)²/π and TV ≤ ½√χ² at once, jump to (e).

**(a) Framing.**
- Definition: χ²(μ‖π) := Σ_x (μ(x) − π(x))²/π(x) = Σ_x μ(x)²/π(x) − 1 = ‖μ/π − 1‖²_{L²(π)}, where ‖g‖²_{L²(π)} = Σ π g².
- The rec12 topic list asks for this definition explicitly ("Recall definitions of: TV distance. χ² divergence"). Lec19 never names it, but it is exactly ‖f^{(0)}‖²_{L²(π)} in the proof of Prop 19.1, with f = μ/π − 1.
- TV is the L¹(π) norm of the same f: 2‖μ − π‖_TV = ‖f‖_{L¹(π)}. Its L² cousin is χ².
- Two facts carry the whole unit: (i) L¹ ≤ L² under a probability measure, so TV ≤ ½√χ²; (ii) a point-mass start has χ²(δ_x‖π) = 1/π(x) − 1 ≤ 1/π_min.

**(b) Socratic question.** "Show ‖μ − π‖_TV ≤ ½ √χ²(μ‖π). Then: what is χ² when μ is a point mass at x?" (expected 2–3 min)

**(c) Expected answer.**
- Write 2TV = Σ_x |μ(x) − π(x)| = Σ_x π(x)|f(x)| with f = μ/π − 1.
- Cauchy–Schwarz on √π · √π|f| gives Σ π|f| ≤ (Σπ)^{1/2}(Σ π f²)^{1/2} = √χ².
- So TV ≤ ½√χ².
- Point mass: Σ μ²/π − 1 = 1/π(x) − 1 ≤ 1/π_min.

**(d) Follow-ups if stuck.**
1. "Factor π out of |μ − π|. What function of x is left?" (This should give f = μ/π − 1.)
2. "You have a sum of π(x)·|f(x)| and you want a sum of π(x)·f(x)². Which inequality trades a first moment for a second moment?"

**(e) Exam-style application (models FP1 7.2(b)).**
Z = Σ_x e^{F(x)} over a finite X, with p = e^{F}/Z. Draw X_1..X_n i.i.d. from a proposal q and set Ẑ = (1/n) Σ e^{F(X_i)}/q(X_i).
(i) Show that Ẑ is unbiased.
(ii) Show var(Ẑ) = (Z²/n) χ²(p‖q), and say how many samples give relative error ε.
(iii) Take q = q_T ∝ e^{F_T}, a spanning-tree model, and suppose the off-tree part satisfies |F − F_T| ≤ B. Bound χ²(p‖q_T).

*Solution.*
(i) E_q[e^F/q] = Σ_x e^{F(x)} = Z.
(ii) var = (1/n)(E_q[(e^F/q)²] − Z²). Use e^F = Zp to get (Z²/n)(E_q[(p/q)²] − 1) = (Z²/n)(Σ p²/q − 1) = (Z²/n)χ²(p‖q). The relative standard deviation is √(χ²/n), so n ≈ χ²(p‖q)/ε² samples are needed. The variance is zero iff q = p.
(iii) p/q_T = e^{F_off}/E_{q_T}[e^{F_off}], where F_off = F − F_T. The numerator is at most e^{B} and the denominator at least e^{−B}, so p/q ≤ e^{2B}. Then χ² = E_q[(p/q)²] − 1 ≤ e^{2B} E_q[p/q] − 1 = e^{2B} − 1.
(Implementation, as in FP1 7.2(c): compute Z_T by sum-product, sample q_T root-down via conditionals, use weights e^{F_off}, and set Ẑ = (Z_T/n) Σ e^{F_off(X_i)}.)

**Unlocks:** FP1 7.2(b),(c); rec12 §4.3 item 1. The definition is currently not on the sheet. Add: "χ²(μ‖π) = Σ(μ−π)²/π = Σμ²/π − 1 = ‖μ/π−1‖²_{L²(π)}; TV ≤ ½√χ²; δ_x: 1/π(x) − 1; IS: var Ẑ = Z²χ²(p‖q)/n."

---

## U2. Spectral bound: the ratio function evolves by P and contracts in L²(π)

**Diagnostic.** "For a reversible chain, why does the second eigenvalue control mixing?" If he says "mean-zero functions shrink by λ⋆ in L²(π), and μ/π − 1 is such a function", go to (b) quickly and focus on where reversibility enters.

**(a) Framing.**
- Ergodic, reversible P. Its eigenvalues are 1 = λ_1 > λ_2 ≥ … > −1, and λ⋆ = max_{j≠1}|λ_j|.
- Detailed balance makes S = D^{1/2} P D^{−1/2} symmetric (D = diag π). So the right eigenvectors are orthonormal in L²(π), and the top one is v_1 = 1.
- If Σ π f = 0, then f ⟂ 1 in L²(π), so ‖Pf‖_π ≤ λ⋆‖f‖_π.
- Track f^{(t)} = μ^{(t)}/π − 1. Then χ²(μ^{(t)}‖π) = ‖f^{(t)}‖²_π ≤ λ⋆^{2t} χ²(μ‖π).
- Combine with U1: TV ≤ ½ λ⋆^t √χ²(μ‖π) ≤ λ⋆^t/(2√π_min) (19.8). Hence M_mix(ε) ≤ (1/(1−λ⋆)) log(1/(2ε√π_min)) (19.7), using λ⋆^t ≤ e^{−(1−λ⋆)t}.
- λ⋆ includes the most negative eigenvalue (near-periodicity). A lazy chain ½(I + Q) maps eigenvalues λ ↦ (1+λ)/2 ≥ 0.

**(b) Socratic question.** "Let μ^{(t)} = μ^{(t−1)}P and f^{(t)} = μ^{(t)}/π − 1. Show f^{(t)} = P f^{(t−1)}, where P acts on functions as (Pf)(y) = Σ_x P_{yx} f(x). Where exactly do you use detailed balance?" (expected 3–4 min)

**(c) Expected answer.**
- μ^{(t)}(y) = Σ_x π(x)(1 + f^{(t−1)}(x)) P_{xy} = π(y) + Σ_x f^{(t−1)}(x) π(x)P_{xy}. The first term uses stationarity.
- Detailed balance: π(x)P_{xy} = π(y)P_{yx}. Divide by π(y): f^{(t)}(y) = Σ_x P_{yx} f^{(t−1)}(x).
- Without reversibility you would get the adjoint P* instead of P.
- Then mean-zero is preserved, and Lemma 19.1(c) gives one factor of λ⋆ per step.

**(d) Follow-ups if stuck.**
1. "Write μ^{(t−1)}(x) as π(x)(1 + f(x)) and push it through one step. Which term is just π(y)?"
2. "After dividing by π(y), you have π(x)P_{xy}/π(y). What identity turns that into a single row-y entry of P?"

**(e) Exam-style application (pset 6.1(d),(e) style; two-state numbers from Ex 19.1).**
(i) Let X_1 ~ π and run the chain. For f with Σπf = 0, show |cov(f(X_1), f(X_{1+k}))| ≤ λ⋆^k ‖f‖²_π. Deduce that the MCMC average Z = (1/n)Σ g(X_i) satisfies var(Z) ≤ (var_π g/n)(1+λ⋆)/(1−λ⋆).
(ii) Take P = [[0.9, 0.1], [0.3, 0.7]], started at state 0. Give the spectral TV bound at time t, the χ²-start version of the bound, and the exact TV.

*Solution.*
(i) E[f(X_1)f(X_{1+k})] = Σ_x π(x) f(x)(P^k f)(x) = ⟨f, P^k f⟩_π. P^k f is still mean-zero because π is stationary. By Cauchy–Schwarz, this is ≤ ‖f‖_π ‖P^k f‖_π ≤ λ⋆^k‖f‖²_π. Then
var(Z) = (‖f‖²/n)[1 + 2Σ_{k=1}^{n−1}(1 − k/n)ρ_k] ≤ (‖f‖²/n)(1 + 2Σ_{k≥1} λ⋆^k) = (‖f‖²/n)(1+λ⋆)/(1−λ⋆).
(ii) λ_2 = 1 − 0.1 − 0.3 = 0.6 and π = (0.75, 0.25).
- Bound (19.8): TV ≤ 0.6^t/(2·√0.25) = 0.6^t.
- χ² version: χ²(δ_0‖π) = 1/0.75 − 1 = 1/3, so TV ≤ ½·0.6^t·√(1/3) ≈ 0.289·0.6^t.
- Exact: μ_t(0) − 0.75 = 0.25·0.6^t, so TV = 0.25·0.6^t.
- Lesson: when the start is known, use χ²(μ‖π) rather than 1/π_min. M_mix(ε) ≤ (1/0.4) log(1/ε).

**Unlocks:** rec12 §4.3 item 2 ("Spectral analysis of mixing"); pset 6.1; any "bound mixing of a small reversible chain" question. The sheet's spectral section is fine. Add only the χ² line from U1.

*Feedback-note point:* end of the discrete-mixing block.

---

## U3. Stein score and ULA as noisy gradient descent (Euler–Maruyama)

**Diagnostic.** "Write the ULA update for p⋆ ∝ e^{−f}. Why is the noise √(2δ)?" If he gives both and says "Euler–Maruyama of dX = −∇f dt + √2 dB", go straight to (e).

**(a) Framing.**
- Stein score: ∇_x log p⋆(x) = −∇f(x). It is a derivative in x, so Z drops out.
- Do not confuse it with the Fisher score ∇_θ log p_θ from MLE and Cramér–Rao (lec21 remark).
- ULA: X^{k+1} = X^k − δ∇f(X^k) + √(2δ) W^k, with W^k ~ N(0, I) i.i.d. (LD.1.1b).
- ULA is a Markov chain with kernel X' | x ~ N(x − δ∇f(x), 2δ I).
- It is the Euler–Maruyama step of the Langevin SDE dX = −∇f(X)dt + √2 dB, whose stationary law is exactly p⋆. A Brownian increment over time δ is N(0, δI), which explains √2·√δ.
- The discrete chain has its own stationary law p⋆_δ ≠ p⋆ (bias O(δ)). There are three questions about it: (1) does a unique p⋆_δ exist; (2) how far is p⋆_δ from p⋆; (3) how fast does the chain reach p⋆_δ (answered in U8).
- (errata) Lec21 p1 writes p⋆(x) ∝ (−f(x)). It means exp(−f(x)).

**(b) Socratic question.** "Take gradient descent on f(x) = x²/2, whose target is N(0,1), and add N(0, s²) noise: X' = (1−δ)X + sW. What s² makes N(0,1) exactly stationary? What does that become to first order in δ?" (expected 1–2 min)

**(c) Expected answer.**
- Stationarity requires v = (1−δ)²v + s² with v = 1. So s² = 1 − (1−δ)² = 2δ − δ².
- To first order, s² ≈ 2δ. That is the ULA noise level.
- The dropped −δ² is exactly the discretization bias that U4 quantifies.

**(d) Follow-ups if stuck.**
1. "If X ~ N(0, v) is independent of W, what is var((1−δ)X + sW)?"
2. "Set that equal to v = 1 and solve for s²."

**(e) Exam-style application (models FP1 7.1(a),(b); here a logistic-regression variant).**
Data (u_i, y_i), i = 1..n, with y_i ∈ {±1}, covariates u_i ~ q (an unknown law), and p(y_i | u_i, θ) = σ(y_i u_iᵀθ), where σ(t) = 1/(1+e^{−t}). Prior θ ~ N(0, τ² I).
(i) Write the potential V(θ) of the posterior and the ULA recursion.
(ii) Do you need to know q?
(iii) Do you need the posterior's normalizing constant?

*Solution.*
(i) The posterior is π(θ | u, y) ∝ e^{−‖θ‖²/(2τ²)} Π_i σ(y_i u_iᵀθ) Π_i q(u_i). So
V(θ) = ‖θ‖²/(2τ²) + Σ_i log(1 + e^{−y_i u_iᵀθ}) + const,
∇V(θ) = θ/τ² − Σ_i y_i u_i σ(−y_i u_iᵀθ),
θ^{k+1} = θ^k − δ∇V(θ^k) + √(2δ) z^k, with z^k ~ N(0, I).
(ii) No. The factor Π q(u_i) is constant in θ, so it disappears from ∇_θ. The u_i are observed data that appear only as constants inside ∇V.
(iii) No. ULA uses only ∇ log π, which is free of the normalizer.
(FP1's own version has a Gaussian likelihood and prior e^{−Σψ(θ_j)}: ∇V = ∇ψ(θ) − Σ(y_i − u_iᵀθ)u_i/σ².)

**Unlocks:** FP1 7.1(a),(b); pset 6.5(b); rec12 §4.4 items 1–2.

---

## U4. Gaussian/OU example and discretization bias

**Diagnostic.** "What is the stationary law of ULA on N(0, σ²)? Is it too wide or too narrow?" If he gives σ²/(1 − δ/(2σ²)), too wide, skip to (e).

**(a) Framing.**
- f = x²/(2σ²) and f' = x/σ², so X^{k+1} = (1 − δ/σ²)X^k + √(2δ)W^k (LD.1.2). This is the discretized Ornstein–Uhlenbeck chain.
- Means contract by (1 − δ/σ²). Variances follow v_{k+1} = (1 − δ/σ²)² v_k + 2δ.
- The chain is stable iff |1 − δ/σ²| < 1, i.e. δ < 2σ².
- General template: for X' = aX + bW with |a| < 1, the stationary law is N(0, b²/(1 − a²)).
- (errata) Lec21 prints the stationary variance as σ²/(1 − δσ²/2). The correct value is σ²/(1 − δ/(2σ²)). The two agree only at σ = 1.

**(b) Socratic question.** "Find the stationary variance of ULA for N(0, σ²), and simplify it to the form σ²/(1 − something)." (expected 2 min)

**(c) Expected answer.**
v∞ = 2δ/(1 − (1 − δ/σ²)²) = 2δ/(2δ/σ² − δ²/σ⁴) = σ²/(1 − δ/(2σ²)).
This is always larger than σ², by a relative amount ≈ δ/(2σ²). It tends to σ² as δ → 0.

**(d) Follow-ups if stuck.**
1. "Write the variance recursion. What is its fixed point for a general v = a²v + b²?"
2. "Expand 1 − (1 − ε)² with ε = δ/σ²."

**(e) Exam-style application (models FP1 7.3(a),(b) and the lec23 forward chain).**
Consider X^{k+1} = a X^k + b W^k in R^d, with W^k ~ N(0, I) independent of X^k and |a| < 1.
(i) Find the stationary law.
(ii) Lec23 noises data with a = 1 − δ, b = √(2δ). What is the limit law?
(iii) FP1 7.3 uses a = √θ, b = √(1−θ). Show that N(0, I) is exactly invariant, and that if E X^1 = 0 and cov X^1 = I, these moments are preserved for every k, even when X^1 is not Gaussian.
(iv) Multivariate ULA on N(0, Σ). What is the largest stable step?

*Solution.*
(i) N(0, b²/(1 − a²) · I).
(ii) 2δ/(1 − (1−δ)²) = 1/(1 − δ/2). So p^k_δ → N(0, (1 − δ/2)^{−1} I), close to but not exactly N(0, I).
(iii) cov X^{k+1} = θ·I + (1−θ)·I = I, and the mean stays 0, by induction. Since a linear combination of independent Gaussians is Gaussian, N(0, I) maps to N(0, I). This is "variance preserving": b² = 1 − a² exactly, whereas ULA has b² = 2δ > 1 − (1−δ)².
(iv) X' = (I − δΣ^{−1})X + √(2δ)W. In the eigenbasis of Σ each coordinate is a 1-d OU chain, so the stationary variance is σ_j²/(1 − δ/(2σ_j²)) per eigen-direction. Stability needs δ < 2σ_min² = 2/β, where β = λ_max(∇²f). The stiffest direction limits the step. That is the bridge to U8.

**Unlocks:** FP1 7.3(a),(b); rec12 §4.4 items 2–3 ("Example for Gaussian sampling", "Discretization bias"); lec23 forward-chain limit.

---

## U5. MALA (brief) — remove the bias with an MH correction

**Diagnostic.** "How do you get rid of ULA's bias, and what is the one trap in the acceptance ratio?" If he says "use the ULA step as an MH proposal; the proposal is asymmetric, so keep q(x|y)/q(y|x)", do (e) only.

**(a) Framing.**
- Proposal: q(y | x) ∝ exp(−‖y − x + δ∇f(x)‖²/(4δ)), i.e. N(x − δ∇f(x), 2δ I) (LD.1.7a).
- Acceptance: A = min{1, p⋆(y)q(x|y) / (p⋆(x)q(y|x))} (LD.1.7b). This needs ∇f and differences f(x) − f(y); it does not need Z.
- MALA is exactly p⋆-stationary at any δ, because it is MH. δ then trades acceptance rate against exploration.
- (errata) The notes say "otherwise return to step (a)". Read it as standard MH: on rejection set X^{k+1} = X^k.
- Family relations: ULA = MALA with A ≡ 1; random-walk MH = MALA without the gradient term; gradient descent = ULA without noise.

**(b) Socratic question.** "Write log of q(x|y)/q(y|x) for the MALA proposal. When, if ever, is it zero?" (expected 2 min)

**(c) Expected answer.**
log q(x|y) − log q(y|x) = −(‖x − y + δ∇f(y)‖² − ‖y − x + δ∇f(x)‖²)/(4δ).
It is zero for all pairs only if ∇f is constant (a linear f). In general the proposal mean depends on the starting point, so the ratio must be kept.

**(d) Follow-ups if stuck.**
1. "In q(x | y), which point is the 'from' point? So where is the proposal mean centered?"
2. "For random-walk MH, why did the q-ratio cancel?"

**(e) Exam-style application.** f = x²/2 (target N(0,1)) with δ = 1.
(i) What is ULA's stationary law?
(ii) What does MALA's proposal reduce to, and what is the acceptance probability?

*Solution.*
(i) σ² = 1 and δ = 1 give 1/(1 − 1/2) = 2. So ULA's stationary law is N(0, 2), which is biased.
(ii) The proposal mean is x − x = 0, so q(y|x) = N(0, 2), independent of x: an independence sampler.
A = min{1, e^{−y²/2 + x²/2} · e^{−x²/4}/e^{−y²/4}} = min{1, e^{−(y² − x²)/4}}. It is exact for N(0, 1).

**Unlocks:** rec12 §4.4 item 3 (bias and its fix). Not directly tested in the FPs. It is already on the sheet (S4).

---

## U6. W2: definition, Lipschitz lemma, coupling and push-forward bounds

**Diagnostic.** "Define W_2. How do you upper-bound it, and how do you lower-bound it?" If he says "inf over couplings of E‖X − Y‖²; any coupling gives an upper bound; a lower bound needs an inequality valid for all couplings (e.g. Jensen on the means)", go to (e).

**(a) Framing.**
- W_2²(μ, ν) = inf over couplings of E‖X − Y‖² (LD.1.3). It is TV's coupling definition with Hamming cost replaced by squared Euclidean cost.
- Any coupling, or any map T with T(X) ~ ν, gives an upper bound (Monge, Ex LD.2). W_2 is a metric, so the triangle inequality holds.
- Lemma LD.1: if g is L-Lipschitz, then |E_μ g − E_ν g| ≤ L·W_2(μ, ν). So W_2 ≤ ε/L controls every L-Lipschitz expectation to within ε.
- Facts useful on exams:
  - 1-d: the quantile coupling X = F^{−1}(U), Y = G^{−1}(U) is optimal (pset 6.3).
  - Gaussians: W_2²(N(m, Σ), N(m', Σ')) = ‖m − m'‖² + tr(Σ + Σ' − 2(Σ^{1/2}Σ'Σ^{1/2})^{1/2}). In 1-d this is (m − m')² + (σ − σ')². FP2 7.1(d) uses it.
- Why not TV for continuous samplers: empirical measures have disjoint supports, so TV = 1 while W_2 stays meaningful (rec11).

**(b) Socratic question.** "Prove Lemma LD.1, one inequality per step." (expected 2 min)

**(c) Expected answer.**
For any coupling (X, Y):
|E g(X) − E g(Y)| ≤ E|g(X) − g(Y)| (Jensen) ≤ L·E‖X − Y‖ (Lipschitz) ≤ L·√(E‖X − Y‖²) (Jensen / var ≥ 0).
Take the infimum over couplings.

**(d) Follow-ups if stuck.**
1. "Both expectations can be taken under one joint law. Why?"
2. "You have E‖X − Y‖ and want √(E‖X − Y‖²). What does var(‖X − Y‖) ≥ 0 give?"

**(e) Exam-style application (models FP2 7.1(a)–(c) and pset 6.3).**
(i) Let Φ be β-Lipschitz. Show W_2(Φ#μ, Φ#ν) ≤ β W_2(μ, ν).
(ii) If instead ‖Φ(x) − Φ(x')‖ ≥ α‖x − x'‖, show W_2(μ, ν) ≤ (1/α) W_2(Φ#μ, Φ#ν).
(iii) Suppose W_2(P_Y, G) ≤ ε and W_2(P_{Y'}, G') ≤ ε. Show |W_2(P_Y, P_{Y'}) − W_2(G, G')| ≤ 2ε.
(iv) Compute W_2²(N(0, σ_1²), N(0, σ_2²)) from first principles: a map for the upper bound, an all-couplings inequality for the lower bound.

*Solution.*
(i) Take the optimal coupling (X, X') of (μ, ν). Then (Φ(X), Φ(X')) is a coupling of the push-forwards, so W_2² ≤ E‖Φ(X) − Φ(X')‖² ≤ β² E‖X − X'‖² = β² W_2²(μ, ν).
(ii) Take the optimal coupling (Y, Y') of the push-forwards. Since α > 0, Φ is injective, so set X = Φ^{−1}(Y). Then E‖X − X'‖² ≤ (1/α²) E‖Y − Y'‖².
(Note: FP2's printed solution uses W_2 ≤ E‖·‖ without the square. The clean statement squares inside and takes a root.)
(iii) Triangle inequality both ways: W(P_Y, P_{Y'}) ≤ ε + W(G, G') + ε, and W(G, G') ≤ ε + W(P_Y, P_{Y'}) + ε.
(iv) Upper bound: T(x) = (σ_2/σ_1)x gives E(X − T(X))² = (σ_1 − σ_2)².
Lower bound: for any coupling, E(X − Y)² = σ_1² + σ_2² − 2cov(X, Y) ≥ σ_1² + σ_2² − 2σ_1σ_2 = (σ_1 − σ_2)² by Cauchy–Schwarz.
So W_2² = (σ_1 − σ_2)². Adding means gives the (m − m')² term, again by Jensen.

**Unlocks:** FP2 7.1(a)–(d); pset 6.3; rec12 §4.4 item 4 (first bullet). Sheet gap: the Gaussian W_2 formula and the 1-d quantile-coupling fact are not on S4. Add them.

---

## U7. Strong convexity and smoothness: Hessian sandwich, consequences, posterior conditions

**Diagnostic.** "From αI ⪯ ∇²f ⪯ βI, what two gradient inequalities does the ULA proof need?" If he gives ⟨∇f(x) − ∇f(y), x − y⟩ ≥ α‖x − y‖² and ‖∇f(x) − ∇f(y)‖ ≤ β‖x − y‖ with a one-line reason, go to (e).

**(a) Framing.**
- β-smooth: f(y) − f(x) − ⟨∇f(x), y − x⟩ ≤ (β/2)‖x − y‖². α-strongly convex: the same Taylor error is ≥ (α/2)‖x − y‖² (LD.1.5a,b).
- For C² functions both together are equivalent to αI ⪯ ∇²f ⪯ βI (LD.1.5c).
- Consequences (LD.1.5d): α‖Δ‖² ≤ ⟨∇f(x) − ∇f(y), Δ⟩, and ∇f is β-Lipschitz.
- Condition number κ = β/α. Log-concave means α ≥ 0. Strongly log-concave means α > 0.
- (errata) The proof attributes the β² bound to (LD.1.5a). What it actually uses is that ∇f is β-Lipschitz, which follows from the Hessian bound.

**(b) Socratic question.** "Assume αI ⪯ ∇²f ⪯ βI. Prove both gradient inequalities." (expected 3 min)

**(c) Expected answer.**
- By the fundamental theorem of calculus along the segment, ∇f(x) − ∇f(y) = H̄(x − y), where H̄ = ∫_0^1 ∇²f(y + t(x − y)) dt.
- H̄ is symmetric with αI ⪯ H̄ ⪯ βI, because the bounds are preserved under averaging.
- So ⟨H̄Δ, Δ⟩ ≥ α‖Δ‖², and ‖H̄Δ‖ ≤ ‖H̄‖_op‖Δ‖ ≤ β‖Δ‖.
- Bonus: ‖H̄Δ‖² ≤ β⟨H̄Δ, Δ⟩ also holds, but it is not needed.

**(d) Follow-ups if stuck.**
1. "Let φ(t) = ∇f(y + tΔ). What is φ(1) − φ(0) as an integral?"
2. "A positive-semidefinite sandwich survives averaging. So what are the eigenvalue bounds of the averaged Hessian?"

**(e) Exam-style application (models FP1 7.1(c) and pset 6.2, 6.5(a)).**
Linear-Gaussian likelihood y_i = u_iᵀθ + N(0, σ²), i = 1..n, with a non-convex prior e^{−Σ_j ψ(θ_j)}, ψ(t) = λ log(1 + t²). Let M̂ = (1/n)Σ u_i u_iᵀ.
(i) Compute ∇²V.
(ii) Give α and β, and a sufficient condition for strong convexity.
(iii) Give the optimal ULA step and the contraction factor.
(iv) Preconditioning (pset 6.2): the modified ULA X^{k+1} = X^k − δA∇f(X^k) + √(2δ)V with V ~ N(0, A) is standard ULA on g(y) = f(A^{1/2}y). What A is best?

*Solution.*
(i) ∇²V(θ) = diag(ψ''(θ_j)) + (n/σ²)M̂.
(ii) ψ''(t) = 2λ(1 − t²)/(1 + t²)². Its range is [−λ/4, 2λ]: the minimum is at t² = 3, the maximum at t = 0. So
α = (n/σ²)λ_min(M̂) − λ/4 and β = (n/σ²)λ_max(M̂) + 2λ.
The posterior is strongly log-concave if n λ_min(M̂)/σ² > λ/4. This needs λ_min(M) > 0 (non-degenerate covariates) and n large enough: the likelihood curvature, growing like n, overwhelms the bounded negative curvature of the prior. This is the FP1 7.1(c) answer pattern with K = λ/4.
(iii) δ⋆ = α/β² and γ = 1 − α²/β² (see U8).
(iv) Write X = A^{1/2}Y. Then Y^{k+1} = Y^k − δ A^{1/2}∇f(A^{1/2}Y^k) + √(2δ) A^{−1/2}V, where A^{−1/2}V ~ N(0, I). So ∇²g = A^{1/2}∇²f A^{1/2}. If ∇²f = diag(1, η), take A = diag(1, 1/η). Then ∇²g = I, κ = 1, δ⋆ = 1 and γ = 0.
Side check (pset 6.5(a)): f = x⁴/4 − x²/2 has f'' = 3x² − 1 < 0 near 0, so it is not log-concave. The U8 theory does not apply.

**Unlocks:** FP1 7.1(c); pset 6.2, 6.5(a); rec12 §4.4 item 4 ("What are necessary conditions?").

---

## U8. Synchronous coupling: ULA contracts in W2 at rate 1 − 2αδ + β²δ²

**Diagnostic.** "State the ULA W2 mixing bound and the best step size." If he gives W_2²(μ^k, p⋆_δ) ≤ γ^k W_2²(μ^0, p⋆_δ), γ = 1 − 2αδ + β²δ², δ⋆ = α/β², γ⋆ = 1 − 1/κ², still ask (b) but expect it fast.

**(a) Framing.**
- This is the continuous analogue of hypercube coupling: two copies share the same randomness.
- Here they never meet. Instead the noise cancels in the difference, and the remaining deterministic map contracts.
- Set-up: draw (X^0, Y^0) from the optimal coupling of (μ^0, p⋆_δ). Both copies then use the same W^k. Y^k ~ p⋆_δ for all k by stationarity, so (X^k, Y^k) is a coupling of (μ^k, p⋆_δ) at every k.
- Result (LD.1.6): γ < 1 iff δ ∈ (0, 2α/β²); δ⋆ = α/β²; γ(δ⋆) = 1 − α²/β².
- (errata) The notes write the range as (0, 2α/β) and the right-hand side as W_2²(μ^0, π). Correct: (0, 2α/β²), and π means p⋆_δ.

**(b) Socratic question.** "Run two ULA chains with the same noise, X^0 ~ μ^0 and Y^0 ~ p⋆_δ. Show ‖Δ^{k+1}‖² ≤ γ(δ)‖Δ^k‖² and turn this into the W_2 bound. Then find the best δ." (expected 4–5 min)

**(c) Expected answer.**
- Δ^{k+1} = Δ^k − δ(∇f(X^k) − ∇f(Y^k)). The √(2δ)W^k terms cancel.
- Expand: ‖Δ^{k+1}‖² = ‖Δ^k‖² − 2δ⟨∇f(X^k) − ∇f(Y^k), Δ^k⟩ + δ²‖∇f(X^k) − ∇f(Y^k)‖².
- Bound the cross term by U7's strong-convexity inequality (≥ α‖Δ‖²) and the last term by β-Lipschitz (≤ β²‖Δ‖²). So ‖Δ^{k+1}‖² ≤ (1 − 2αδ + β²δ²)‖Δ^k‖², pathwise.
- Iterate and take expectations: E‖Δ^k‖² ≤ γ^k E‖Δ^0‖² = γ^k W_2²(μ^0, p⋆_δ).
- (X^k, Y^k) is a valid coupling, so W_2²(μ^k, p⋆_δ) ≤ E‖Δ^k‖².
- γ'(δ) = −2α + 2β²δ = 0 gives δ⋆ = α/β², and γ⋆ = 1 − α²/β².

**(d) Follow-ups if stuck.**
1. "Subtract the two updates. What happens to the noise term? Why would independent noise ruin this?" (Then Δ picks up √(2δ)(W − W') and E‖Δ‖² never goes to 0. This is the same reason the hypercube coupling shares the bit.)
2. "Expand ‖a − δb‖². Which U7 inequality handles each term?"
3. "Why is the bound on W_2 and not just on E‖Δ‖²? What is (X^k, Y^k) a coupling of?"

**(e) Exam-style application (models FP1 7.3(c)).**
(i) f has α = 1 and β = 4. Give δ⋆ and γ⋆, and the number of steps needed to cut W_2² by a factor 10⁶.
(ii) Gaussian sanity check: for f = x²/(2σ²), what is γ(δ), and what happens at δ = σ²?
(iii) Noising chain X^{k+1} = √θ_k X^k + √(1 − θ_k) W^k with θ_k ∈ (0, 1) and p_W = N(0, I). Bound W_2²(p^{k+1}, p_W).

*Solution.*
(i) δ⋆ = 1/16 and γ⋆ = 15/16. We need k ≥ ln(10⁶)/ln(16/15) ≈ 13.82/0.0645 ≈ 214. In general this is about κ² steps per e-fold.
(ii) α = β = 1/σ², so γ = (1 − δ/σ²)², exactly U4's per-step variance factor. At δ = σ², γ = 0: X^1 = √(2δ)W^0 forgets X^0 in one step.
(iii) Let Y^1 ~ p_W, optimally coupled to X^1, and use the same W^k. By U4(iii) Y^k ~ p_W for all k. X^{k+1} − Y^{k+1} = √θ_k (X^k − Y^k), so E‖·‖² picks up a factor θ_k each step. Hence W_2²(p^{k+1}, p_W) ≤ (Π_{j≤k} θ_j) W_2²(p^1, p_W).

**Unlocks:** FP1 7.3(c); FP2 7.1(a) (same push-forward idea); rec12 §4.4 item 4 ("Analysis via coupling").

*Feedback-note point:* end of the ULA/W_2 block. Before scores, note his habits: did he re-derive the U7 inequalities, or recall them?

---

## U9. Fisher divergence, Stein identity, direct score matching

**Diagnostic.** "Why can't you minimize E_{p⋆}‖s_{p⋆} − s_q‖² directly, and what trick fixes it?" If he says "s_{p⋆} is unknown; integrate by parts so the cross term becomes −E[∇·s_q]", ask only for the final objective, then go to (e).

**(a) Framing.**
- Fisher divergence: D_F(p‖q) = ½ E_p‖s_p − s_q‖². It is ≥ 0, equals 0 iff p = q, and is not symmetric.
- (errata) (LS.1.1a) omits the ½. Use the ½ everywhere; pset 6.4 does too.
- Stein operator: T_p g = ∇·g + g·s_p. Stein identity (LS.1.7): E_p[T_p g] = 0 when gp → 0 at infinity and the expectations are finite. In 1-d this is ∫(gp)' dx = 0.
- Standard normal case: E[g'(Z) − Z g(Z)] = 0.
- Prop LS.1: D_F(p⋆‖q) = ½ E_{p⋆}[‖s_q‖² + 2∇·s_q] + C(p⋆). Empirical objective: R̂_n(q) = (1/n)Σ(‖s_q(X_i)‖² + 2∇·s_q(X_i)).
- Cost: ∇·s_q = Δ log q (trace of the Hessian), i.e. d second derivatives per sample. That cost motivates denoising (U10).
- (errata) The proof's expansion writes the cross term as +2E[s_q·s_p]; it is −2E[s_q·s_p]. It also writes E[∇s_q] where it means E[∇·s_q].

**(b) Socratic question.** "Starting from ½E_{p⋆}‖s_{p⋆} − s_q‖², get rid of every s_{p⋆} that touches q, using only integration by parts." (expected 3–4 min)

**(c) Expected answer.**
- Expand: ½E‖s_q‖² − E[s_q·s_{p⋆}] + ½E‖s_{p⋆}‖². The last term is C(p⋆).
- Cross term: p⋆ s_{p⋆} = ∇p⋆, so E[s_q·s_{p⋆}] = ∫ s_q·∇p⋆ = −∫ (∇·s_q) p⋆ = −E[∇·s_q]. The boundary terms vanish.
- So D_F = ½E[‖s_q‖² + 2∇·s_q] + C.

**(d) Follow-ups if stuck.**
1. "What is p⋆(x)·s_{p⋆}(x) without the log?"
2. "In 1-d: ∫ g p' dx = ? Integrate by parts and say which boundary term you need to vanish."

**(e) Exam-style application (pset 6.4 pattern; here an unnormalized model where the MLE is hard).**
Model q_θ(x) ∝ exp(−θx⁴/4) on R with θ > 0, and i.i.d. data X_1..X_n.
(i) Write R̂_n(θ) and minimize it.
(ii) Check that the population version recovers θ⋆ using Stein's identity.
(iii) For the Gaussian family q_θ ∝ exp(θ_1 x + θ_2 x²), what does score matching give?

*Solution.*
(i) s_q = −θx³ and ∇·s_q = −3θx². So R̂ = (1/n)Σ(θ²X_i⁶ − 6θX_i²), which gives θ̂ = 3ΣX_i²/ΣX_i⁶. Z(θ) never appears, whereas the MLE would need Z(θ) = ∫e^{−θx⁴/4}dx.
(ii) If p⋆ = q_{θ⋆}, Stein with g = x³ gives E[3X² − θ⋆X⁶] = 0, i.e. θ⋆ = 3E X²/E X⁶, which is the population minimizer. This is the "re-check identification" habit from M-estimation.
(iii) s_q = θ_1 + 2θ_2x and ∇·s_q = 2θ_2. Then J = ½θ_1² + 2mθ_1θ_2 + 2(m² + v)θ_2² + 2θ_2 + C, which is quadratic in θ because s_q is linear in θ for any exponential family. Setting the gradient to zero gives θ_1 = m/v and θ_2 = −1/(2v), i.e. N(m, v): the same as the MLE (moment matching).

**Unlocks:** pset 6.4; rec12 §4.4 item 5. Already on the sheet, including the Gaussian result. Optionally add the x⁴ example as a one-liner: "score matching needs no Z".

---

## U10. Tweedie's formula and denoising score matching

**Diagnostic.** "V = U + σW. What is E[U | V = v] in terms of p_V?" If he gives v + σ²∇log p_V(v) and can say "the score of the noisy marginal, not of p_U", go to (e).

**(a) Framing.**
- Denoising model: V = U + σW, with W ~ N(0, I) independent of U.
- The MSE-optimal denoiser is φ⋆(v) = E[U | V = v]. Proof: the cross term vanishes by the tower property.
- Tweedie (FB.1.1d): E[U | V = v] = v + σ²∇_v log p_V(v).
- Denoising score matching: regress U on V by least squares to get ψ, then estimate ∇log p_V(v) ≈ (ψ(v) − v)/σ². Only regression is needed; no Hessians (contrast U9).
- Tension with a single σ: small σ keeps p_V ≈ p_U, but dividing by σ² amplifies regression error. Large σ gives a blurred target. Diffusion (U11) resolves this.
- (errata) FB.1.2 says the pairs come "from the noising model (FB.1.5b)". It means the denoising model (FB.1.1a).

**(b) Socratic question.** "Prove Tweedie. Start from p_V as a convolution." (expected 3–4 min)

**(c) Expected answer.**
- p_V(v) = ∫ q(v − u)p_U(u)du, with q the N(0, σ²I) density and ∇q(w) = −(w/σ²)q(w).
- Then σ²∇p_V(v) = ∫ −(v − u)q(v − u)p_U(u)du = −v p_V(v) + ∫ u q(v − u)p_U(u)du.
- Divide by p_V(v). Since q(v − u)p_U(u)/p_V(v) = p_{U|V}(u|v), this gives v + σ²∇log p_V(v) = E[U | V = v].

**(d) Follow-ups if stuck.**
1. "What is ∇_w of exp(−‖w‖²/(2σ²))?"
2. "After differentiating, split (v − u) into a v-part and a u-part. Which one is p_V and which one is almost a posterior mean?"
3. "By Bayes, what is q(v − u)p_U(u)/p_V(v)?"

**(e) Exam-style application (models FP1 7.3(d)).**
(i) U ~ N(μ_0, τ²). Verify Tweedie against Gaussian conditioning.
(ii) U = ±1 with probability ½ each. Find E[U | V = v] and ∇log p_V.
(iii) FP1 7.3: X^{k+1} = a_k X^1 + √(1 − a_k²) W' with a_k = Π_{j≤k}√θ_j. Express ∇log p^{k+1} via a conditional expectation.

*Solution.*
(i) p_V = N(μ_0, τ² + σ²), so ∇log p_V = −(v − μ_0)/(τ² + σ²). Tweedie gives v − σ²(v − μ_0)/(τ² + σ²) = (τ²v + σ²μ_0)/(τ² + σ²), which is the Gaussian posterior mean. ✓
(ii) p_V(v) ∝ e^{−v²/(2σ²)}cosh(v/σ²), so ∇log p_V = −v/σ² + tanh(v/σ²)/σ². Tweedie then gives E[U|V] = tanh(v/σ²). Direct check: P(+1|v) − P(−1|v) = tanh(v/σ²). ✓
(iii) Set z = X^{k+1}, μ = a_k X^1 and σ² = 1 − a_k². Then ∇log p^{k+1}(z) = (E[a_k X^1 | z] − z)/(1 − a_k²) = −E[W' | z]/√(1 − a_k²). Read it as: the score is minus the predicted noise, scaled.

**Unlocks:** FP1 7.3(d); rec12 §4.4 item 6. Already on the sheet. Optionally add "score = −E[noise | z]/σ" as the noise-prediction form.

---

## U11. Forward–backward diffusion sampler

**Diagnostic.** "Write the reverse drift h^{k+1}, and say how you learn it from forward trajectories." If he gives h = g − 2∇log p^{k+1}_δ, regression of X^k + δg^k(X^k) on X^{k+1} with σ² = 2δ, go to (e).

**(a) Framing.**
- Forward chain (FB.1.5a): X^0 ~ p⋆, X^{k+1} = X^k + δg^k(X^k) + √(2δ)W^k. With g = −x this is OU, and the marginals tend to N(0, (1 − δ/2)^{−1}I) (U4).
- Reverse chain (FB.1.6): h^{k+1}(x) = g^{k+1}(x) − 2∇log p^{k+1}_δ(x), and X̃^k = X̃^{k+1} − δh^{k+1}(X̃^{k+1}) + √(2δ)W̃, starting from X̃^K ~ N(0, I) and running down to X̃^0 ≈ p⋆.
- Continuous version: dX̃ = [f_t − 2∇log p_t]dt + √2 dB̃, run backward in time, has the same marginals as the forward process. The Fokker–Planck check works because the factor 2 flips the sign of the diffusion term. This is beyond scope; know only the formula.
- Learning: each forward step is a denoising problem, V = X^{k+1}, U = X^k + δg^k(X^k), σ = √(2δ). In practice one network ψ(x, k) is fit for all k.
- Error sources: discretization (δ > 0); the wrong start law (N(0, I) instead of the true p^K, finite K); regression error.
- (errata) The notes cite "Lecture 17" for OU and Langevin; that material is in lec21.

**(b) Socratic question.** "You have n forward trajectories. Using only least-squares regression, build an estimate of h^{k+1}. Say exactly what you regress on what, why Tweedie applies, and what σ² is." (expected 3 min)

**(c) Expected answer.**
- Regress U_i = X^k_i + δg^k(X^k_i) on V_i = X^{k+1}_i. This is valid because W^k is independent of X^k: X^k depends only on X^0 and W^0..W^{k−1}.
- So V = U + √(2δ)W and σ² = 2δ. The least-squares fit ψ ≈ E[U | V = x] = x + 2δ∇log p^{k+1}_δ(x).
- Hence ∇log p^{k+1}_δ ≈ (ψ(x) − x)/(2δ), and h^{k+1}(x) ≈ g^{k+1}(x) − (ψ(x) − x)/δ.
- With g = −x the backward step becomes X̃^k = ψ(X̃^{k+1}) + δX̃^{k+1} + √(2δ)W̃: denoise, undo the forward shrink, re-inject a little noise.

**(d) Follow-ups if stuck.**
1. "Write the forward step in the form V = U + σW. What is U and what is σ?"
2. "Is W^k independent of U? What does X^k depend on?"
3. "Tweedie gives ψ = x + σ²·score. Solve for the score, then plug into h = g − 2·score."

**(e) Exam-style application.**
Take p⋆ = N(m, s_0²) in 1-d, OU forward chain (g = −x), and a = 1 − δ.
(i) Find the marginals p^k_δ.
(ii) Write h^{k+1} explicitly.
(iii) Find the Bayes-optimal regression function ψ, and check it against Tweedie.
(iv) Sanity check: if p⋆ is already N(0, 1/(1 − δ/2)), the stationary law, what does the backward step look like?
(v) What are the three error sources?

*Solution.*
(i) m_k = a^k m and v_k = a^{2k}s_0² + 2δ(1 − a^{2k})/(1 − a²).
(ii) h^{k+1}(x) = −x + 2(x − m_{k+1})/v_{k+1}.
(iii) U = aX^k ~ N(m_{k+1}, a²v_k), V = U + √(2δ)W, and v_{k+1} = a²v_k + 2δ. Gaussian conditioning gives ψ(x) = m_{k+1} + (1 − 2δ/v_{k+1})(x − m_{k+1}) = x − 2δ(x − m_{k+1})/v_{k+1}. This equals x + 2δ·score. ✓ A linear regression class suffices here.
(iv) Write v for the stationary variance 1/(1 − δ/2), so 2/v = 2 − δ. Then h(x) = −x + (2 − δ)x = (1 − δ)x. The backward step is X̃^k = X̃^{k+1} − δh(X̃^{k+1}) + √(2δ)W̃ = (1 − δ + δ²)X̃^{k+1} + √(2δ)W̃, which matches the forward OU step up to an O(δ²) term in the drift (continuous time: a stationary reversible process reversed is itself).
More generally, the backward factor 1 + δ − 2δ/v_{k+1} expands if the target is wider than the noise law and shrinks if it is narrower.
(v) Discretization; starting from N(0, I) rather than p^K (the true p^K is close to (1 − δ/2)^{−1}I, not I); regression error.

**Unlocks:** rec12 §4.4 item 6; FP1 7.3 overall (its chain is a variance-preserving forward process, and (d) is the per-step Tweedie). Already on the sheet.

---

## U12. Capstone, timed with no hints (target 12–15 min): one FP-style problem end to end

The problem: Bayesian logistic regression from U3(e), with prior N(0, τ²I) and n data points.
(a) Potential and ULA recursion.
(b) Is the covariate law needed?
(c) Hessian bounds; α and β; δ⋆ and γ⋆.
(d) After k steps, bound the error in the posterior mean of the linear functional cᵀθ, relative to p⋆_δ.
(e) How would you remove the O(δ) bias, and what would that cost?

*Solution.*
(a), (b) As in U3(e).
(c) ∇²V = I/τ² + Σ_i σ_i(1 − σ_i)u_iu_iᵀ, where σ_i = σ(y_i u_iᵀθ) and σ_i(1 − σ_i) ∈ (0, ¼]. So α = 1/τ² (the prior alone gives strong convexity) and β = 1/τ² + λ_max(Σu_iu_iᵀ)/4. Then δ⋆ = α/β² and γ⋆ = 1 − α²/β².
(d) g(θ) = cᵀθ is ‖c‖-Lipschitz. By U6, |E_{μ^k}cᵀθ − E_{p⋆_δ}cᵀθ| ≤ ‖c‖W_2(μ^k, p⋆_δ) ≤ ‖c‖γ^{k/2}W_2(μ^0, p⋆_δ).
(e) MALA: use the ULA step as an MH proposal with the asymmetric q-ratio. Then p⋆ is exact, at the cost of rejections, plus f and ∇f evaluations at the proposal.

Grading: any of (a), (c) or (d) taking more than 4 min means re-drilling that unit later, as recall rather than derivation.

---

## Sheet additions (exact bullets, Unicode style of S4)

- **χ² divergence:** χ²(μ‖π) = Σ(μ−π)²/π = Σμ²/π − 1 = ‖μ/π − 1‖²_{L²(π)}; TV ≤ ½√χ²; point mass: χ²(δ_x‖π) = 1/π(x) − 1 ≤ 1/π_min; per step χ²(μP^t‖π) ≤ λ⋆^{2t} χ²(μ‖π).
- **IS variance = χ²:** Ẑ = (1/n)Σ e^{F(X_i)}/q(X_i) ⇒ var Ẑ = Z² χ²(p‖q)/n; relative sd √(χ²/n). Tree proposal with |F_off| ≤ B ⇒ χ² ≤ e^{2B} − 1.
- **MCMC autocorrelation:** X_1 ~ π, mean-zero f: |cov(f(X_1), f(X_{1+k}))| ≤ λ⋆^k‖f‖²_π ⇒ var(avg) ≤ (var_π g/n)(1+λ⋆)/(1−λ⋆).
- **W_2 facts:** push-forward by a β-Lipschitz Φ: W_2(Φ#μ, Φ#ν) ≤ β W_2(μ, ν); 1-d optimal coupling = quantiles (F^{−1}(U), G^{−1}(U)); Gaussians: W_2² = ‖m − m'‖² + tr(Σ + Σ' − 2(Σ^{1/2}Σ'Σ^{1/2})^{1/2}); 1-d: (m−m')² + (σ−σ')².
- **Gradient inequalities from the Hessian:** ∇f(x) − ∇f(y) = H̄(x−y) with H̄ = ∫_0^1 ∇²f(y + tΔ)dt ∈ [αI, βI].
- **Posterior Hessian:** ∇²V = ∇²(−log prior) + (1/σ²)Σu_iu_iᵀ; strongly convex if nλ_min(M̂)/σ² > K, where ψ'' ≥ −K. Covariate law q is not needed (constant in θ).
- **Preconditioning:** the A-preconditioned ULA is ULA on g(y) = f(A^{1/2}y), ∇²g = A^{1/2}∇²f A^{1/2}; take A ≈ (∇²f)^{−1}.
- **Variance-preserving noising:** X' = √θ X + √(1−θ)W keeps N(0, I) exactly; same-noise coupling gives W_2² ≤ Πθ_j · W_2²(p^1, N(0, I)).
- **Noise-prediction Tweedie:** if z = μ + σW', then ∇log p(z) = (E[μ|z] − z)/σ² = −E[W'|z]/σ.
