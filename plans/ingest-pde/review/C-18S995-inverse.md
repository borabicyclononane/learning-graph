# Review C-18S995-inverse (Opus pass, 2026-12-20)

Sources checked: all five 18.S995 PDFs (read in full via pdftotext), Ghattas-Willcox Acta 2021 (§2-6, the pages cited), notes_ch1, numopt, assignments 1-5, Johnson 18.335 lec26, 18.303 Lecture22 p1, 6.7220 rec07-sol p4. Paper-only content (arXiv EoS/central flows/Adam-EoS/NQM/McCandlish/Li et al./Basri/Wang-Yu-Perdikaris, Petra-Stadler, Alexanderian-Sunseri, hIPPYlib) was not re-fetched; it is labelled "(from paper ...)" in the files and was checked only for internal consistency and re-derivable arithmetic.

- adjoint-hessian-action: ok (re-derived discrete second-order adjoint and the reduced-Hessian formula, the GW toy sign check, A4 P1.2 expected answer; solve-count table, forcing terms, Pine Island and Antarctic numbers, 2-year estimate all match GW).
- adjoint-method: ok (worked 2x2 example, A4 P1.1 / A5 I / A5 II.1 expected answers re-derived; Johnson eqs 1-8 match lec26; GW (5.15)/(5.16) errata confirmed against the printed Lagrangian (5.6) and (5.9)).
- bayesian-inversion-laplace: fixed: EIG for linear-Gaussian is (1/2) sum log(1+lambda_j), GW omit the 1/2 (statement + errata); errata on GW's omega/nu slip extended to the 1D sentence. Woodbury derivation and scalar example re-checked.
- edge-of-stability-central-flows: fixed: Statement now opens with "The move:" (provenance paragraph moved below "Read it as"); replaced a first-person writer remark about CF25 with a neutral "not checked" note. Math ok (38/eta threshold, sigma^2 and projected flow, worked toy example, self-stabilization x/y updates, Lotka-Volterra invariant verified by differentiation).
- gauss-newton-least-squares: fixed: H_GN = R + J_F^T Gamma^{-1} J_F (the file had dropped the noise weight it had just introduced). Worked example (rate 2s) and GN-map derivative re-derived; numopt Newton examples confirmed.
- gd-quadratic-stability: ok (worked example, strongly convex step, worst-case bound, SGD mean-square recursion and kappa_sgd derivation and both bounds on eta_crit re-derived; 18.303 and 6.7220 pointers spot-checked).
- hermite-gaussian-expansion: ok (ReLU c0..c4 and the plateau fractions 0.267/0.033/0.033/0.014 recomputed; Stein formula, OU/Mehler, arc-cosine series check).
- index-model-overlap-dynamics: ok (escape times, leap examples, Gaussian rotation example match FL p10-18).
- kernel-and-query-lower-bounds: ok (Lemma 1, Lemma 2, parity counting, SQ/generative exponent and cubic example match FL p6-7, p20-23).
- mean-field-particle-limit: ok (Theorem 1 and proof match L04-06 p4-8; Gronwall arithmetic 31*eps and sqrt(log 40/1e4) checked).
- momentum-heavy-ball: ok (thresholds, band, critical damping, strongly convex/convex rates, Thm 4 match optimization p8-12; worked example 135 vs 345 steps recomputed).
- mup-width-scaling: ok (Def. 1, table, bottleneck, practical notes match L04 p1-3; worked example recomputed).
- ntk-linearization: ok (Thm 1-2 and proof steps match L03 p3-8; L02 Thm 1/Cor. 1 match; worked ReLU kernel example recomputed).
- sgd-noisy-quadratic: fixed: Statement now opens with "The move:" (provenance paragraph moved after the boxed result). Per-mode floor, fixed point and worked example re-derived.
- spectral-bias: ok (Thm 3, two-step heuristic, worst-case comparison match optimization p5-7; Basri a_2, a_4 and ratio recomputed).
- tikhonov-regularization: ok (filters, 1/(2 sqrt alpha) remark, discrepancy existence, worked 2x2 example recomputed; GW severity figures confirmed).

Edges: all targets exist (validate clean); plan bridges present (GD = forward Euler / stability regions / von Neumann on gd-quadratic-stability; heavy ball <-> Chebyshev <-> CG on momentum-heavy-ball). Level-2 concepts (index-model-overlap-dynamics, kernel-and-query-lower-bounds, mean-field-particle-limit, bayesian-inversion-laplace) all have "Builds on:" lines and prereq edges to their bases.

Needs Aryan: none.

Validation: `python3 tools/lg.py validate` -> 201 concepts, 0 errors, 0 warnings.
