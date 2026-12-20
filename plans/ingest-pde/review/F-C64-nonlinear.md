# Review F-C64-nonlinear (Opus pass)

Scope: 21 concepts. Math was re-derived for every worked example and every derivation chain. Pointers were spot-checked against sources/C6.4/farrell-notes.pdf (pdftotext, by page), the Kelley notebooks (cells by index), SIAMFANLEquations source, 6.7220 lec24/lec25/pset6-sol, 18.335 lec30 and Ghattas notes ch3. Saad's review (arXiv:2507.11746v1) was downloaded and read for this pass, so the Saad-labelled claims are now checked.

- weak-formulation-lax-milgram: ok (contraction proof, constants C=2, alpha=1/2 and 2/3, worked example and Ghattas (50)-(51) erratum all checked).
- sobolev-weak-derivatives: ok.
- riesz-map-dual-space: ok (Riesz proof, P1 spectra of A and M^{-1}A, H^{-1} example 1/sqrt(12) checked).
- poincare-friedrichs-coercivity: ok (1D proof, L^2/8 slab bound, sharp 4/pi^2, (7.7.6) erratum confirmed against p60).
- galerkin-cea-quasioptimality: ok (worked example, Pythagoras 1/48 = h^2/12 checked).
- fe-interpolation-error-estimates: ok (h^2/12 and h^4/120 example, inverse inequality sqrt(12)/h checked).
- fe-construction-assembly: ok (P1 reference stiffness, Hermite/Argyris counts checked).
- aubin-nitsche-duality: fixed: removed an unverifiable "from Suli's notes" provenance claim (now "taught directly").
- inf-sup-babuska-brezzi: fixed: added errata (14.8.3 drops the minus sign; fn 13 "midpoint" = barycentre). 3x2 example, spurious mode, Schur complement checked.
- newton-kantorovich: fixed: Deuflhard line used beta for the step size, clashing with this file's beta = ||H'(x0)^{-1}||; rewritten with Deuflhard's alpha (= eta), labelled taught directly. Carrier-equation project relabelled taught directly. The 6.7220 pset 6 application is now verified (bonus Problem 2.4, pset6-sol p7). Majorant proof, double-root borderline, lambda* max erratum checked.
- affine-invariant-newton: fixed: the lec24 Euclidean radius was misquoted as mu/M = x/2; lec24 Thm 4.6 has r0 < 2mu/(3M), about x*/3 here. h_{k+1} <= h_k^2/2, the reciprocal example and the Broyden invariance claims checked.
- natural-monotonicity-damping: fixed: "the cosine is bounded by about 1/kappa" was backwards. The cosine is bounded *below* by 1/kappa(F') and can nearly reach it. Bound, lambda_opt, [h_k] estimate and arctan example checked.
- line-search-globalization: fixed: extended the Kelley erratum (Sec. 1.6.1 also says "Theorem 1.4" for Theorem 1.5). Armijo arctan table, threshold bound and Thm 1.5 hypotheses checked.
- inexact-newton-forcing: fixed: worked example now reads |x_{n+1}| = x_n^2 (it was x_{n+1} = x_n^2). 4 kappa recursion, EW formula vs cell 23 and `forcing()` in code, and the EW94/EW96 erratum checked.
- approximate-jacobian-newton: ok (chord example, Shamanskii order, Sherman-free proof of Thm 1.2, cell 40 erratum checked).
- broyden-secant: fixed: relabelled the Saad claims as "from paper" and checked them against Saad Sec. 5.2 (123)-(128) and Sec. 6.7.1 (164)-(169); the multisecant formula was added; the 18.335 lec30 BFGS pointer was checked. Worked example and Sherman-Morrison product form checked.
- anderson-acceleration: ok (Thm 4.6 vs cell 12, Walker-Ni = Saad Thm 6.4, m=1 factor (3c-c^2)/(1-c) = Saad, differences-form telescoping and the 1-D example checked).
- vector-extrapolation: fixed: every "from the U15 proposal's summary of Saad; not re-read" label was checked against Saad and replaced with section and equation pointers (Sec. 2.1-2.2, 2.5-2.7, 6.6.3, 6.7.2, 8.3). The errata note was rewritten, and a likely Saad (34) typo was noted. Math (Aitken, RRE = GMRES) checked.
- newton-krylov-jfnk: ok (0.1^{k-2} example, D_hF example, left-preconditioning kappa(P) argument, Saad (122) checked).
- pseudo-transient-continuation: ok (first Psi-tc step numbers, the (I + delta V^{-1}F')^{-1} contraction, V sign erratum vs cells 24/26 checked).
- continuation-homotopy: fixed: the Bratu source pointer cited a nonexistent "section 12.7.3" from U13's survey. It now points to (12.0.2) p93 and Sec. 12.7 p103 (verified). The IPM step rule was verified in lec25 p9 and relabelled. The pseudo-arclength worked step was recomputed and checked.

Needs Aryan:
- affine-invariant-newton / natural-monotonicity-damping: the Deuflhard-specific constants (Mysovskikh h0 < 2, restricted test 1 - lambda/4, the ">= 4 lambda" retry rule, the conjugate-twin step 2/(1+sqrt(1+2h))) are labelled taught directly from memory. The algebra checks, but the book is not local, so the formulas cannot be verified until the Deuflhard PDF is in sources/nonlinear-solvers/.
- inf-sup-babuska-brezzi: the 1D mixed-Poisson pair results and the "(1,0,-1)" slide erratum come from C6.4 slides that are not local. The math agrees with standard results, but the slide claim is unverified.

Validation: `python3 tools/lg.py validate` -> 201 concepts, 0 errors, 0 warnings.
