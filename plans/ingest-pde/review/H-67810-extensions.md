# Review: H-67810-extensions (PDE-ingest additions to older 6.7810 concepts)

Scope: `git diff 960d602 -- concepts/<id>.md` for all 57 ids in the list. 44 had no diff (skipped). 13 reviewed (added lines and new edges only; pre-existing content and Miss notes untouched). The math was re-derived, and pointers were spot-checked against the local 6.7720 lec08/10/11/16-21 and pset5-6 PDFs, the AISE Lect11 slides, the PBDL notebooks/md, and the 18.S995 lectures 4-6 notes.

- clique-factorization-mrf: fixed. Added the missing Fact 1.2 pointer (lec16 p4) to the body and the frontmatter. Added an errata note: lec16's Ising $B=\begin{pmatrix}e^\beta&1\\1&e^\beta\end{pmatrix}$ gives $\exp(\frac\beta4\sigma^\top A\sigma)\propto e^{-\beta\,\mathrm{cut}}$, not the $\exp(\frac\beta2\sigma^\top A\sigma)\propto e^{-2\beta\,\mathrm{cut}}$ it displays. The display matches $B(a,b)=e^{\beta ab}$.
- coupling-method: fixed. (1) The ghost-coupling item now points to the local file (sources/18.S995/lectures-04-06-mup-mean-field.pdf#p6-p7, verified: it closes with a discrete Gronwall recursion) instead of a URL marked "not re-read", and that source is added to the frontmatter. (2) Added "for $n\ge3$" to the disjoint-supports claim (it fails for $n\le2$). The rest checks out: Doeblin contraction, Ber-Poi TV $=p(1-e^{-p})$, the explicit TV-optimal coupling's marginals, Holley's condition as in pset6, and the lec08 erratum.
- empirical-average-estimators: ok (paper content labelled; slides pointer fine).
- gibbs-sampling: ok. Checked the Ising flip probability, the Barker/erase-resample identities, the Dobrushin thresholds ($\beta<1$, $\lambda<1/(\Delta-1)$, $q\ge2\Delta+1$), the Gaussian Gibbs conditional, and the Fox-Parker citation. The random-scan claim is already flagged.
- integration-by-parts-trick: ok.
- langevin-discretization: ok (PBDL cells 13/19/23 and the SMDP SDE match).
- markov-chain-basics: fixed an off-by-one. Coprime return times give returns at all times $>jk-j-k$ (i.e. $\ge(j-1)(k-1)$), not "$\ge$ the Frobenius number". The errata line now also says lec19 misnames $s^*$ as the Frobenius number. The other additions check out (Lemma 2.1, the SRW period, the birth-death formula, the lec10 footnote roots, the lec17 errata).
- metropolis-hastings: fixed. (1) The note said aperiodicity was "implicit (rejection self-loops)". That is false in general: with a uniform target and symmetric $Q$ on a bipartite graph, nothing is ever rejected. Reworded. (2) The Bui-Thanh 0.234 item is now labelled "(optional depth: ..., not local)".
- reversibility-detailed-balance: ok. Checked the symmetric-flow forms, $\mathrm{Id}-P=D_\mu^{-1}L_c$, Fact 1.3, and the lec21 exchangeable pair.
- spectral-contraction: ok. Re-derived Thm 1.5 ($=$ (19.7)), TV$^2\le\chi^2/4$, the Lemma 1.6 lower bound, Jacobi$=P_G$ with damped $\omega=\frac12=$ lazy walk, and $\rho=\cos\pi h$. The errata are correct.
- time-reversal-diffusion: fixed a math error. The probability-flow ODE was described as "drop the Brownian term, keep the score drift", which does not preserve marginals. It now reads: drop the noise and halve the score, $\dot x=f_t-\nabla\log p_t$, with the Fokker-Planck check (taught directly). It also notes that PBDL's text says "remove Brownian term" while its code (sbisim cell51) uses `0.5*score`.
- tweedie-denoising: ok (GenCFD denoiser score form, the PBDL Tweedie erratum is correct).
- wasserstein-distance: ok (SI content labelled as partly read; the flow-matching OT claim is in PBDL cell0).

Needs Aryan: none.

Validation: `python3 tools/lg.py validate` gives 201 concepts, 0 errors, 0 warnings.
