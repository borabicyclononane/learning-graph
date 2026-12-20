---
id: symmetry-simultaneous-eigenfunctions
title: Symmetry: commuting symmetry operators and simultaneous eigenfunctions
areas: [18.303]
prereqs: [pde-operators-as-linear-algebra, eigenfunction-expansion]
confusable: []
shares_idea: [separation-of-variables, fd-stability-von-neumann, fft-dft, waveguide-modes-evanescent, greens-functions-distributions, fourier-neural-operator]
sources: [sources/18.303/Lecture38.pdf#p1, sources/18.303/wave_equation.pdf#p3, sources/18.303/wave_equation.pdf#p4, sources/18.303/waveguide.pdf#p1, sources/18.303/waveguide.pdf#p3, sources/18.303/slow_wave.pdf#p2, sources/18.303/slow_wave.pdf#p3, sources/18.303/Lecture22.pdf#p1, sources/18.303/Lecture17.pdf#p1, sources/18.303/midterm.pdf#p1, sources/18.303/midtermsol.pdf#p1, sources/18.303/github-2023/lecture_notes/lecture_17.pdf#p3]
---

## Statement

The move: find **symmetry operators** $\hat S$ (mirror, rotation, translation) that **commute with $\hat A$ and preserve its boundary conditions**, then look for **simultaneous eigenfunctions** of $\hat A$ and $\hat S$. Eigenfunctions then come labelled by symmetry: even/odd for mirrors, $e^{ikz}$ for continuous translations (separable solutions), Bloch waves for discrete translations, irreducible representations (and forced degeneracies) for groups of operations that do not commute with each other (sources/18.303/Lecture38.pdf#p1).
$$\boxed{\hat S\hat A=\hat A\hat S\ \Rightarrow\ \hat A(\hat Su)=\lambda(\hat Su)\ \text{whenever}\ \hat Au=\lambda u}$$
so $\hat S$ maps each eigenspace of $\hat A$ into itself and (for diagonalizable $\hat S$, e.g. unitary) one can choose a common eigenbasis. Translations $\hat T_{\mathbf d}w(\mathbf x)=w(\mathbf x-\mathbf d)$ have eigenfunctions $e^{i\mathbf k\cdot\mathbf x}$ (sources/18.303/wave_equation.pdf#p3).

Read it as: symmetry does not solve the PDE, it pre-sorts the solutions, so each symmetry class can be solved separately (and in fewer dimensions). For non-commuting groups the simultaneous-eigenfunction picture "tells us the truth but not the whole truth".

Builds on: [[pde-operators-as-linear-algebra]] and [[eigenfunction-expansion]] (an eigenbasis of a self-adjoint $\hat A$); the new step is the one-line commuting argument. It explains why [[separation-of-variables]] works in invariant directions and why von Neumann analysis can use $e^{ikm}$ ([[fd-stability-von-neumann]]).

## Why it works

1. If $\hat Au=\lambda u$ then $\hat A\hat Su=\hat S\hat Au=\lambda\hat Su$: $\hat Su$ is in the same eigenspace. The BCs must be preserved too, or $\hat Su$ leaves the operator's domain (Lecture38.pdf#p1).
2. For a non-degenerate $\lambda$ the eigenspace is a line, so $\hat Su=su$: $u$ is automatically an eigenfunction of $\hat S$. In a degenerate eigenspace, diagonalize $\hat S$ restricted to it.
3. For a group of symmetries that do not commute with each other (e.g. the square's rotations and mirrors), no single basis diagonalizes all of them; the eigenspaces of $\hat A$ instead carry representations of the group, and representation theory predicts degeneracies (defined with examples in class, no proofs; vocab).

**Worked example** (taught directly, using sources/18.303/waveguide.pdf#p3). Tube $[0,L]$ with Dirichlet walls, mirror $\hat Mu(x)=u(L-x)$: it commutes with $d^2/dx^2$ and preserves $u(0)=u(L)=0$. On the modes, $\hat M\sin\frac{n\pi x}L=\sin(n\pi-\frac{n\pi x}L)=(-1)^{n+1}\sin\frac{n\pi x}L$: even about the centre for odd $n$, odd for even $n$. A source $\delta(x-L/2)$ is even, so it has zero overlap with every odd mode: only odd $n$ are excited, exactly what the explicit computation $c_n\propto\sin(n\pi/2)$ gives.

## Variants and scaling up

- **Planewaves, bands and Bloch** (handout §1.2, sources/18.303/wave_equation.pdf#p3-p4): $\hat D\hat T_{\mathbf d}=\hat T_{\mathbf d}\hat D$ gives $W_0e^{i(\mathbf k\cdot\mathbf x-\omega t)}$ with bands $\omega_n(\mathbf k)$; eigenfunctions can be chosen to transform as irreducible representations of the symmetry group; discrete translations give Bloch-Floquet waves $W_{\mathbf k,n}(\mathbf x)e^{i[\mathbf k\cdot\mathbf x-\omega_n(\mathbf k)t]}$ with $W_{\mathbf k,n}$ periodic, solving $\omega_n W=ie^{-i\mathbf k\cdot\mathbf x}\hat De^{i\mathbf k\cdot\mathbf x}W$.
- **Waveguides**: continuous translation in $z$ gives $u_k(\mathbf x_\perp)e^{ikz}$ and the reduced operator $\hat A_k$ ([[waveguide-modes-evanescent]]; sources/18.303/waveguide.pdf#p1; sources/18.303/slow_wave.pdf#p2-p3, footnote 5).
- **Discrete grids**: translation-invariant stencils are diagonalized by $e^{ikm}$ (sources/18.303/Lecture22.pdf#p1); on a periodic grid the matrices are circulant and the DFT diagonalizes them [other semester] (sources/18.303/github-2023/lecture_notes/lecture_17.pdf#p3; [[fft-dft]]).
- **Green's functions**: translation and rotation invariance give $G(\mathbf x,\mathbf x')=G(\mathbf x-\mathbf x',0)=g(|\mathbf x-\mathbf x'|)$ (sources/18.303/Lecture17.pdf#p1; [[greens-functions-distributions]]).
- **Learned operators**: translation-equivariant linear operators are Fourier multipliers, which is why FNO parametrizes its kernel in Fourier space ([[fourier-neural-operator]]; taught directly).

## Recognition

- The domain and coefficients look the same after a reflection, rotation or shift: name the operator, check it commutes and preserves BCs, then solve one symmetry class at a time.
- A source or initial condition with a symmetry: only modes of the matching symmetry are excited.
- Unexpected degeneracies (equal eigenvalues) in a symmetric domain such as a square: group representations.

## Applications

- **Mirror symmetry, the square's symmetry group, translation**: even/odd solutions and separable $e^{ikz}$ solutions; representations defined with examples (sources/18.303/Lecture38.pdf#p1).
- **Planewaves / Bloch** from commuting translations (sources/18.303/wave_equation.pdf#p3-p4).
- **Centred $\delta$-source in a tube excites only odd $n$** (sources/18.303/waveguide.pdf#p3).
- **Von Neumann modes** $e^{ikm}$ (sources/18.303/Lecture22.pdf#p1).
- **Midterm P2** [exam, official solution]: the 2D Green's function of $-\nabla^2$ reduced by symmetry to $g(r)=c\ln r$, then $c=-1/2\pi$ from the distributional computation (sources/18.303/midterm.pdf#p1; sources/18.303/midtermsol.pdf#p1).

Further reading named in Lecture38.pdf#p1: Joannopoulos et al. ch. 3; SGJ's representation-theory summary (not local); Inui; Tinkham.

## Facets

- statement
- derivation
- recognition
- applications
- commuting-symmetry-operator
- preserves-bcs
- simultaneous-eigenfunctions
- parity
- translation-eikz
- bloch-vocab
- group-representations-vocab
- degeneracy-vocab

## Miss notes

<!-- lg.py and Claude append short notes here about what went wrong in reviews. -->
