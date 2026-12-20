---
id: trapezoid-aliasing-chebyshev
title: Spectral quadrature: the trapezoidal rule by aliasing, Clenshaw-Curtis and Chebyshev approximation
areas: [18.335]
prereqs: [eigenfunction-expansion, fft-dft]
confusable: [gaussian-quadrature-orthogonal-polynomials]
shares_idea: [fft-dft, eigenfunction-expansion, chebyshev-acceleration, gaussian-quadrature-orthogonal-polynomials]
sources: [sources/18.335/lec33_1.pdf#p1-p11, sources/18.335/lec33_2.pdf#p1-p3, sources/18.335/course-pages.txt#lec33, sources/18.335/course-pages.txt#lec34, sources/18.335/course-pages.txt#lec35, sources/18.335/course-pages.txt#lec36, sources/18.335/github-fall2025/notes/Three-Ways-To-Solve-Least-Squares.ipynb#cell16-#cell19 [F25 only]]
---

## Statement

The move: to analyse (or design) a quadrature rule, expand the integrand in a cosine series and ask which modes the rule integrates exactly. The trapezoidal rule integrates every mode except the aliased ones, so its error is a tail sum of Fourier coefficients, and the coefficients decay as fast as the integrand is smooth at the endpoints. To make any smooth $f$ on $[-1,1]$ behave like an even periodic function, substitute $x=\cos\theta$. That gives exponential convergence (Clenshaw-Curtis quadrature, Chebyshev approximation).

Notation (lec33_1 section 2.3): on $[0,\pi]$, $I=\int_0^\pi f(x)\,dx$, $f(x)=\frac{a_0}{2}+\sum_{k\ge1}a_k\cos kx$, $a_k=\frac2\pi\int_0^\pi f(x)\cos kx\,dx$. The composite trapezoidal rule with $N$ intervals ($x_n=n\pi/N$) is
$$I_N=\frac{\pi}{N}\Big[\frac{f(0)+f(\pi)}{2}+\sum_{n=1}^{N-1}f\big(\tfrac{n\pi}{N}\big)\Big].$$

$$\boxed{I_N-I=\pi\sum_{m=1}^{\infty}a_{2mN}}$$

(lec33_1 p6). Decay of the coefficients, by repeated integration by parts (lec33_2 p3), with $\pm$ meaning $-$ for even $k$ and $+$ for odd $k$:
$$a_k=-\frac{2}{\pi k^2}\big[f'(0)\pm f'(\pi)\big]+\frac{2}{\pi k^4}\big[f'''(0)\pm f'''(\pi)\big]-\cdots$$

Read it as: error of the trapezoidal rule = what the rule cannot tell from a constant, namely the modes $\cos(2mN x)$ (they take the value 1 at every grid point). Smoothness of the integrand and its odd derivatives at the two endpoints decide how fast those modes' coefficients die. Clenshaw-Curtis (lec33_1 section 3, p7-p8): with $x=\cos\theta$,
$$I=\int_{-1}^1f(x)\,dx=\int_0^\pi f(\cos\theta)\sin\theta\,d\theta=a_0+\sum_{k\ge1}\frac{2a_{2k}}{1-(2k)^2},\qquad a_k=\frac2\pi\int_0^\pi f(\cos\theta)\cos k\theta\,d\theta,$$
where each $a_k$ is computed by the trapezoidal rule on the same $N+1$ values $f(\cos\frac{n\pi}N)$ (a discrete cosine transform, $O(N\log N)$ by FFT).

## Why it works

**The exact integral.** $\int_0^\pi\cos kx\,dx=0$ for $k\ge1$, so $I=\frac{a_0\pi}{2}$ (lec33_1 p5).

**The trapezoidal rule on one mode.** Put the series into $I_N$. The constant term $a_0/2$ gives exactly $\frac{\pi a_0}{2}=I$ (weights sum to $\pi$). Each mode gives $\frac\pi N a_kS_k$ with
$$S_k=\frac{\cos0+\cos k\pi}{2}+\sum_{n=1}^{N-1}\cos\frac{nk\pi}{N},$$
so $I_N=I+\frac\pi N\sum_{k\ge1}a_kS_k$ (lec33_1 p6).

**Claim: $S_k=0$ unless $k=2mN$, and then $S_k=N$** (lec33_1 Problem 1; no official solution; argument below is taught directly from the hint). Let $\theta=k\pi/N$ and write $S=\sum_{n=0}^N{}'\cos n\theta$ (primes: half weight at the two ends). Use $\cos n\theta\cos\theta=\frac12[\cos(n+1)\theta+\cos(n-1)\theta]$ and sum with the same weights. After shifting indices every interior term of $S$ reappears, and the leftover boundary terms are $\frac12[\cos(N+1)\theta-\cos(N-1)\theta]$, which is $0$ because $N\theta=k\pi$ gives $\cos(k\pi+\theta)=\cos(k\pi-\theta)$. Hence $S\cos\theta=S$, so $S=0$ unless $\cos\theta=1$, i.e. $k\pi/N\in2\pi\mathbb Z$, i.e. $k=2mN$. At $k=2mN$ every cosine is 1 and $S=\frac12+(N-1)+\frac12=N$. The $N$ cancels the $\frac\pi N$: this is the boxed formula.

**Rate.** If $a_k\approx c/k^2$ (generic: $f'(0)\pm f'(\pi)\ne0$), then
$$I_N-I\approx\pi\sum_{m\ge1}\frac{c}{(2mN)^2}=\frac{\pi c}{4N^2}\cdot\frac{\pi^2}{6}=\frac{\pi^3c}{24N^2}$$
(Euler's $\sum1/m^2=\pi^2/6$; lec33_1 p7). Matches the crude local argument: error per interval $\sim\Delta x^3f''$, times $N$ intervals, is $N^{-2}$ (lec33_1 p3). If $f'$ vanishes at both ends, $a_k\sim k^{-4}$ and the error is $N^{-4}$; if $f'''$ vanishes too, $N^{-6}$. Only the even-$k$ coefficients matter, so it suffices that $f',f''',\dots$ be periodic ($f'(0)=f'(\pi)$ etc.). If all odd derivatives agree at the endpoints (e.g. $f$ smooth and $\pi$-periodic, or even about both ends) the error is smaller than any power of $1/N$; for analytic $f$ it is exponential, but that last step needs complex analysis (lec33_1 footnote 3; lec33_2 p3 footnote). The experiments (lec33_1 p4-p5): $e^{\sin[(x+1)^2+2\cos(4x+1)]}$ shows $N^{-2}$, while the $\pi$-periodic $e^{\sin[\sin^2(x+1)+2\cos(4x+1)]}$ is exponentially accurate ("a miracle?").

**Why $x=\cos\theta$ fixes everything.** $g(\theta)=f(\cos\theta)$ satisfies $g(-\theta)=g(\theta)$ and $g(\pi-\theta)=g(\pi+\theta)$, so it is even about both endpoints and all odd derivatives vanish there: its cosine coefficients $a_k$ decay super-fast for smooth $f$ (lec33_1 p7). The catch is the factor $\sin\theta$ (odd) in the integral, which would spoil the evenness, so do not apply the trapezoidal rule to $g\sin\theta$. Instead expand $g=\frac{a_0}2+\sum a_k\cos k\theta$ and integrate each mode exactly: $\int_0^\pi\cos k\theta\sin\theta\,d\theta=\frac{2}{1-k^2}$ for even $k$ and $0$ for odd $k$, which gives the stated series (check: $f=1$ has $a_0=2$ and $I=2$). Three facts make the coefficient computation cheap (lec33_1 p8): the integrand $g\cos k\theta$ is even about the ends, so the trapezoidal rule for $a_k$ converges super-fast; the $a_k$ themselves decay super-fast, so about $N$ of them are enough; and $f$ is evaluated at the same $N+1$ points for every $k$. The sums are a DCT-I ([[fft-dft]]), so the total is $O(N\log N)$. The only thing that spoils it is a singularity or discontinuity of $f$ inside the interval.

**Aliasing view of the coefficients** (taught directly; same mode counting as above). Applying the $N$-interval trapezoidal rule to $g\cos k\theta$ ($0\le k<N$) returns $\tilde a_k=a_k+\sum_{m\ge1}(a_{2mN-k}+a_{2mN+k})$: the computed coefficient is contaminated by the modes that look like $\cos k\theta$ on the grid. This is why one computes only about $N$ coefficients, and why the error of the computed $a_k$ is of the same order as the neglected tail.

**Chebyshev polynomials** (lec33_1 p8-p9). In the original variable, $\cos(k\cos^{-1}x)=T_k(x)$, with $T_0=1$, $T_1=x$, $T_2=2x^2-1$, $T_{k+1}=2xT_k-T_{k-1}$ (angle-addition identity). So the cosine series of $f(\cos\theta)$ is a polynomial series $f(x)=\frac{a_0}2+\sum a_kT_k(x)$; the $T_k$ stay in $[-1,1]$ on $[-1,1]$ and have all $k$ roots there; coefficients computed by FFT; once $f$ is a polynomial, integration, differentiation and root-finding are easy.

## Variants and scaling up

- **Simpson's rule through the same lens** (lec33_1 Problem 2; no official solution; worked here from the hint, taught directly). Composite Simpson is $\tilde I_N=\frac23I_N+\frac{2\pi}{3N}\sum_{n\text{ odd}}f(\tfrac{n\pi}N)$. Using $\sum_{n\text{ odd}}\cos\frac{nk\pi}{N}=\frac N2(-1)^m$ for $k=mN$ and $0$ otherwise (given in the problem), one gets
$$\tilde I_N=I+\frac\pi3\big[-a_N+3a_{2N}-a_{3N}+3a_{4N}-\cdots\big].$$
With $a_k\approx c/k^2$ the bracket is $\frac{c}{N^2}\big[-\sum_{m\text{ odd}}m^{-2}+3\sum_{m\text{ even}}m^{-2}\big]=\frac{c}{N^2}\big[-\frac{\pi^2}8+3\cdot\frac{\pi^2}{24}\big]=0$, so the $N^{-2}$ term cancels and the next term in the integration-by-parts series ($a_k\sim k^{-4}$) leaves error $\sim N^{-4}$. Check on $f=e^x$: the error ratio between $N=100$ and $N=200$ should be $2^4=16$.
- **Nested rules and error estimates.** Clenshaw-Curtis points for $N$ are reused for $2N$, so the difference between consecutive rules is an a-posteriori error estimate; p-adaptive (raise $N$) versus h-adaptive (subdivide) strategies (course-pages L34). Weights can be precomputed by a DCT through a transposition trick, so that each later integral is a dot product (course-pages L34; only described in the summary).
- **Weighted integrals** $\int w f$ with a nasty weight: weighted Clenshaw-Curtis expands only $f$ and computes the weight integrals $\int w(\cos\theta)\cos k\theta\sin\theta\,d\theta$ once (course-pages L36). The alternative that builds the weight into the nodes is [[gaussian-quadrature-orthogonal-polynomials]]. Gauss versus Clenshaw-Curtis is nearly a tie per point for most $f$ (Trefethen, SIAM Review 2008, named in course-pages L34 and L36; not read).
- **Chebyshev approximation** (course-pages L35): interpolating at Chebyshev points gives exponential accuracy in the degree for smooth $f$, then root-finding, minimization, integration and ODEs are done on the polynomial (ApproxFun, chebfun). The same $T_k$ and recurrence give Chebyshev acceleration of iterative methods ([[chebyshev-acceleration]]), and a Chebyshev basis at Chebyshev points makes polynomial least squares well conditioned, unlike monomials ([[conditioning-condition-number]]; Fall 2025 notebook, **[F25 only]**).
- **Bridge to the eigenfunction picture** ([[eigenfunction-expansion]]): cosines are the Neumann eigenfunctions of $-d^2/dx^2$ on $[0,\pi]$, and "coefficient decay is controlled by smoothness plus boundary behaviour" is the same fact as the spectral-accuracy statements there.

## Recognition

- An integral of a smooth function over a finite interval, with function values cheap: use Clenshaw-Curtis or Gauss, not Newton-Cotes.
- An integral of a periodic (or even-about-the-ends) smooth function over a full period: the plain trapezoidal rule is already spectrally accurate; do not "improve" it with Simpson.
- "Why does the error go like $N^{-2}$ here but exponentially there?": look at $f'$, $f'''$ at the endpoints.
- A question about how many sample points resolve a function, or why a sampled mode looks like a lower one: aliasing, $k\leftrightarrow2mN\pm k$.
- A polynomial fit on an interval that must stay well conditioned: Chebyshev points and basis.

## Applications

- Experiments showing $N^{-2}$ versus exponential convergence (sources/18.335/lec33_1.pdf#p4-p5); crude local-error argument (sources/18.335/lec33_1.pdf#p3). Lecture-only; no official solutions to the two homework problems.
- [homework in notes] Prove $S_k=0$ unless $k=2mN$, via $S_k\cos(k\pi/N)=S_k$ (sources/18.335/lec33_1.pdf#p10 Problem 1). No official solution; argument above.
- [homework in notes] Composite Simpson's error is $\frac\pi3[-a_N+3a_{2N}-a_{3N}+3a_{4N}-\cdots]$; the $N^{-2}$ term cancels using Euler's sums, leaving $N^{-4}$; check on $e^x$ (sources/18.335/lec33_1.pdf#p10-p11 Problem 2). No official solution; worked above.
- Worked example: $f(x)=x$ on $[0,\pi]$ has $a_0=\pi$ and $a_k=-\frac{4}{\pi k^2}$ for odd $k$, $0$ for even $k$ (integration by parts, from $f'(0)=1\ne0$), which is the generic $k^{-2}$ decay and gives trapezoid error of order $N^{-2}$ (sources/18.335/lec33_2.pdf#p1-p3).
- Chebyshev polynomials and the recurrence (sources/18.335/lec33_1.pdf#p8-p9); Chebyshev-based tools for root-finding, minimization, integration, ODEs (sources/18.335/course-pages.txt#lec35).
- Clenshaw-Curtis nesting, DCT weights, adaptive p/h strategies (sources/18.335/course-pages.txt#lec34); weighted Clenshaw-Curtis (sources/18.335/course-pages.txt#lec36).
- Cosine-series decay argument as a worked instance of [[eigenfunction-expansion]] (sources/18.335/lec33_2.pdf#p3).

## Facets

- statement
- derivation
- recognition
- applications
- trapezoid-cosine-series-error
- aliasing-only-multiples-of-2N
- integration-by-parts-decay
- odd-derivatives-at-endpoints
- analytic-periodic-exponential
- cos-substitution-periodizes
- clenshaw-curtis-formula
- dct-weights-transposition
- chebyshev-polynomials-recurrence
- chebyshev-interpolation-exponential
- nested-rules-error-estimate
- composite-simpson-error
- euler-maclaurin (vocab)

## Miss notes

<!-- lg.py and Claude append short notes here about what went wrong in reviews. -->
