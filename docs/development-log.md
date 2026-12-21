# Development log

An honest record of design choices, bugs caught during implementation and
verification, and remaining limitations for `cheb-approx@0.1.0`.

## Design choices

- **Zero external dependencies.** Everything — radix-2 Cooley-Tukey FFT,
  EISPACK-style `hqr` real upper-Hessenberg QR, symmetric tridiagonal `tql2`
  for Golub-Welsch, one-sided Jacobi SVD for AAA, and dense partial-pivoting
  elimination for spectral BVPs — is written directly over `moonbitlang/core`.
  All 33 tests compile and pass identically on `wasm`, `wasm-gc`, `js`, and
  `native`.
- **Single-domain smooth `Chebfun`.** Keeping each `Chebfun` as one Chebyshev
  expansion avoids piecewise bookkeeping while delivering exact `O(n)` spectral
  calculus and Clenshaw evaluation. Functions with sharp poles or corners are
  handled by the `rational` (AAA) and `quad` (Tanh-Sinh / QAGS) packages.
- **Independent cross-checking.** `integration/differential_test.mbt` includes
  a separate 2nd-order finite-difference Thomas solver to verify spectral BVP
  solutions, alongside 4-way quadrature checks and direct-vs-fast DCT-I tests.

## Bugs found during development (and how each was caught)

1. **`Chebfun::div` missed zero crossings between Chebyshev nodes.**
   On `[-1, 2]`, none of the Chebyshev-Lobatto nodes for `m = 16, 32, ...` hit
   `x = 0` exactly, so dividing by `x` kept refining up to degree 4096 instead
   of raising `DivisionByZero`. *Caught by:* `cheb/chebfun_test.mbt`. *Fix:*
   scan a dense Chebyshev probe grid for both near-zero magnitudes and sign
   changes before adaptive sampling.

2. **One-digit typo in `xgk[4]` of the 15-point Kronrod rule.**
   `quad_gk` integrated `x^2` on `[-1, 1]` to `0.66666666665478` (error
   `1.19e-11`) instead of machine precision. Computing moments `p = 0..22`
   showed an exponential decay from `-1.19e-11` (`p = 2`) down to `-3e-15`
   (`p = 22`), pointing directly to an interior node. `xgk[4]` had
   `0.586087235437...` instead of `0.586087235467...`. *Caught by:* `exp(x)`
   test in `quad/gk_gl_test.mbt` (`< 1e-13`). *Fix:* corrected `xgk[4]` against
   QUADPACK `qk15`; all even moments `0..22` now match to `<= 1.11e-16`.

3. **Tanh-Sinh weight factor of 2 and coupled endpoint underflow.**
   First, `1 / cosh^2(s) = 4 e^(-2s) / (1 + e^(-2s))^2` was coded with factor
   `2.0` instead of `4.0`. Second, `tanh_sinh_pair` aborted the entire loop
   when *either* `xl <= a` or `xr >= b`. For `x^(-0.8)` on `[0, 1]`, `1 - offset`
   rounded to `1.0` near `offset = 1e-16`, terminating integration before
   resolving the left singularity `[0, 1e-16]` (missing `~0.0028` of the exact
   integral `5`). *Caught by:* `quad/cc_ts_test.mbt`. *Fix:* changed weight
   factor to `4.0` and checked `xl > a` and `xr < b` independently; `x^(-0.8)`
   now reaches `5.000000000000002` (`err = 1.78e-15`) in 68 evaluations.

4. **Colleague-matrix tail conditioning and endpoint roots in `find_roots`.**
   On `sin(20x)` over `[0, pi]` (splitting threshold 48), dividing by tiny
   leading coefficients (`~1e-13`) inflated the last column of the colleague
   matrix and lost 4–5 roots. Lowering Boyd's bisection threshold to 24 fixed
   `sin(20x)` (all 21/21 roots), yet running `examples/function_calculus` on
   `sin(5x) * exp(-x)` over `[0, 2]` revealed only 2/4 roots (the trimmed
   degree 21 had `c[21] = -3.47e-12`, producing a `1e+11` last column).
   Trimming tiny tails (`1e-9` / `1e-10`) before QR, splitting when
   `|c[d]|/scale < 1e-7` for `d > 12`, polishing on the original untrimmed
   `Chebfun`, and explicitly checking exact endpoints `dom.a` / `dom.b`
   recovered all 4 roots `[0, 0.6283185307179586, 1.2566370614359172,
   1.8849555921538765]` to `<= 1e-15`. *Caught by:* reading the actual
   `moon run examples/function_calculus` output.

5. **AAA sample clustering on non-smooth `|x|`.**
   Uniform grids leave a gap around the corner `x = 0`, where poles of rational
   approximants to `|x|` cluster exponentially (Newman 1964). Switching the test
   grid to geometrically clustered points around `0` achieved `< 1e-5` max error
   across `[-1, 1]`.

## Use of AI

Code, tests, and documentation were authored with AI assistance using standard
textbook algorithms specified by the author. Every algorithm was validated
against analytical solutions, independent secondary methods, and runnable
examples; the bugs listed above document concrete checks where initial output
was caught and corrected.

## Known limitations

- Each `Chebfun` represents a single smooth polynomial; discontinuous or
  piecewise-smooth functions should be split manually into sub-domains.
- AAA operates on real sample sets and extracts real poles, residues, and
  zeros; complex poles via generalized arrowhead QZ remain out of scope.
- Spectral BVP solvers handle 1D scalar 2nd-order ODEs (linear, nonlinear, and
  linear eigenvalue BVPs); systems of coupled ODEs remain out of scope.

## v0.2.0 (2026-12-21)

Expanded `cheb-approx` from 4,605 to **6,558** MoonBit lines (5,276 non-test +
1,282 test; 46/46 passing on `wasm`, `wasm-gc`, `js`, and `native`):

- **`quad/tanh_sinh_endpoint.mbt`**: `quad_tanh_sinh_offset` passes
  cancellation-free `(x, delta_left, delta_right)` to the integrand, turning
  `∫_{-1}^1 1/sqrt(1-x^2) dx` from `err = 2.17e-8` (3,267 evals) into `err = 0`
  (71 evals).
- **`quad/oscillatory.mbt`**: Filon-Clenshaw-Curtis oscillatory quadrature
  (`quad_osc_pair`, `quad_osc_cos`, `quad_osc_sin`) with decoupled real modified
  Chebyshev moments (forward recurrence for `theta >= n`, partial-pivoted
  tridiagonal BVP solve for `theta < n`). Evaluation count is independent of
  `omega`: `∫_0^1 e^x [cos/sin](10000 x) dx` reaches `2.71e-20` / `1.08e-19`
  in 50 evaluations.
- **`rational/aaa_ext.mbt`**: analytic `real_poles_and_residues`,
  `real_zeros`, standalone Froissart `cleanup`, and `aaa_lawson` minimax IRLS
  refinement (reducing degree-2 max error on `1/(1+25x^2) + 0.05 cos(4x)` from
  `0.02112` to `0.01228`).
- **`bvp/eigen_bvp.mbt`**: `solve_eigen_bvp` for Sturm-Liouville and general
  1D differential eigenvalue BVPs with Dirichlet/Neumann/Robin BCs, reusing
  `hessenberg_real_eigenvalues` from `roots/`.

### Real bugs caught during v0.2.0 verification

1. **Direct Chebyshev `D2` QR polluted low-lying eigenvalues (`solve_eigen_bvp`).**
   Running EISPACK `hqr` directly on `-D2 + x^2 I` over `[-6, 6]` (`n = 57`)
   yielded `lambda_0 = 1.0000497`, distorted `lambda_1 = 3.0823` (filtered out
   by the residual guard, so `lambda = 3` disappeared!), and lost 6 of 55 real
   modes due to `O(n^4)` spurious spectral modes inflating backward QR error.
   *Fix:* apply shift-and-invert `(M - σI)^{-1}` (automatically perturbing `σ`
   if singular, e.g., Neumann-Neumann `λ = 0`), which maps physical low modes to
   dominant eigenvalues and collapses spurious high modes toward zero.
   Result: all 55/55 real modes recovered, `lambda_0 = 0.9999999999999982`
   (`err = 1.78e-15`), `lambda_1 = 3.000000000000215` (`err = 2.15e-13`).
2. **Spurious endpoint zero in `real_zeros`.**
   On `(x - 0.3)(x + 0.7)/(x^2 + 1)`, a near-endpoint Froissart doublet at
   `x ≈ 2.0` (`r(x) = 0.918`) passed the denominator threshold. *Fix:* require
   `|self.eval(z0)| <= 1e-6 * f_scale` before accepting a zero candidate.
3. **Over-aggressive `cleanup` on an exact low-degree rational.**
   On `(x^2 + 1)/(x^2 - 4)` (degree 2, `err = 2.22e-16`), `cleanup` dropped a
   support point due to a phantom numerical sign change in `D(x)`, degrading
   error to `0.473`. *Fix:* accept each support-point deletion only when the
   refitted residual stays within `max(cleanup_tol * f_scale, 100 * max_error)`.
