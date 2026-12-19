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
- `quad_tanh_sinh` receives `f(x)` rather than endpoint offset `delta`, so
  integrands with singularities at both nonzero/unit endpoints such as
  `1 / sqrt(1 - x^2)` on `[-1, 1]` are limited to `~sqrt(eps) = 1e-8` when
  `1 - x^2` suffers cancellation directly in `x`.
- AAA works on real sample sets and detects real poles via denominator sign
  changes; complex poles and Froissart cleanup are not yet exposed.
- Spectral BVP solvers handle 1D scalar 2nd-order ODEs; systems of coupled ODEs
  and eigenvalue BVPs are out of scope.
