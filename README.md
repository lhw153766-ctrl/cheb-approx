# cheb-approx

[![mooncakes.io](https://img.shields.io/badge/mooncakes.io-0.2.0-blue)](https://mooncakes.io/docs/lhw153766-ctrl/cheb-approx)
[![CI](https://github.com/lhw153766-ctrl/cheb-approx/actions/workflows/ci.yml/badge.svg)](https://github.com/lhw153766-ctrl/cheb-approx/actions/workflows/ci.yml)
[![license](https://img.shields.io/badge/license-Apache--2.0-blue)](LICENSE)

Chebyshev spectral function approximation, adaptive quadrature, AAA rational
approximation, and 1D spectral boundary-value problem (BVP) solvers in pure
MoonBit. Zero dependencies beyond `moonbitlang/core`; runs identically on
`wasm`, `wasm-gc`, `js`, and `native`.

Package `lhw153766-ctrl/cheb-approx@0.2.0`.

5,341 lines of non-test MoonBit across 6 library packages and 4 runnable
examples, plus 3,416 lines of tests (60 tests passing on `wasm`, `wasm-gc`, `js`,
and `native`).

## Packages

| Package | Contents |
|---|---|
| `types` | `ApproxError`, validated `Domain` affine mapping (`[a, b] <-> [-1, 1]`), tolerance & finiteness guards |
| `cheb` | Chebyshev-Lobatto nodes, barycentric weights & evaluation, direct `O(n^2)` and fast radix-2 FFT `O(n log n)` DCT-I, Clenshaw evaluation, adaptive `Chebfun` (`standard_chop`), algebra (`add`/`sub`/`mul`/`div`/`map`/`compose`), spectral calculus (`diff`, `diff_n`, `cumsum`, `definite_integral`) |
| `roots` | Global rootfinding via Chebyshev colleague matrix + EISPACK `hqr` implicit double-shift QR + Boyd bisection + Newton polish, plus `find_extrema` |
| `quad` | Golub-Welsch Gauss-Legendre (`quad_gl`), adaptive Gauss-Kronrod `G7-K15` (`quad_gk`), Wynn-accelerated `quad_qags`, infinite/semi-infinite transforms (`quad_inf`, `quad_semi_inf_pos`, `quad_semi_inf_neg`), nested adaptive Clenshaw-Curtis (`quad_cc`), cancellation-free Tanh-Sinh (`quad_tanh_sinh` and endpoint-offset `quad_tanh_sinh_offset`), and Filon-Clenshaw-Curtis oscillatory integration (`quad_osc_pair`, `quad_osc_cos`, `quad_osc_sin`) |
| `rational` | Nakatsukasa-Sete-Trefethen AAA barycentric rational approximation with one-sided Jacobi SVD, AAA-Lawson minimax IRLS (`aaa_lawson`), standalone Froissart-doublet cleanup (`cleanup`), analytic pole/residue extraction (`real_poles`, `real_poles_and_residues`), and real zeros (`real_zeros`) |
| `bvp` | Trefethen Chebyshev spectral differentiation matrix, `BoundaryCond` (`Dirichlet`/`Neumann`/`Robin`), adaptive linear BVP solver (`solve_linear_bvp`), damped Newton nonlinear BVP solver (`solve_nonlinear_bvp`), and shift-and-invert Sturm-Liouville / spectral eigenvalue BVP solver (`solve_eigen_bvp`) |

## What's new in 0.2.0

- **Endpoint-offset Tanh-Sinh quadrature** (`quad/tanh_sinh_endpoint.mbt`): passes cancellation-free `(x, delta_left, delta_right)` to the integrand, cutting `∫_{-1}^1 1/sqrt(1-x^2) dx` from `err = 2.17e-8` (3,267 evals) down to `err = 0` (71 evals).
- **Filon-Clenshaw-Curtis oscillatory quadrature** (`quad/oscillatory.mbt`): computes `∫_a^b f(x) cos(ωx) dx` and `∫_a^b f(x) sin(ωx) dx` via stable modified Chebyshev moments (forward recurrence for `θ >= n`, pivoted tridiagonal solve for `θ < n`), keeping evaluation count independent of `ω`.
- **AAA-Lawson minimax, Froissart cleanup & analytic residues** (`rational/aaa_ext.mbt`): `aaa_lawson` IRLS refinement over the barycentric linearization, standalone `cleanup` with error-budget guard, analytic `real_poles_and_residues` (`N(p) / D'(p)`), and `real_zeros`.
- **Shift-and-invert spectral eigenvalue BVP solver** (`bvp/eigen_bvp.mbt`): solves `a2 u'' + a1 u' + a0 u = λ w u` with homogeneous Dirichlet, Neumann, or Robin BCs using boundary Schur elimination, shift-and-invert `(M - σI)^{-1}` + Householder + EISPACK `hqr`, shifted inverse iteration, and `L2` normalization.

## Install

```text
import {
  "lhw153766-ctrl/cheb-approx@0.2.0",
}
```

## Measured examples

All four examples are self-contained and reproducible from the repository root.

### 1. Adaptive calculus, roots, and extrema (`moon run examples/function_calculus`)

```text
f(x) = sin(5x) * exp(-x) on [0, 2]
  Chebfun degree     : 24
  max |f'(x) err|    : 3.730349362740526e-13
  definite integral  : 0.21697712178252324  (err = 8.326672684688674e-17)
  cumsum(2.0)        : 0.2169771217825233
  roots found (4)    : [0, 0.6283185307179586, 1.2566370614359172, 1.8849555921538765]
  global max         : f(0.2746801533890032) = 0.745060012641511
  global min         : f(0.9029986841069627) = -0.39748064389243354
  critical points    : 3
```

### 2. Singular & improper quadrature (`moon run examples/singular_quadrature`)

```text
Singular and improper quadrature benchmark
  int_0^1 x^(-0.8) dx [Tanh-Sinh] : 5.000000000000002  (err = 1.7763568394002505e-15, evals = 85)
  int_0^1 ln(x) dx    [Tanh-Sinh] : -0.9999999999999999  (err = 1.1102230246251565e-16, evals = 61)
  int_0^1 ln(x) dx    [QAGS]      : -1.0000000000000002  (err = 2.220446049250313e-16, evals = 945)
  int_0^1 x^(-1/2) dx [Tanh-Sinh] : 2  (err = 0, evals = 71)
  int_0^1 x^(-1/2) dx [QAGS]      : 2.0000000000000004  (err = 4.440892098500626e-16, evals = 945)
  int_0^inf e^(-x^2)  [GK inf]    : 0.886226925452758  (err = 1.1102230246251565e-16, evals = 195)
  int_-inf^inf 1/(1+x^2) [GK inf] : 3.141592653589793  (err = 0, evals = 165)
```

### 3. AAA rational compression, pole detection, and spectral BVPs (`moon run examples/rational_and_bvp`)

```text
Sharp Runge peak f(x) = 1 / (1 + 1000 x^2) on [-1, 1]
  Chebfun degree : 729 (tol=1e-10)
  AAA degree     : 2 (max_err = 2.914335439641036e-16)
Analytic continuation of (x^2 + 1)/(x^2 - 4) sampled only on [-1, 1]
  AAA degree     : 2, poles found on [-3, 3] = [-1.9999999999995772, 1.9999999999995772]
Boundary-layer BVP: 0.01 u'' - u' = 0, u(0)=0, u(1)=1
  degree = 64, converged = true, max_err = 2.220446049250313e-15
Nonlinear Bratu BVP: u'' + exp(u) = 0, u(0)=u(1)=0
  iters = 3, converged = true, residual = 7.083222897108499e-14, u(0.5) = 0.1405392144004689
```

### 4. Double-endpoint Tanh-Sinh, oscillatory integration, AAA-Lawson, and quantum harmonic oscillator (`moon run examples/spectral_eigen_and_osc`)

```text
1. Double-endpoint singularity int_{-1}^1 1/sqrt(1-x^2) dx = pi
   standard Tanh-Sinh : 3.1415926319069563  (err = 2.1682836859326926e-8, evals = 3267)
   offset   Tanh-Sinh : 3.141592653589793  (err = 0, evals = 71)
2. Oscillatory integral int_0^1 e^x [cos/sin](10000 x) dx
   cos err = 2.710505431213761e-20, sin err = 1.0842021724855044e-19, evals = 50
3. AAA-Lawson minimax & analytic residues
   deg 2: plain max_err = 0.021118096800984677, lawson max_err = 0.01227626318738606
   (x^2+1)/(x^2-4) poles & residues: (-1.9999999999995772, -1.2499999999988705), (1.9999999999995772, 1.249999999998873)
4. Quantum harmonic oscillator -u'' + x^2 u = lambda u on [-6, 6]
   lambda_0 = 0.9999999999999982  (err = 1.7763568394002505e-15, res = 8.4607306174755e-15)
   lambda_1 = 3.000000000000215  (err = 2.149391775674303e-13, res = 1.08939818174036e-14)
   lambda_2 = 5.000000000007341  (err = 7.340794638821535e-12, res = 1.3843289232977655e-14)
   lambda_3 = 7.000000000160928  (err = 1.60928159687046e-10, res = 2.5231053768211237e-14)
```

All four examples are self-contained and reproducible from the repository root.

## Performance

Measured 2026-12-23 with `moon bench --target wasm-gc --release`, one package at
a time (`-p lhw153766-ctrl/cheb-approx/<pkg>`). Values are the mean ± σ printed
by the benchmark tool.

### Chebyshev transforms and evaluation (`cheb`)

| benchmark | time (mean ± σ) |
|---|---|
| `dct1_direct n=16` | 3.16 µs ± 166.62 ns |
| `dct1_fast n=16` | 524.46 ns ± 17.08 ns |
| `dct1_direct n=64` | 52.56 µs ± 2.01 µs |
| `dct1_fast n=64` | 2.23 µs ± 42.80 ns |
| `dct1_direct n=256` | 1.15 ms ± 293.47 µs |
| `dct1_fast n=256` | 12.72 µs ± 3.57 µs |
| `dct1_direct n=1024` | 23.69 ms ± 1.74 ms |
| `dct1_fast n=1024` | 69.23 µs ± 9.91 µs |
| `clenshaw_eval degree 128` | 229.81 ns ± 6.98 ns |
| `barycentric_eval degree 128` | 268.67 ns ± 22.80 ns |

Here `n` is the number of polynomial intervals, so `dct1_fast` uses
`N = n + 1` points with `n` a power of two (17, 65, 257, 1025 values).

### Quadrature (`quad`)

Integrand `exp(-x^2) cos(3x)` on `[-1, 1]` (`tol = 1e-11`); oscillatory case
`exp(x)` on `[0, 1]` with `omega = 20`.

| benchmark | time (mean ± σ) |
|---|---|
| `quad_gl n=32` | 106.63 µs ± 1.88 µs |
| `quad_gk` | 2.43 µs ± 80.84 ns |
| `quad_cc` | 36.31 µs ± 1.89 µs |
| `quad_tanh_sinh` | 6.14 µs ± 85.58 ns |
| `quad_tanh_sinh_offset` | 6.55 µs ± 262.44 ns |
| `quad_osc_pair, omega=20` | 7.03 µs ± 355.87 ns |

### Rational approximation on the Runge spike (`rational`)

`f(x) = 1 / (1 + 1000 x^2)` on `[-1, 1]`, 201 uniform samples for AAA;
evaluation at `x = 0.123456789`.

| benchmark | time (mean ± σ) |
|---|---|
| `aaa construct (201 samples)` | 19.38 µs ± 619.87 ns |
| `aaa_lawson construct (201 samples)` | 522.52 µs ± 4.93 µs |
| `Chebfun::new construct` | 68.78 µs ± 5.03 µs |
| `aaa eval` | 11.56 ns ± 2.35 ns |
| `aaa_lawson eval` | 10.40 ns ± 1.02 ns |
| `Chebfun eval` | 979.72 ns ± 18.09 ns |

### BVP solvers (`bvp`)

| benchmark | time (mean ± σ) |
|---|---|
| `solve_linear_bvp u''-u=0 on [0,1]` | 12.70 µs ± 483.36 ns |
| `solve_nonlinear_bvp Bratu on [0,1], n=33` | 133.42 µs ± 2.98 µs |
| `solve_eigen_bvp -u''=lambda u on [0,pi], k=4, n=37` | 1.30 ms ± 34.19 µs |

### Local hotspot optimization (no semantic or precision change)

`cheb_points_on` now computes and maps the Chebyshev-Lobatto nodes directly
into the target domain, instead of allocating an intermediate unit-domain
node array and mapping it in a second loop. The arithmetic per node is
unchanged. Measured before → after on the same machine (`wasm-gc --release`):

| benchmark | before | after |
|---|---|---|
| `Chebfun::new` construct Runge spike | 72.62 µs | 68.78 µs |
| `solve_linear_bvp u''-u=0 on [0,1]` | 13.38 µs | 12.70 µs |
| `solve_nonlinear_bvp Bratu on [0,1], n=33` | 141.49 µs | 133.42 µs |
| `solve_eigen_bvp -u''=lambda u on [0,pi], k=4, n=37` | 1.33 ms | 1.30 ms |

## Non-goals

- Piecewise smooth ("splitting") multi-domain Chebfun representations (each
  `Chebfun` is a single smooth Chebyshev expansion on `[a, b]`).
- 2D/3D Chebyshev tensor approximations or Chebfun2/3.
- Complex-valued domains, contour integrals, or complex AAA poles.
- Time-dependent PDEs or IVP ODE integrators (see `noweizongqing/numsolve`).

## Ecosystem boundary

See [COMPARISON.md](COMPARISON.md) for the 2026-12-19 registry-wide scan across
all 4,596 unique modules on `mooncakes.io`.

## Development log

See [docs/development-log.md](docs/development-log.md) for design trade-offs
and the real numerical bugs caught and fixed during development.

## License

Apache-2.0. See [LICENSE](LICENSE).
