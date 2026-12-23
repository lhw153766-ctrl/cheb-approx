# Ecosystem comparison and duplicate check (2026-12-19)

Before building `cheb-approx`, the live `mooncakes.io/api/v0/modules` registry
index (**4,598 entries / 4,596 unique modules**) was queried on 2026-12-19.

## Search terms scanned

Case-insensitive regex scan across `name`, `description`, and `keywords`:

`cheb | barycentric | clenshaw | quadrature | gauss.?legendre | kronrod | tanh.?sinh | romberg | cubature | colleague | aaa.?alg | pade | chebfun`

## Results

Only two unrelated false-positive matches appeared in the entire registry:

| Module | Why it is unrelated |
|---|---|
| `moonbitstack/moonvec@0.2.3` | Matched substring inside general linear algebra description (dense N-D arrays / ufuncs / linalg; not spectral approximation, adaptive quadrature, AAA, or spectral BVP). |
| `Rz-coder8848/moonsign@0.25.0` | PDF PAdES/CMS signing library (matched `pade` inside `PAdES`). |

Zero existing modules on `mooncakes.io` implement:

- adaptive Chebyshev function approximation (`Chebfun` + `standardChop` + algebra + spectral calculus),
- global colleague-matrix rootfinding via Francis double-shift QR,
- Gauss-Kronrod `G7-K15` / QAGS / nested Clenshaw-Curtis / cancellation-free Tanh-Sinh double-exponential quadrature,
- Nakatsukasa-Sete-Trefethen AAA rational approximation with one-sided Jacobi SVD and pole detection, or
- 1D Chebyshev spectral collocation linear & nonlinear BVP solvers.

## Adjacent numerical libraries (complementary, non-overlapping)

| Module | Domain | Relationship to `cheb-approx` |
|---|---|---|
| `noweizongqing/numsolve@0.6.0` | ODE IVP integration with dense output, events, root finding, and interpolation | Complementary: IVPs in time vs spectral function calculus, quadrature, rational approximation, and BVPs in space. |
| `laplaceliu/tycho_nurbs@0.1.1` / `bobzhang/ocp_gordon@0.1.1` | Geometric B-spline / NURBS curves and Gordon surfaces | Complementary: CAD/geometry splines vs global Chebyshev/rational numerical analysis. |
| `ks250206/moonScienceCore@0.6.0` | General scientific foundation (data types, dense linalg, FFT, special functions, curve fitting) | Complementary: general scientific utilities vs dedicated spectral approximation, quadrature suite, AAA, and BVP. |
| `lhw153766-ctrl/sparse-linalg@0.2.0` | Sparse matrices, direct/iterative linear solvers, Lanczos eigenvalues | Complementary sibling library (both zero-dependency, `target all`). |
| `moonbitstack/moonsym@0.1.1` | Symbolic computer algebra system (CAS) | Complementary: exact symbolic manipulation vs floating-point spectral/numerical computing. |

## Verification strategy

Rather than trusting isolated unit assertions, `integration/differential_test.mbt`
cross-verifies every major module against an independent method:

1. **4-way quadrature agreement** (`Chebfun::definite_integral`, `quad_gk`,
   `quad_cc`, `quad_tanh_sinh`) on the same integrands.
2. **Direct `O(n^2)` vs fast `O(n log n)` DCT-I** on pseudo-random vectors.
3. **FTC both ways**: `diff(cumsum(f)) ≈ f` and `cumsum(diff(f)) ≈ f - f(a)`.
4. **Roots vs fine-grid sign-change bracketing** and extrema vs `f'`.
5. **Spectral BVP vs independent 2nd-order finite-difference Thomas solver**.
6. **AAA rational vs Chebfun** on smooth functions and sharp Runge peaks.

## v0.3.0 capability additions (in-tree, 2026-12-23)

The 0.3.0 development line extends the library inside the same checked
capability areas, with no new external dependency:

- `PiecewiseChebfun` automatic splitting (`new_splitting`, `from_breaks`) and
  piecewise calculus/algebra — the 2026-12-19 scan found no MoonBit module with
  adaptive piecewise Chebyshev splitting.
- Jump-aware `find_roots_piecewise`, filtering pseudo-roots at discontinuities.
- Golub-Welsch weighted Gauss-Jacobi, Gauss-Laguerre, and Gauss-Hermite rules
  (both integrators and node/weight accessors).
- Nested 2D adaptive Gauss-Kronrod quadrature (`quad_2d`).
- Analytic derivative evaluation for AAA rational approximants
  (`AaaApprox::eval_deriv`), including exact support points.

The registry-wide scan quoted above remains the latest full query; no claim is
made that the v0.3.0 names were re-searched across the live registry.
