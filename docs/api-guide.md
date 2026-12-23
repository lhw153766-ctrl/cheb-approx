# API selection guide

A task-oriented map from "what are you trying to compute" to the right
`cheb-approx` routine. Every snippet uses the public API and the same
conventions as the runnable examples in `examples/`.

## 1. Function approximation: `Chebfun` vs `PiecewiseChebfun` vs `AaaApprox`

| Function looks like | Use | Why |
|---|---|---|
| Smooth on the whole interval (analytic, or a few oscillations) | `@cheb.Chebfun::new` | Spectral convergence; `O(n)` `diff`, `cumsum`, `definite_integral`; global rootfinding |
| Smooth with a kink, corner, jump, or boundary layer at an unknown location | `@cheb.PiecewiseChebfun::new_splitting` | Recursively splits only where the local Chebyshev series refuses to chop; keeps each piece low degree |
| Non-smoothness locations already known | `@cheb.PiecewiseChebfun::from_breaks` | Builds one `Chebfun` per segment without searching for breaks |
| Sharp pole / Runge peak, or you need a rational approximation plus poles/residues | `@rational.aaa` / `@rational.aaa_function` / `@rational.aaa_lawson` | Rational degree stays small where a polynomial degree explodes; supports analytic poles, residues, zeros, and derivatives |

Notes:

- `Chebfun` is a single smooth expansion. Multiplying or composing two
  high-degree `Chebfun`s raises the degree (and refuses to exceed
  `MAX_DEGREE`); use a `PiecewiseChebfun` or AAA when the result is localized.
- `PiecewiseChebfun::new_splitting(f, domain, tol?, max_splits?,
  max_piece_degree?)` splits only when a single piece cannot meet `tol` within
  `max_piece_degree`. Jumps and kinks are located automatically; at a break the
  point value is taken from the piece to its right, and evaluation outside the
  domain extrapolates the first/last piece.
- `PiecewiseChebfun` supports `add`, `sub`, `scale`, `diff`, `cumsum`,
  `definite_integral`, `eval`, and `from_breaks` (explicit partitions), but not
  multiplication/composition of two piecewise functions.

```moonbit
let unit = @types.Domain::unit()
let f = x => @math.sin(5.0 * x) * @math.exp(-x)

// Smooth on the whole interval:
let cf = @cheb.Chebfun::new(f, domain=@types.Domain::new(0.0, 2.0))

// Automatic splitting for |x| + Heaviside(x - 0.5):
let pf = @cheb.PiecewiseChebfun::new_splitting(
  x => Double::abs(x) + (if x < 0.5 { 0.0 } else { 1.0 }),
  unit,
)
println(pf.num_pieces())
println(pf.definite_integral())

// Explicit partition (also handles jumps whose location is known):
let step = @cheb.PiecewiseChebfun::from_breaks(
  x => if x < 0.3 { x - 0.3 } else { x - 0.6 },
  [-1.0, 0.3, 1.0],
)
```

## 2. Roots and extrema

| Problem | Use |
|---|---|
| Roots of a smooth `Chebfun` (including endpoints and clustered roots) | `@roots.find_roots(cf, tol?)` |
| Min/max and stationary points of a smooth `Chebfun` | `@roots.find_extrema(cf, tol?)` |
| Roots across a `PiecewiseChebfun` with jumps | `@roots.find_roots_piecewise(pf, tol?)` |

`find_roots` assembles the Chebyshev colleague matrix, computes its eigenvalues
with EISPACK `hqr`, applies Boyd's recursive bisection and safeguarded Newton
polish, and verifies each candidate on the original `Chebfun`.
`find_roots_piecewise` solves each piece independently, deduplicates across
break points, and rejects pseudo-roots caused by one-sided limits at a jump by
testing `|pf.eval(r)| <= tol * scale`.

```moonbit
let roots = @roots.find_roots(cf)
let ext = @roots.find_extrema(cf)
println(ext.max_val)
let jump_roots = @roots.find_roots_piecewise(step)
```

## 3. Quadrature

| Integrand / interval | Use | Notes |
|---|---|---|
| Smooth on finite `[a, b]` | `@quad.quad_gk(f, domain)` | Adaptive Gauss-Kronrod G7-K15, returns `QuadResult` |
| Fixed-order Gauss-Legendre | `@quad.quad_gl(f, domain, n)` | Golub-Welsch nodes/weights |
| Endpoint algebraic singularity (`x^α`, `ln x`, `1/sqrt(x)`) | `@quad.quad_tanh_sinh(f, domain)` | Double-exponential; if the integrand can use the distance to the endpoints, use `quad_tanh_sinh_offset` |
| Endpoint singularity needing cancellation-free `(x, delta_left, delta_right)` | `@quad.quad_tanh_sinh_offset(f, domain)` | `∫_{-1}^1 1/sqrt(1-x^2) dx` reaches `err = 0` in 71 evals |
| Singularities *inside* the interval or unknown local trouble | `@quad.quad_qags(f, domain)` | Adaptive G7-K15 with Wynn ε acceleration |
| Infinite or semi-infinite interval | `@quad.quad_inf`, `@quad.quad_semi_inf_pos`, `@quad.quad_semi_inf_neg` | Transform to a finite domain; supply the location for semi-infinite |
| Oscillatory `f(x) cos(ωx)` / `sin(ωx)` on finite interval | `@quad.quad_osc_cos`, `@quad.quad_osc_sin`, `@quad.quad_osc_pair` | Filon-Clenshaw-Curtis; evaluation count independent of `ω`; `quad_osc_pair` shares samples |
| Weighted classical Gauss rules | `@quad.quad_gauss_jacobi(f, n, alpha, beta)`, `quad_gauss_laguerre(f, n)`, `quad_gauss_hermite(f, n)` | Jacobi weight `(1-x)^α(1+x)^β` on `[-1, 1]`; Laguerre `e^-x` on `[0, ∞)`; Hermite `e^-x²` on `(-∞, ∞)` |
| Nodes/weights only | `@quad.gauss_legendre_rule(n)`, `gauss_jacobi_rule(n, alpha, beta)`, `gauss_laguerre_rule(n)`, `gauss_hermite_rule(n)` | Returns `(nodes, weights)` sorted by node |
| Rectangle `[a,b] × [c,d]` | `@quad.quad_2d(f, x_domain, y_domain)` | Nested adaptive Gauss-Kronrod; `QuadResult.evaluations` counts scalar evaluations |
| Nested adaptive Clenshaw-Curtis | `@quad.quad_cc` | Reuses samples inside the nested rule |

All routines return `QuadResult` (`value`, `error_estimate`, `evaluations`,
`subdivisions`, `converged`) except the fixed-rule evaluators (`quad_gl`,
`quad_gauss_*`) which return `Double`. Invalid tolerances raise
`InvalidTolerance`; non-finite values raise `NonFiniteValue`.

```moonbit
let d01 = @types.Domain::new(0.0, 1.0)

// Smooth integrand:
let r_gk = @quad.quad_gk(x => @math.exp(x), d01)

// Endpoint singularity x^(-0.8):
let r_ts = @quad.quad_tanh_sinh(x => @math.pow(x, -0.8), d01)

// Oscillatory integral int_0^1 e^x cos(10000 x) dx (returns both):
let (r_cos, r_sin) = @quad.quad_osc_pair(@math.exp, 10000.0, d01)

// Weighted Gauss rules (the weight is not part of the integrand):
let jac = @quad.quad_gauss_jacobi(x => x * x * x * x, 4, 1.0, 0.0) // ∫(1-x)x^4 dx
let (nodes, weights) = @quad.gauss_laguerre_rule(24)

// 2D rectangle:
let r_2d = @quad.quad_2d((x, y) => @math.exp(x + y), d01, d01)
```

## 4. AAA rational approximation

| Task | API |
|---|---|
| Approximate from explicit sample arrays `(z_i, f_i)` | `@rational.aaa(z, f, tol?, max_terms?)` |
| Sample a function on a domain automatically | `@rational.aaa_function(f, domain, n_samples?, tol?, max_terms?)` |
| Minimax (IRLS / Lawson) refinement | `@rational.aaa_lawson(z, f, tol?, max_terms?, lawson_steps?)` |
| Evaluate `r(x)` or `r'(x)` | `approx.eval(x)`, `approx.eval_deriv(x)` |
| Find real poles, poles with residues, or zeros on a search interval | `approx.real_poles(search_domain, tol?)`, `approx.real_poles_and_residues(search_domain, tol?)`, `approx.real_zeros(search_domain, tol?)` |
| Remove Froissart doublets after construction | `approx.cleanup(z, f, cleanup_tol?)` |

`AaaApprox::eval_deriv` differentiates the barycentric rational representation
analytically and handles exact support points by the limiting formula, so it
stays finite at interpolation nodes. Poles and zeros are found from the
generalized eigenvalue problem of the linearized barycentric numerator and
denominator, then verified by evaluation.

```moonbit
let d01 = @types.Domain::new(0.0, 1.0)
let approx = @rational.aaa_function(
  x => 1.0 / (1.0 + x),
  d01,
  n_samples=80,
  tol=1.0e-13,
)
println(approx.degree())
println(approx.eval(0.37))
println(approx.eval_deriv(0.37))

// Analytic poles on a wider interval than the samples:
let poles = approx.real_poles(@types.Domain::new(-3.0, 3.0))
let pairs = approx.real_poles_and_residues(@types.Domain::new(-3.0, 3.0))
```

## 5. Boundary-value problems

| Problem | API |
|---|---|
| Linear 2nd-order BVP `a2(x)u'' + a1(x)u' + a0(x)u = rhs(x)` | `@bvp.solve_linear_bvp(a2, a1, a0, rhs, domain, left_bc, right_bc)` |
| Nonlinear 2nd-order BVP `residual_fn(x, u, u', u'') = 0` | `@bvp.solve_nonlinear_bvp(residual_fn, domain, left_bc, right_bc, initial_guess)` |
| Linear eigenvalue BVP `a2 u'' + a1 u' + a0 u = λ w u` | `@bvp.solve_eigen_bvp(a2, a1, a0, domain, left_bc, right_bc, k?, weight?, ...)` |

Boundary conditions are `BoundaryCond::Dirichlet(g)`, `Neumann(g)`, or
`Robin(alpha, beta, g)` meaning `alpha * u + beta * u' = g`. The linear solver
doubles the Chebyshev-Lobatto grid until the residual meets `tol`;
`solve_nonlinear_bvp` uses damped Newton with a finite-difference Jacobian;
`solve_eigen_bvp` uses boundary Schur elimination, shift-and-invert
`(M - σI)^{-1}` with Householder + `hqr`, and inverse iteration. If the
requested shift makes `M - σI` numerically singular (e.g. Neumann-Neumann
`λ = 0`), the solver perturbs the shift automatically.

```moonbit
let d01 = @types.Domain::new(0.0, 1.0)

// 0.01 u'' - u' = 0, u(0)=0, u(1)=1:
let sol = @bvp.solve_linear_bvp(
  _ => 0.01,
  _ => -1.0,
  _ => 0.0,
  _ => 0.0,
  d01,
  @bvp.BoundaryCond::Dirichlet(0.0),
  @bvp.BoundaryCond::Dirichlet(1.0),
)

// Bratu: u'' + exp(u) = 0, u(0)=u(1)=0:
let bratu = @bvp.solve_nonlinear_bvp(
  (x, u, ux, uxx) => uxx + @math.exp(u),
  d01,
  @bvp.BoundaryCond::Dirichlet(0.0),
  @bvp.BoundaryCond::Dirichlet(0.0),
  _ => 0.0,
)

// Quantum harmonic oscillator -u'' + x^2 u = lambda u on [-6, 6]:
let eig = @bvp.solve_eigen_bvp(
  _ => -1.0,
  _ => 0.0,
  x => x * x,
  @types.Domain::new(-6.0, 6.0),
  @bvp.BoundaryCond::Dirichlet(0.0),
  @bvp.BoundaryCond::Dirichlet(0.0),
  k=4,
)
println(eig.eigenvalues)
```

## 6. Error handling and conventions

- All fallible APIs raise `@types.ApproxError` with variants `InvalidDomain`,
  `NonFiniteValue`, `InvalidDegree`, `InvalidTolerance`,
  `MaxEvaluationsExceeded`, `NotConverged`, `SingularSystem`,
  `DimensionMismatch`, and `DivisionByZero`. Let the error propagate with
  `raise` or `catch` at the boundary of your application.
- `Domain::new(a, b)` requires finite `a < b`; `Domain::to_unit` /
  `Domain::from_unit` map between `[a, b]` and `[-1, 1]`.
- All library routines are pure, allocation-only, and have no filesystem or
  FFI dependency, so they behave identically on `wasm`, `wasm-gc`, `js`, and
  `native`.
