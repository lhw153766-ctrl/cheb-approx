// Round 1 adversarial audit: invalid and extreme inputs.
//
// Exercises NaN/Inf endpoints and function values, ultra-narrow and huge
// domains, constant/zero functions, non-positive/NaN tolerances, and
// exhausted max_degree/max_level/max_iter budgets. Every path must either
// raise a typed ApproxError or return a finite, flagged result — never panic.

///|
fn r1_raises(f : () -> Unit raise @types.ApproxError) -> Bool {
  try {
    f()
    false
  } catch {
    _ => true
  }
}

///|
fn r1_is_non_finite_error(f : () -> Unit raise @types.ApproxError) -> Bool {
  try {
    f()
    false
  } catch {
    @types.ApproxError::NonFiniteValue(_) => true
    _ => false
  }
}

///|
fn r1_is_invalid_tol(f : () -> Unit raise @types.ApproxError) -> Bool {
  try {
    f()
    false
  } catch {
    @types.ApproxError::InvalidTolerance(_) => true
    _ => false
  }
}

///|
test "r1 domain/tolerance/hypot guards reject NaN, Inf, and reversed ranges" {
  let nan = 0.0 / 0.0
  let inf = 1.0 / 0.0
  let neg_inf = -1.0 / 0.0
  // Domain::new rejects every non-finite / unordered combination.
  assert_true(
    r1_raises(() => {
      let _ = @types.Domain::new(nan, 1.0)
    }),
  )
  assert_true(
    r1_raises(() => {
      let _ = @types.Domain::new(0.0, nan)
    }),
  )
  assert_true(
    r1_raises(() => {
      let _ = @types.Domain::new(neg_inf, 1.0)
    }),
  )
  assert_true(
    r1_raises(() => {
      let _ = @types.Domain::new(0.0, inf)
    }),
  )
  assert_true(
    r1_raises(() => {
      let _ = @types.Domain::new(1.0, 1.0)
    }),
  )
  assert_true(
    r1_raises(() => {
      let _ = @types.Domain::new(2.0, 1.0)
    }),
  )
  // Domain::split rejects endpoints, outside points, and NaN midpoints.
  let unit = @types.Domain::unit()
  assert_true(
    r1_raises(() => {
      let _ = unit.split(1.0)
    }),
  )
  assert_true(
    r1_raises(() => {
      let _ = unit.split(-1.0)
    }),
  )
  assert_true(
    r1_raises(() => {
      let _ = unit.split(2.0)
    }),
  )
  assert_true(
    r1_raises(() => {
      let _ = unit.split(nan)
    }),
  )
  let (lo, hi) = unit.split(0.25)
  assert_eq(lo, { a: -1.0, b: 0.25, })
  assert_eq(hi, { a: 0.25, b: 1.0, })
  // check_tol rejects zero, negative, NaN, and infinite tolerances.
  assert_true(r1_is_invalid_tol(() => @types.check_tol(0.0, "t")))
  assert_true(r1_is_invalid_tol(() => @types.check_tol(-1.0, "t")))
  assert_true(r1_is_invalid_tol(() => @types.check_tol(nan, "t")))
  assert_true(r1_is_invalid_tol(() => @types.check_tol(inf, "t")))
  // check_quad_tols rejects invalid absolute or relative tolerances.
  assert_true(r1_is_invalid_tol(() => @types.check_quad_tols(-1.0, 1.0)))
  assert_true(r1_is_invalid_tol(() => @types.check_quad_tols(nan, 1.0)))
  assert_true(r1_is_invalid_tol(() => @types.check_quad_tols(inf, 1.0)))
  assert_true(r1_is_invalid_tol(() => @types.check_quad_tols(1.0, -1.0)))
  assert_true(r1_is_invalid_tol(() => @types.check_quad_tols(1.0, nan)))
  assert_true(r1_is_invalid_tol(() => @types.check_quad_tols(1.0, inf)))
  assert_true(r1_is_invalid_tol(() => @types.check_quad_tols(0.0, 0.0)))
  // hypot corner cases.
  assert_true(@types.hypot(nan, 1.0).is_nan())
  assert_true(@types.hypot(1.0, nan).is_nan())
  assert_eq(@types.hypot(inf, 1.0), inf)
  assert_true(@types.hypot(-inf, nan).is_nan())
  assert_eq(@types.hypot(0.0, -3.5), 3.5)
  assert_eq(@types.hypot(-3.5, 0.0), 3.5)
  // For non-unit domains too.
  let big = @types.Domain::new(-1.0e300, 1.0e300)
  assert_true(big.midpoint() == 0.0)
  assert_eq(big.length(), 2.0e300)
}

///|
test "r1 Chebfun handles NaN/Inf inputs, extreme domains, constants, and budgets" {
  let nan = 0.0 / 0.0
  let inf = 1.0 / 0.0
  // Non-finite sample values are rejected at the node where they occur.
  assert_true(
    r1_is_non_finite_error(() => {
      let _ = @cheb.Chebfun::new(_ => nan)
    }),
  )
  assert_true(
    r1_is_non_finite_error(() => {
      let _ = @cheb.Chebfun::new(x => if x > 0.5 { inf } else { 1.0 })
    }),
  )
  assert_true(
    r1_is_non_finite_error(() => {
      let _ = @cheb.Chebfun::new(x => if x == -1.0 { -inf } else { 0.0 })
    }),
  )
  // Non-positive / non-finite tolerances and invalid degrees.
  for bad_tol in [0.0, -1.0e-13, nan, inf] {
    assert_true(
      r1_is_invalid_tol(() => {
        let _ = @cheb.Chebfun::new(_ => 1.0, tol=bad_tol)
      }),
    )
  }
  for bad_deg in [0, -1, @types.MAX_DEGREE + 1] {
    assert_true(
      r1_raises(() => {
        let _ = @cheb.Chebfun::new(_ => 1.0, max_degree=bad_deg)
      }),
    )
  }
  // Tiny max_degree (below the initial 16-node grid) truncates the start grid
  // and still returns a finite approximant without panicking.
  let tiny_budget = @cheb.Chebfun::new(x => @math.exp(x), max_degree=8)
  assert_true(tiny_budget.degree() <= 8)
  for k = -4; k <= 4; k = k + 1 {
    let x = k.to_double() / 4.0
    assert_true(Double::abs(tiny_budget.eval(x) - @math.exp(x)) < 1.0e-2)
  }
  // Exhausting max_degree on a non-smooth function must still return finite
  // coefficients (trimmed tail) rather than hang or panic.
  let capped = @cheb.Chebfun::new(
    x => Double::abs(x),
    tol=1.0e-15,
    max_degree=16,
  )
  assert_true(capped.degree() <= 16)
  assert_true(@types.is_finite(capped.eval(0.0)))
  assert_true(Double::abs(capped.eval(0.5) - 0.5) < 0.05)
  // Zero and constant functions.
  let zero = @cheb.Chebfun::new(_ => 0.0)
  assert_eq(zero.degree(), 0)
  assert_eq(zero.coeffs(), [0.0])
  assert_eq(zero.eval(0.123), 0.0)
  assert_eq(zero.definite_integral(), 0.0)
  assert_eq(zero.diff_n(3).eval(0.4), 0.0)
  assert_true(@roots.find_roots(zero).is_empty())
  let zero_extrema = @roots.find_extrema(zero)
  assert_eq(zero_extrema.min_val, 0.0)
  assert_eq(zero_extrema.max_val, 0.0)
  assert_true(@types.is_finite(zero.eval_batch([-1.0, 0.0, 1.0])[1]))
  let c5 = @cheb.Chebfun::constant(5.0)
  assert_eq(c5.eval(-0.7), 5.0)
  assert_eq(c5.definite_integral(), 10.0)
  assert_true(
    r1_is_non_finite_error(() => {
      let _ = @cheb.Chebfun::constant(nan)
    }),
  )
  assert_true(
    r1_is_non_finite_error(() => {
      let _ = @cheb.Chebfun::constant(inf)
    }),
  )
  // Ultra-narrow domain [1, 1 + 1e-12].
  let narrow = @types.Domain::new(1.0, 1.0 + 1.0e-12)
  assert_true(narrow.length() > 0.0 && narrow.length() < 2.0e-12)
  let narrow_const = @cheb.Chebfun::new(_ => 5.0, domain=narrow)
  assert_true(narrow_const.degree() <= 1)
  assert_true(Double::abs(narrow_const.eval(narrow.midpoint()) - 5.0) < 1.0e-13)
  // A constant has zero derivative even after roundoff leaves a tiny coeff.
  assert_true(narrow_const.diff().norm_inf() < 1.0e-12)
  assert_true(
    Double::abs(narrow_const.definite_integral() - 5.0 * narrow.length()) <
    1.0e-15,
  )
  // On [1, 1 + 1e-12] only ~4500 ulps span the whole domain, so an absolute-x
  // linear function stays representable to ~1e-16 absolute (no panic).
  let narrow_lin = @cheb.Chebfun::new(x => x, domain=narrow, tol=1.0e-12)
  assert_true(narrow_lin.degree() <= 3)
  assert_true(
    Double::abs(narrow_lin.eval(narrow.midpoint()) - narrow.midpoint()) <
    1.0e-13,
  )
  assert_true(@types.is_finite(narrow_lin.definite_integral()))
  // Huge domain [-1e6, 1e6].
  let wide = @types.Domain::new(-1.0e6, 1.0e6)
  assert_eq(wide.length(), 2.0e6)
  let wide_quad = @cheb.Chebfun::new(x => x * x, domain=wide, tol=1.0e-12)
  assert_true(wide_quad.degree() <= 3)
  assert_true(Double::abs(wide_quad.eval(1.0e6) - 1.0e12) <= 1.0)
  assert_true(Double::abs(wide_quad.eval(-5.0e5) - 2.5e11) <= 1.0)
  let wide_const = @cheb.Chebfun::new(_ => 2.0, domain=wide, max_degree=32)
  assert_true(Double::abs(wide_const.definite_integral() - 4.0e6) < 1.0e-6)
  // from_coeffs rejects empty and non-finite coefficient arrays.
  assert_true(
    r1_raises(() => {
      let _ = @cheb.Chebfun::from_coeffs([])
    }),
  )
  assert_true(
    r1_is_non_finite_error(() => {
      let _ = @cheb.Chebfun::from_coeffs([1.0, nan])
    }),
  )
  assert_true(
    r1_raises(() => {
      let _ = @cheb.Chebfun::new(_ => 1.0).diff_n(-1)
    }),
  )
  assert_eq(@cheb.standard_chop([], 1.0e-10), 0)
}

///|
test "r1 quadrature rejects bad tolerances/omegas and flags exhausted budgets" {
  let nan = 0.0 / 0.0
  let inf = 1.0 / 0.0
  let d = @types.Domain::unit()
  // Invalid tolerances on every adaptive routine.
  assert_true(
    r1_is_invalid_tol(() => {
      let _ = @quad.quad_gk(_ => 1.0, d, abs_tol=-1.0)
    }),
  )
  assert_true(
    r1_is_invalid_tol(() => {
      let _ = @quad.quad_gk(_ => 1.0, d, rel_tol=nan)
    }),
  )
  assert_true(
    r1_is_invalid_tol(() => {
      let _ = @quad.quad_cc(_ => 1.0, d, abs_tol=nan)
    }),
  )
  assert_true(
    r1_is_invalid_tol(() => {
      let _ = @quad.quad_tanh_sinh(_ => 1.0, d, rel_tol=inf)
    }),
  )
  assert_true(
    r1_is_invalid_tol(() => {
      let _ = @quad.quad_tanh_sinh_offset((_, _, _) => 1.0, d, abs_tol=-1.0)
    }),
  )
  assert_true(
    r1_is_invalid_tol(() => {
      let _ = @quad.quad_qags(_ => 1.0, d, abs_tol=-1.0)
    }),
  )
  assert_true(
    r1_is_invalid_tol(() => {
      let _ = @quad.quad_inf(_ => 1.0, abs_tol=0.0, rel_tol=0.0)
    }),
  )
  assert_true(
    r1_is_invalid_tol(() => {
      let _ = @quad.quad_osc_cos(_ => 1.0, 1.0, d, abs_tol=-1.0)
    }),
  )
  // Non-finite integrand values are rejected (fresh coverage for each driver).
  assert_true(
    r1_is_non_finite_error(() => {
      let _ = @quad.quad_gk(_ => nan, d)
    }),
  )
  assert_true(
    r1_is_non_finite_error(() => {
      let _ = @quad.quad_gk(x => if x > 0.2 { inf } else { 1.0 }, d)
    }),
  )
  assert_true(
    r1_is_non_finite_error(() => {
      let _ = @quad.quad_cc(_ => nan, d)
    }),
  )
  assert_true(
    r1_is_non_finite_error(() => {
      let _ = @quad.quad_tanh_sinh(_ => nan, d)
    }),
  )
  assert_true(
    r1_is_non_finite_error(() => {
      let _ = @quad.quad_tanh_sinh_offset((_, _, _) => nan, d)
    }),
  )
  assert_true(
    r1_is_non_finite_error(() => {
      let _ = @quad.quad_osc_pair(_ => nan, 1.0, d)
    }),
  )
  // omega validation.
  assert_true(
    r1_is_non_finite_error(() => {
      let _ = @quad.quad_osc_pair(_ => 1.0, nan, d)
    }),
  )
  assert_true(
    r1_is_non_finite_error(() => {
      let _ = @quad.quad_osc_cos(_ => 1.0, inf, d)
    }),
  )
  assert_true(
    r1_raises(() => {
      let _ = @quad.quad_osc_pair(_ => 1.0, 1.0, d, max_degree=7)
    }),
  )
  assert_true(
    r1_raises(() => {
      let _ = @quad.quad_osc_pair(_ => 1.0, 1.0, d, max_degree=2049)
    }),
  )
  // Extreme domains: constant integrand = value * length.
  let narrow = @types.Domain::new(1.0, 1.0 + 1.0e-12)
  let wide = @types.Domain::new(-1.0e6, 1.0e6)
  for dom in [narrow, wide] {
    let g = @quad.quad_gk(_ => 3.0, dom, abs_tol=0.0, rel_tol=1.0e-12)
    assert_true(g.converged)
    assert_true(
      Double::abs(g.value - 3.0 * dom.length()) <= 1.0e-10 * 3.0 * dom.length(),
    )
    let c = @quad.quad_cc(_ => 3.0, dom, abs_tol=0.0, rel_tol=1.0e-12)
    assert_true(c.converged)
    assert_true(
      Double::abs(c.value - 3.0 * dom.length()) <= 1.0e-10 * 3.0 * dom.length(),
    )
    let t = @quad.quad_tanh_sinh(_ => 3.0, dom, abs_tol=0.0, rel_tol=1.0e-12)
    assert_true(t.converged)
    assert_true(
      Double::abs(t.value - 3.0 * dom.length()) <= 1.0e-10 * 3.0 * dom.length(),
    )
  }
  // Zero and constant integrands.
  let z = @quad.quad_gk(_ => 0.0, d)
  assert_eq(z.value, 0.0)
  assert_true(z.converged)
  let zc = @quad.quad_cc(_ => 0.0, d)
  assert_eq(zc.value, 0.0)
  assert_true(zc.converged)
  // Extreme max_level values are clamped, not rejected.
  let clamp_low = @quad.quad_cc(_ => 1.0, d, max_level=0)
  assert_true(clamp_low.converged)
  assert_eq(clamp_low.value, 2.0)
  let clamp_high = @quad.quad_cc(_ => 1.0, d, max_level=99)
  assert_true(clamp_high.converged)
  let ts_low = @quad.quad_tanh_sinh(_ => 1.0, d, max_level=0)
  assert_true(@types.is_finite(ts_low.value))
  assert_true(!ts_low.converged)
  let ts_high = @quad.quad_tanh_sinh(_ => 1.0, d, max_level=99)
  assert_true(ts_high.converged)
  // Forcing budget exhaustion must report converged=false, never panic.
  let rough = fn(x : Double) -> Double { Double::sqrt(Double::abs(x - 0.137)) }
  let budget_gk = @quad.quad_gk(
    rough,
    d,
    abs_tol=1.0e-300,
    rel_tol=1.0e-300,
    max_subdivisions=1,
  )
  assert_true(!budget_gk.converged)
  assert_true(@types.is_finite(budget_gk.value))
  let budget_cc = @quad.quad_cc(
    rough,
    d,
    abs_tol=1.0e-300,
    rel_tol=1.0e-300,
    max_level=1,
  )
  assert_true(@types.is_finite(budget_cc.value))
  assert_true(!budget_cc.converged)
  let budget_ts = @quad.quad_tanh_sinh(
    x => 1.0 / (x + 1.0e-12),
    d,
    abs_tol=1.0e-300,
    rel_tol=1.0e-300,
    max_level=1,
  )
  assert_true(@types.is_finite(budget_ts.value))
  assert_true(!budget_ts.converged)
  let budget_osc = @quad.quad_osc_pair(
    rough,
    3.0,
    d,
    abs_tol=1.0e-300,
    rel_tol=1.0e-300,
    max_degree=8,
  )
  assert_true(@types.is_finite(budget_osc.0.value))
  assert_true(@types.is_finite(budget_osc.1.value))
  assert_true(!(budget_osc.0.converged && budget_osc.1.converged))
  // QAGS subdivision budget exhaustion on a jump discontinuity.
  let step = fn(x : Double) -> Double { if x < 0.3 { 0.0 } else { 1.0 } }
  let qags_budget = @quad.quad_qags(
    step,
    d,
    abs_tol=1.0e-14,
    rel_tol=1.0e-14,
    max_subdivisions=1,
  )
  assert_true(@types.is_finite(qags_budget.value))
  assert_true(!qags_budget.converged)
}

///|
test "r1 BVP, eigenvalue, AAA, and rootfinder guards and budget flags" {
  let nan = 0.0 / 0.0
  let inf = 1.0 / 0.0
  let d = @types.Domain::new(0.0, 1.0)
  // Linear BVP parameter validation.
  assert_true(
    r1_is_invalid_tol(() => {
      let _ = @bvp.solve_linear_bvp(
        _ => 1.0,
        _ => 0.0,
        _ => 0.0,
        _ => 0.0,
        d,
        @bvp.BoundaryCond::Dirichlet(0.0),
        @bvp.BoundaryCond::Dirichlet(0.0),
        tol=0.0,
      )
    }),
  )
  assert_true(
    r1_raises(() => {
      let _ = @bvp.solve_linear_bvp(
        _ => 1.0,
        _ => 0.0,
        _ => 0.0,
        _ => 0.0,
        d,
        @bvp.BoundaryCond::Dirichlet(0.0),
        @bvp.BoundaryCond::Dirichlet(0.0),
        max_degree=3,
      )
    }),
  )
  assert_true(
    r1_raises(() => {
      let _ = @bvp.cheb_diff_matrix(1)
    }),
  )
  assert_true(
    r1_raises(() => {
      let _ = @bvp.cheb_diff_matrix(514)
    }),
  )
  assert_true(
    r1_is_non_finite_error(() => {
      let _ = @bvp.solve_linear_bvp(
        x => if x > 0.4 { nan } else { 1.0 },
        _ => 0.0,
        _ => 0.0,
        _ => 0.0,
        d,
        @bvp.BoundaryCond::Dirichlet(0.0),
        @bvp.BoundaryCond::Dirichlet(0.0),
      )
    }),
  )
  // Singular collocation matrix (zero operator with incompatible data).
  assert_true(
    r1_raises(() => {
      let _ = @bvp.solve_linear_bvp(
        _ => 0.0,
        _ => 0.0,
        _ => 0.0,
        _ => 1.0,
        d,
        @bvp.BoundaryCond::Dirichlet(0.0),
        @bvp.BoundaryCond::Dirichlet(0.0),
      )
    }),
  )
  // Budget exhaustion returns converged=false with finite residual.
  let rough_rhs = fn(x : Double) -> Double {
    Double::sqrt(Double::abs(x - 0.31))
  }
  let lin_budget = @bvp.solve_linear_bvp(
    _ => 1.0,
    _ => 0.0,
    _ => 0.0,
    rough_rhs,
    d,
    @bvp.BoundaryCond::Dirichlet(0.0),
    @bvp.BoundaryCond::Dirichlet(0.0),
    tol=1.0e-15,
    max_degree=4,
  )
  assert_true(!lin_budget.converged)
  assert_true(@types.is_finite(lin_budget.max_residual))
  // Nonlinear BVP validation and max_iter exhaustion.
  assert_true(
    r1_raises(() => {
      let _ = @bvp.solve_nonlinear_bvp(
        (_, _, _, _) => 0.0,
        d,
        @bvp.BoundaryCond::Dirichlet(0.0),
        @bvp.BoundaryCond::Dirichlet(0.0),
        _ => 0.0,
        n=4,
      )
    }),
  )
  assert_true(
    r1_raises(() => {
      let _ = @bvp.solve_nonlinear_bvp(
        (_, _, _, _) => 0.0,
        d,
        @bvp.BoundaryCond::Dirichlet(0.0),
        @bvp.BoundaryCond::Dirichlet(0.0),
        _ => 0.0,
        max_iter=0,
      )
    }),
  )
  assert_true(
    r1_is_non_finite_error(() => {
      let _ = @bvp.solve_nonlinear_bvp(
        (_, _, _, _) => 0.0,
        d,
        @bvp.BoundaryCond::Dirichlet(0.0),
        @bvp.BoundaryCond::Dirichlet(0.0),
        _ => nan,
      )
    }),
  )
  // Hard nonlinear problem (u'' = exp(u), wrong initial guess) with max_iter=1.
  let nl_budget = @bvp.solve_nonlinear_bvp(
    (_, u, _, _) => @math.exp(u),
    d,
    @bvp.BoundaryCond::Dirichlet(0.0),
    @bvp.BoundaryCond::Dirichlet(0.0),
    _ => 80.0,
    tol=1.0e-12,
    max_iter=1,
  )
  assert_true(@types.is_finite(nl_budget.max_residual))
  assert_true(!nl_budget.converged)
  // Eigenvalue BVP validation.
  assert_true(
    r1_raises(() => {
      let _ = @bvp.solve_eigen_bvp(
        _ => -1.0,
        _ => 0.0,
        _ => 0.0,
        d,
        @bvp.BoundaryCond::Dirichlet(0.0),
        @bvp.BoundaryCond::Dirichlet(0.0),
        n=5,
      )
    }),
  )
  assert_true(
    r1_raises(() => {
      let _ = @bvp.solve_eigen_bvp(
        _ => -1.0,
        _ => 0.0,
        _ => 0.0,
        d,
        @bvp.BoundaryCond::Dirichlet(0.0),
        @bvp.BoundaryCond::Dirichlet(0.0),
        n=162,
      )
    }),
  )
  assert_true(
    r1_raises(() => {
      let _ = @bvp.solve_eigen_bvp(
        _ => -1.0,
        _ => 0.0,
        _ => 0.0,
        d,
        @bvp.BoundaryCond::Dirichlet(0.0),
        @bvp.BoundaryCond::Dirichlet(0.0),
        k=0,
      )
    }),
  )
  assert_true(
    r1_raises(() => {
      let _ = @bvp.solve_eigen_bvp(
        _ => -1.0,
        _ => 0.0,
        _ => 0.0,
        d,
        @bvp.BoundaryCond::Dirichlet(0.0),
        @bvp.BoundaryCond::Dirichlet(0.0),
        k=40,
        n=41,
      )
    }),
  )
  assert_true(
    r1_is_non_finite_error(() => {
      let _ = @bvp.solve_eigen_bvp(
        x => if x > 0.5 { nan } else { -1.0 },
        _ => 0.0,
        _ => 0.0,
        d,
        @bvp.BoundaryCond::Dirichlet(0.0),
        @bvp.BoundaryCond::Dirichlet(0.0),
        k=1,
        n=11,
      )
    }),
  )
  // AAA validation.
  assert_true(
    r1_raises(() => {
      let _ = @rational.aaa([], [])
    }),
  )
  assert_true(
    r1_raises(() => {
      let _ = @rational.aaa([0.0, 1.0], [1.0])
    }),
  )
  assert_true(
    r1_is_invalid_tol(() => {
      let _ = @rational.aaa([0.0, 1.0], [1.0, 2.0], tol=0.0)
    }),
  )
  assert_true(
    r1_raises(() => {
      let _ = @rational.aaa([0.0, 1.0], [1.0, 2.0], max_terms=0)
    }),
  )
  assert_true(
    r1_is_non_finite_error(() => {
      let _ = @rational.aaa([0.0, nan], [1.0, 2.0])
    }),
  )
  assert_true(
    r1_is_non_finite_error(() => {
      let _ = @rational.aaa([0.0, 1.0], [1.0, inf])
    }),
  )
  assert_true(
    r1_raises(() => {
      let _ = @rational.aaa_function(_ => 1.0, d, n_samples=3)
    }),
  )
  assert_true(
    r1_is_non_finite_error(() => {
      let _ = @rational.aaa_function(
        x => if x > 0.5 { nan } else { 1.0 },
        d,
        n_samples=10,
      )
    }),
  )
  // Zero function AAA falls back to a degree-0 constant approximation.
  let zero_aaa = @rational.aaa([0.0, 0.5, 1.0], [0.0, 0.0, 0.0])
  assert_eq(zero_aaa.degree(), 0)
  assert_eq(zero_aaa.max_error(), 0.0)
  assert_eq(zero_aaa.eval(0.25), 0.0)
  // Rootfinder validation and edge cases.
  assert_true(
    r1_is_invalid_tol(() => {
      let _ = @roots.find_roots(@cheb.Chebfun::constant(1.0), tol=0.0)
    }),
  )
  assert_eq(@roots.hessenberg_real_eigenvalues([], 0), [])
  let one_node = @roots.hessenberg_real_eigenvalues([2.5], 1)
  assert_eq(one_node, [2.5])
}
