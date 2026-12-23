// Round 2 adversarial audit: ill-conditioned and panic-safety scenarios.
//
// Covers cusps/steps/singularities hitting sample nodes, division by tiny or
// vanishing denominators, repeated and endpoint roots, continuity of the
// oscillatory quadrature across the theta == n recurrence switch, and
// Neumann-Neumann / degenerate Robin eigenvalue BVPs.

///|
fn r2_is_division_by_zero(f : () -> Unit raise @types.ApproxError) -> Bool {
  try {
    f()
    false
  } catch {
    @types.ApproxError::DivisionByZero(_) => true
    _ => false
  }
}

///|
fn r2_is_non_finite_error(f : () -> Unit raise @types.ApproxError) -> Bool {
  try {
    f()
    false
  } catch {
    @types.ApproxError::NonFiniteValue(_) => true
    _ => false
  }
}

///|
fn r2_is_singular(f : () -> Unit raise @types.ApproxError) -> Bool {
  try {
    f()
    false
  } catch {
    @types.ApproxError::SingularSystem(_) => true
    _ => false
  }
}

///|
test "r2 cusp, step, and pole-on-sample-node singularities do not panic" {
  // Cusp |x| sits exactly on the middle Chebyshev-Lobatto node x = 0.
  let cusp = @cheb.Chebfun::new(
    x => Double::abs(x),
    tol=1.0e-10,
    max_degree=256,
  )
  assert_true(@types.is_finite(cusp.eval(0.0)))
  assert_true(Double::abs(cusp.eval(0.0)) < 1.0e-3)
  assert_true(Double::abs(cusp.eval(0.5) - 0.5) < 1.0e-3)
  assert_true(Double::abs(cusp.eval(-0.75) - 0.75) < 1.0e-3)
  // Step function centred on the sample node x = 0.
  let step = @cheb.Chebfun::new(
    x => if x < 0.0 { -1.0 } else if x > 0.0 { 1.0 } else { 0.0 },
    tol=1.0e-8,
    max_degree=256,
  )
  assert_true(@types.is_finite(step.eval(0.0)))
  assert_true(Double::abs(step.eval(0.5) - 1.0) < 5.0e-2)
  assert_true(Double::abs(step.eval(-0.5) + 1.0) < 5.0e-2)
  // A pole exactly at the midpoint of [0, 1] is a Lobatto node for every
  // power-of-two grid, so Chebfun construction must reject it cleanly.
  let d01 = @types.Domain::new(0.0, 1.0)
  assert_true(
    r2_is_non_finite_error(() => {
      let _ = @cheb.Chebfun::new(x => 1.0 / (x - 0.5), domain=d01)
    }),
  )
  // Same pole inside adaptive quadrature: midpoint sample is non-finite.
  assert_true(
    r2_is_non_finite_error(() => {
      let _ = @quad.quad_tanh_sinh(x => 1.0 / (x - 0.5), d01)
    }),
  )
  assert_true(
    r2_is_non_finite_error(() => {
      let _ = @quad.quad_tanh_sinh_offset((x, _, _) => 1.0 / (x - 0.5), d01)
    }),
  )
  // Endpoint singularity routed through the offset variant stays finite.
  let r = @quad.quad_tanh_sinh_offset(
    (_, dl, _) => 1.0 / Double::sqrt(dl),
    d01,
    abs_tol=1.0e-12,
    rel_tol=1.0e-12,
  )
  assert_true(r.converged)
  assert_true(Double::abs(r.value - 2.0) < 1.0e-11)
}

///|
test "r2 Chebfun division handles tiny, vanishing, and endpoint denominators" {
  let one = @cheb.Chebfun::constant(1.0)
  let zero = @cheb.Chebfun::constant(0.0)
  // Identically zero denominator.
  assert_true(
    r2_is_division_by_zero(() => {
      let _ = @cheb.Chebfun::div(one, zero)
    }),
  )
  // Denominator amplitude below the default zero_tol.
  let tiny = @cheb.Chebfun::constant(1.0e-15)
  assert_true(
    r2_is_division_by_zero(() => {
      let _ = @cheb.Chebfun::div(one, tiny)
    }),
  )
  let tiny300 = @cheb.Chebfun::constant(1.0e-300)
  assert_true(
    r2_is_division_by_zero(() => {
      let _ = @cheb.Chebfun::div(one, tiny300)
    }),
  )
  // With a smaller zero_tol the same tiny denominator is accepted.
  let q = @cheb.Chebfun::div(one, tiny, zero_tol=1.0e-16)
  assert_true(Double::abs(q.eval(0.3) - 1.0e15) <= 1.0e-12 * 1.0e15)
  // Non-constant denominator whose amplitude stays tiny.
  let tiny_lin = @cheb.Chebfun::new(
    x => 1.0e-16 * (2.0 + x),
    tol=1.0e-13,
    max_degree=16,
  )
  let qlin = @cheb.Chebfun::div(one, tiny_lin, zero_tol=1.0e-18)
  assert_true(Double::abs(qlin.eval(0.0) - 0.5e16) < 1.0e3)
  // Denominator crossing zero strictly between probe nodes.
  let den = @cheb.Chebfun::new(x => x - 0.314159, tol=1.0e-13, max_degree=32)
  assert_true(
    r2_is_division_by_zero(() => {
      let _ = @cheb.Chebfun::div(one, den)
    }),
  )
  // Denominator vanishing exactly at the domain endpoint (-1).
  let left_zero = @cheb.Chebfun::new(x => x + 1.0, tol=1.0e-13, max_degree=32)
  assert_true(
    r2_is_division_by_zero(() => {
      let _ = @cheb.Chebfun::div(one, left_zero)
    }),
  )
  // Denominator vanishing exactly at the domain endpoint (+1).
  let right_zero = @cheb.Chebfun::new(x => 1.0 - x, tol=1.0e-13, max_degree=32)
  assert_true(
    r2_is_division_by_zero(() => {
      let _ = @cheb.Chebfun::div(one, right_zero)
    }),
  )
  // Denominator with an interior zero crossing (identity on [-1, 1]).
  let ident = @cheb.Chebfun::identity()
  assert_true(
    r2_is_division_by_zero(() => {
      let _ = @cheb.Chebfun::div(one, ident)
    }),
  )
  // Overflowing quotient is converted to DivisionByZero, never Inf.
  let huge = @cheb.Chebfun::constant(1.0e308)
  let small = @cheb.Chebfun::constant(1.0e-10)
  assert_true(
    r2_is_division_by_zero(() => {
      let _ = @cheb.Chebfun::div(huge, small, zero_tol=1.0e-20)
    }),
  )
}

///|
test "r2 find_roots handles repeated, endpoint, and clustered roots" {
  let d = @types.Domain::unit()
  // Simple endpoints.
  let r_at_one = @roots.find_roots(@cheb.Chebfun::new(x => x - 1.0, domain=d))
  assert_eq(r_at_one.length(), 1)
  assert_true(Double::abs(r_at_one[0] - 1.0) < 1.0e-12)
  let r_at_minus_one = @roots.find_roots(
    @cheb.Chebfun::new(x => x + 1.0, domain=d),
  )
  assert_eq(r_at_minus_one.length(), 1)
  assert_true(Double::abs(r_at_minus_one[0] + 1.0) < 1.0e-12)
  let r_all = @roots.find_roots(
    @cheb.Chebfun::new(x => x * x * x - x, domain=d),
  )
  assert_eq(r_all.length(), 3)
  assert_true(Double::abs(r_all[0] + 1.0) < 1.0e-10)
  assert_true(Double::abs(r_all[1]) < 1.0e-10)
  assert_true(Double::abs(r_all[2] - 1.0) < 1.0e-10)
  // Even multiplicity interior roots.
  let double_mid = @cheb.Chebfun::new(
    x => (x - 0.3) * (x - 0.3),
    tol=1.0e-14,
    max_degree=32,
  )
  let r_double = @roots.find_roots(double_mid)
  assert_true(r_double.length() >= 1)
  assert_true(Double::abs(r_double[0] - 0.3) < 1.0e-8)
  let double_zero = @cheb.Chebfun::new(x => x * x, tol=1.0e-14, max_degree=32)
  let r_zero = @roots.find_roots(double_zero)
  assert_true(r_zero.length() >= 1)
  assert_true(Double::abs(r_zero[0]) < 1.0e-8)
  let double_pair = @cheb.Chebfun::new(
    x => (x * x - 0.25) * (x * x - 0.25),
    tol=1.0e-14,
    max_degree=32,
  )
  let r_pair = @roots.find_roots(double_pair)
  assert_true(r_pair.length() >= 2)
  assert_true(Double::abs(r_pair[0] + 0.5) < 1.0e-8)
  assert_true(Double::abs(r_pair[1] - 0.5) < 1.0e-8)
  // Triple root.
  let triple = @cheb.Chebfun::new(
    x => (x - 0.2) * (x - 0.2) * (x - 0.2),
    tol=1.0e-14,
    max_degree=32,
  )
  let r_triple = @roots.find_roots(triple)
  assert_true(r_triple.length() >= 1)
  // A triple root is ill-conditioned: coefficient roundoff eps moves the root
  // by ~eps^(1/3) ~ 6e-6, so only ~1e-5 location accuracy is achievable.
  assert_true(Double::abs(r_triple[0] - 0.2) < 1.0e-5)
  assert_true(Double::abs(triple.eval(r_triple[0])) < 1.0e-12)
  // Root very close to an endpoint but not on it.
  let near_end = @cheb.Chebfun::new(
    x => x - (1.0 - 1.0e-7),
    tol=1.0e-14,
    max_degree=32,
  )
  let r_near = @roots.find_roots(near_end)
  assert_eq(r_near.length(), 1)
  assert_true(Double::abs(r_near[0] - (1.0 - 1.0e-7)) < 1.0e-10)
  // Constant nonzero Chebfun has no roots.
  assert_true(@roots.find_roots(@cheb.Chebfun::constant(2.0)).is_empty())
}

///|
test "r2 oscillatory quadrature is continuous across theta == n switch" {
  let unit = @types.Domain::unit()
  let e1 = @math.exp(1.0)
  let em1 = 1.0 / e1
  // theta = n triggers the forward-recurrence / tridiagonal boundary switch
  // for m = 16 and, after one refinement, m = 32.
  for theta in [15.9, 16.0, 16.1, 31.9, 32.0, 32.1] {
    let (rc, rs) = @quad.quad_osc_pair(
      x => @math.exp(x),
      theta,
      unit,
      abs_tol=1.0e-12,
      rel_tol=1.0e-12,
    )
    let cw = @math.cos(theta)
    let sw = @math.sin(theta)
    let a = (e1 - em1) * cw
    let b = (e1 + em1) * sw
    let denom = 1.0 + theta * theta
    let exact_c = (a + theta * b) / denom
    let exact_s = (b - theta * a) / denom
    assert_true(rc.converged)
    assert_true(rs.converged)
    assert_true(Double::abs(rc.value - exact_c) < 1.0e-8)
    assert_true(Double::abs(rs.value - exact_s) < 1.0e-8)
    // Wrappers must agree with the pair.
    let c_only = @quad.quad_osc_cos(
      x => @math.exp(x),
      theta,
      unit,
      abs_tol=1.0e-12,
      rel_tol=1.0e-12,
    )
    assert_eq(c_only.value, rc.value)
  }
  // Continuity of the value itself between adjacent thetas.
  let (r158, _) = @quad.quad_osc_pair(x => @math.exp(x), 15.8, unit)
  let (r160, _) = @quad.quad_osc_pair(x => @math.exp(x), 16.0, unit)
  let (r162, _) = @quad.quad_osc_pair(x => @math.exp(x), 16.2, unit)
  assert_true(Double::abs(r160.value - r158.value) < 0.5)
  assert_true(Double::abs(r162.value - r160.value) < 0.5)
}

///|
test "r2 eigen BVP handles Neumann-Neumann zero shift and degenerate Robin BCs" {
  let d = @types.Domain::new(-1.0, 1.0)
  // -u'' = lambda u with u'(-1) = u'(1) = 0:
  // lambda_0 = 0, lambda_1 = (pi/2)^2, lambda_2 = pi^2.
  let res = @bvp.solve_eigen_bvp(
    _ => -1.0,
    _ => 0.0,
    _ => 0.0,
    d,
    @bvp.BoundaryCond::Neumann(0.0),
    @bvp.BoundaryCond::Neumann(0.0),
    k=3,
    n=41,
  )
  assert_eq(res.eigenvalues.length(), 3)
  let lam1 = @math.PI * @math.PI / 4.0
  let lam2 = @math.PI * @math.PI
  assert_true(Double::abs(res.eigenvalues[0]) < 1.0e-8)
  assert_true(Double::abs(res.eigenvalues[1] - lam1) < 1.0e-7)
  assert_true(Double::abs(res.eigenvalues[2] - lam2) < 1.0e-7)
  for i = 0; i < 3; i = i + 1 {
    assert_true(res.residuals[i] < 1.0e-5)
  }
  // k = 1 asks only for the constant zero mode.
  let res0 = @bvp.solve_eigen_bvp(
    _ => -1.0,
    _ => 0.0,
    _ => 0.0,
    d,
    @bvp.BoundaryCond::Neumann(0.0),
    @bvp.BoundaryCond::Neumann(0.0),
    k=1,
    n=21,
  )
  assert_eq(res0.eigenvalues.length(), 1)
  assert_true(Double::abs(res0.eigenvalues[0]) < 1.0e-8)
  // sort_by_magnitude = false orders eigenvalues ascending by value.
  let asc = @bvp.solve_eigen_bvp(
    _ => -1.0,
    _ => 0.0,
    _ => 0.0,
    d,
    @bvp.BoundaryCond::Dirichlet(0.0),
    @bvp.BoundaryCond::Dirichlet(0.0),
    k=3,
    n=31,
    sort_by_magnitude=false,
  )
  for i = 1; i < asc.eigenvalues.length(); i = i + 1 {
    assert_true(asc.eigenvalues[i - 1] <= asc.eigenvalues[i])
  }
  // Degenerate Robin(0, 0, 0) gives a rank-deficient boundary system.
  assert_true(
    r2_is_singular(() => {
      let _ = @bvp.solve_eigen_bvp(
        _ => -1.0,
        _ => 0.0,
        _ => 0.0,
        d,
        @bvp.BoundaryCond::Robin(0.0, 0.0, 0.0),
        @bvp.BoundaryCond::Dirichlet(0.0),
        k=1,
        n=11,
      )
    }),
  )
  // Degenerate Robin with zero both components on both ends.
  assert_true(
    r2_is_singular(() => {
      let _ = @bvp.solve_eigen_bvp(
        _ => -1.0,
        _ => 0.0,
        _ => 0.0,
        d,
        @bvp.BoundaryCond::Robin(0.0, 0.0, 1.0),
        @bvp.BoundaryCond::Robin(0.0, 0.0, 2.0),
        k=1,
        n=11,
      )
    }),
  )
  // Robin with non-finite coefficients is also rejected as singular.
  assert_true(
    r2_is_singular(() => {
      let _ = @bvp.solve_eigen_bvp(
        _ => -1.0,
        _ => 0.0,
        _ => 0.0,
        d,
        @bvp.BoundaryCond::Robin(0.0 / 0.0, 1.0, 0.0),
        @bvp.BoundaryCond::Dirichlet(0.0),
        k=1,
        n=11,
      )
    }),
  )
  // Robin(1, 0, 0) is equivalent to Dirichlet(0) and Robin(0, 1, 0) to
  // Neumann(0).
  let dir = @bvp.solve_eigen_bvp(
    _ => -1.0,
    _ => 0.0,
    _ => 0.0,
    d,
    @bvp.BoundaryCond::Dirichlet(0.0),
    @bvp.BoundaryCond::Dirichlet(0.0),
    k=2,
    n=31,
  )
  let robin_dir = @bvp.solve_eigen_bvp(
    _ => -1.0,
    _ => 0.0,
    _ => 0.0,
    d,
    @bvp.BoundaryCond::Robin(1.0, 0.0, 0.0),
    @bvp.BoundaryCond::Robin(2.0, 0.0, 0.0),
    k=2,
    n=31,
  )
  for i = 0; i < 2; i = i + 1 {
    assert_true(
      Double::abs(dir.eigenvalues[i] - robin_dir.eigenvalues[i]) < 1.0e-8,
    )
  }
  // Zero or non-finite weight is rejected.
  assert_true(
    r2_is_singular(() => {
      let _ = @bvp.solve_eigen_bvp(
        _ => -1.0,
        _ => 0.0,
        _ => 0.0,
        d,
        @bvp.BoundaryCond::Dirichlet(0.0),
        @bvp.BoundaryCond::Dirichlet(0.0),
        k=1,
        n=11,
        weight=_ => 0.0,
      )
    }),
  )
  assert_true(
    r2_is_singular(() => {
      let _ = @bvp.solve_eigen_bvp(
        _ => -1.0,
        _ => 0.0,
        _ => 0.0,
        d,
        @bvp.BoundaryCond::Dirichlet(0.0),
        @bvp.BoundaryCond::Dirichlet(0.0),
        k=1,
        n=11,
        weight=_ => 1.0 / 0.0,
      )
    }),
  )
}
