// Round 4 adversarial audit for v0.3.0 features:
// PiecewiseChebfun, find_roots_piecewise, weighted Gauss rules, quad_2d,
// and AaaApprox::eval_deriv.

///|
fn r4_is_invalid_domain(f : () -> Unit raise @types.ApproxError) -> Bool {
  try {
    f()
    false
  } catch {
    @types.ApproxError::InvalidDomain(_, _) => true
    _ => false
  }
}

///|
fn r4_is_invalid_degree(f : () -> Unit raise @types.ApproxError) -> Bool {
  try {
    f()
    false
  } catch {
    @types.ApproxError::InvalidDegree(_) => true
    _ => false
  }
}

///|
fn r4_is_invalid_tolerance(f : () -> Unit raise @types.ApproxError) -> Bool {
  try {
    f()
    false
  } catch {
    @types.ApproxError::InvalidTolerance(_) => true
    _ => false
  }
}

///|
fn r4_is_non_finite(f : () -> Unit raise @types.ApproxError) -> Bool {
  try {
    f()
    false
  } catch {
    @types.ApproxError::NonFiniteValue(_) => true
    _ => false
  }
}

///|
fn r4_is_max_eval(f : () -> Unit raise @types.ApproxError) -> Bool {
  try {
    f()
    false
  } catch {
    @types.ApproxError::MaxEvaluationsExceeded(_, _) => true
    _ => false
  }
}

///|
test "r4 PiecewiseChebfun rejects illegal breaks, tolerances, degrees, and non-finite functions" {
  let f = fn(x : Double) -> Double { x }
  let nan = 0.0 / 0.0
  let inf = 1.0 / 0.0
  // Break validation.
  assert_true(
    r4_is_invalid_degree(() => {
      let _ = @cheb.PiecewiseChebfun::from_breaks(f, [])
    }),
  )
  assert_true(
    r4_is_invalid_degree(() => {
      let _ = @cheb.PiecewiseChebfun::from_breaks(f, [0.0])
    }),
  )
  assert_true(
    r4_is_invalid_domain(() => {
      let _ = @cheb.PiecewiseChebfun::from_breaks(f, [0.0, 0.0])
    }),
  )
  assert_true(
    r4_is_invalid_domain(() => {
      let _ = @cheb.PiecewiseChebfun::from_breaks(f, [2.0, 1.0])
    }),
  )
  assert_true(
    r4_is_invalid_domain(() => {
      let _ = @cheb.PiecewiseChebfun::from_breaks(f, [0.0, 0.5, 0.5, 1.0])
    }),
  )
  assert_true(
    r4_is_invalid_domain(() => {
      let _ = @cheb.PiecewiseChebfun::from_breaks(f, [0.0, nan, 1.0])
    }),
  )
  assert_true(
    r4_is_invalid_domain(() => {
      let _ = @cheb.PiecewiseChebfun::from_breaks(f, [0.0, inf])
    }),
  )
  assert_true(
    r4_is_invalid_tolerance(() => {
      let _ = @cheb.PiecewiseChebfun::from_breaks(f, [0.0, 1.0], tol=0.0)
    }),
  )
  assert_true(
    r4_is_invalid_tolerance(() => {
      let _ = @cheb.PiecewiseChebfun::from_breaks(f, [0.0, 1.0], tol=nan)
    }),
  )
  assert_true(
    r4_is_invalid_degree(() => {
      let _ = @cheb.PiecewiseChebfun::from_breaks(f, [0.0, 1.0], max_degree=0)
    }),
  )
  assert_true(
    r4_is_invalid_degree(() => {
      let _ = @cheb.PiecewiseChebfun::from_breaks(
        f,
        [0.0, 1.0],
        max_degree=@types.MAX_DEGREE + 1,
      )
    }),
  )
  let nanf = fn(x : Double) -> Double { if x > 0.5 { nan } else { x } }
  assert_true(
    r4_is_non_finite(() => {
      let _ = @cheb.PiecewiseChebfun::from_breaks(nanf, [0.0, 1.0])
    }),
  )
  // max_degree=1 exercises the adaptive fallback after grid exhaustion.
  let low_deg = @cheb.PiecewiseChebfun::from_breaks(
    x => x * x,
    [0.0, 1.0],
    max_degree=1,
    tol=1.0e-6,
  )
  assert_true(Double::abs(low_deg.eval(0.5) - 0.25) < 0.3)
  // Near-zero constant exercises the absolute noise-floor chop path.
  let zero_pf = @cheb.PiecewiseChebfun::from_breaks(
    _ => 0.0,
    [-1.0, 1.0],
    tol=1.0e-13,
  )
  assert_eq(zero_pf.eval(0.3), 0.0)
  let tiny_pf = @cheb.PiecewiseChebfun::from_breaks(_ => 1.0e-20, [-1.0, 1.0])
  assert_true(Double::abs(tiny_pf.eval(0.0) - 1.0e-20) < 1.0e-25)
  // Extreme narrow and huge intervals remain finite and accurate.
  let narrow_f = fn(x : Double) -> Double { 2.0 * x + 1.0 }
  let narrow_pf = @cheb.PiecewiseChebfun::from_breaks(
    narrow_f,
    [1.0, 1.0 + 1.0e-10],
    tol=1.0e-12,
  )
  assert_true(
    Double::abs(narrow_pf.eval(1.0 + 5.0e-11) - narrow_f(1.0 + 5.0e-11)) <
    1.0e-8,
  )
  let wide = @types.Domain::new(-1.0e6, 1.0e6)
  let wide_pf = @cheb.PiecewiseChebfun::new_splitting(x => Double::abs(x), wide)
  assert_eq(wide_pf.num_pieces(), 2)
  assert_true(Double::abs(wide_pf.eval(-1.0e5) - 1.0e5) < 1.0e-4)
  assert_true(Double::abs(wide_pf.eval(1.0e5) - 1.0e5) < 1.0e-4)
}

///|
test "r4 new_splitting budgets, anomalies, piece lookup, and algebra merge paths" {
  let unit = @types.Domain::unit()
  let absf = fn(x : Double) -> Double { Double::abs(x) }
  let nan = 0.0 / 0.0
  let inf = 1.0 / 0.0
  // Parameter validation and budget exhaustion.
  assert_true(
    r4_is_invalid_tolerance(() => {
      let _ = @cheb.PiecewiseChebfun::new_splitting(absf, unit, tol=0.0)
    }),
  )
  assert_true(
    r4_is_invalid_tolerance(() => {
      let _ = @cheb.PiecewiseChebfun::new_splitting(absf, unit, tol=nan)
    }),
  )
  assert_true(
    r4_is_invalid_degree(() => {
      let _ = @cheb.PiecewiseChebfun::new_splitting(
        absf,
        unit,
        max_piece_degree=0,
      )
    }),
  )
  assert_true(
    r4_is_invalid_degree(() => {
      let _ = @cheb.PiecewiseChebfun::new_splitting(
        absf,
        unit,
        max_piece_degree=@types.MAX_DEGREE + 1,
      )
    }),
  )
  assert_true(
    r4_is_invalid_degree(() => {
      let _ = @cheb.PiecewiseChebfun::new_splitting(absf, unit, max_splits=-1)
    }),
  )
  assert_true(
    r4_is_max_eval(() => {
      let _ = @cheb.PiecewiseChebfun::new_splitting(absf, unit, max_splits=0)
    }),
  )
  assert_true(
    r4_is_max_eval(() => {
      let _ = @cheb.PiecewiseChebfun::new_splitting(
        x => Double::abs(x - 0.3),
        unit,
        max_splits=1,
      )
    }),
  )
  let nanf = fn(x : Double) -> Double { if x > 0.6 { nan } else { x } }
  assert_true(
    r4_is_non_finite(() => {
      let _ = @cheb.PiecewiseChebfun::new_splitting(nanf, unit)
    }),
  )
  // Under-resolved smooth oscillation uses midpoint splitting.
  let smooth = @cheb.PiecewiseChebfun::new_splitting(
    x => @math.sin(25.0 * x),
    unit,
    tol=1.0e-11,
    max_piece_degree=16,
    max_splits=64,
  )
  assert_true(smooth.num_pieces() > 1)
  assert_true(Double::abs(smooth.eval(0.2) - @math.sin(5.0)) < 1.0e-9)
  // Endpoint anomaly repairs: one-sided bad right, bad left, and both ends.
  let bad_right = @cheb.PiecewiseChebfun::from_breaks(
    x => if x == 1.0 { 9.0 } else { 2.0 },
    [0.0, 1.0],
  )
  assert_true(Double::abs(bad_right.eval(0.5) - 2.0) < 1.0e-12)
  assert_true(Double::abs(bad_right.eval(1.0) - 2.0) < 1.0e-12)
  let bad_left = @cheb.PiecewiseChebfun::from_breaks(
    x => if x == 0.0 { 7.0 } else { 3.0 },
    [0.0, 1.0],
  )
  assert_true(Double::abs(bad_left.eval(0.5) - 3.0) < 1.0e-12)
  let bad_both = @cheb.PiecewiseChebfun::from_breaks(
    x => if x == 0.0 || x == 1.0 { 0.0 } else { 5.0 },
    [0.0, 1.0],
  )
  assert_true(Double::abs(bad_both.eval(0.5) - 5.0) < 1.0e-12)
  // Explicit jump at an interior break.
  let step = fn(x : Double) -> Double { if x < 0.0 { -1.0 } else { 1.0 } }
  let pf_jump = @cheb.PiecewiseChebfun::from_breaks(step, [-1.0, 0.0, 1.0])
  assert_true(Double::abs(pf_jump.eval(-0.5) + 1.0) < 1.0e-12)
  assert_true(Double::abs(pf_jump.eval(0.5) - 1.0) < 1.0e-12)
  assert_true(Double::abs(pf_jump.eval(0.0) - 1.0) < 1.0e-12)
  // Piece index bounds, extrapolation outside the domain, and break copies.
  assert_true(
    r4_is_invalid_degree(() => {
      let _ = pf_jump.piece(-1)
    }),
  )
  assert_true(
    r4_is_invalid_degree(() => {
      let _ = pf_jump.piece(2)
    }),
  )
  assert_true(Double::abs(pf_jump.eval(-2.0) + 1.0) < 1.0e-12)
  assert_true(Double::abs(pf_jump.eval(2.0) - 1.0) < 1.0e-12)
  let br = pf_jump.breaks()
  br[1] = 42.0
  assert_true(Double::abs(pf_jump.breaks()[1]) < 1.0e-14)
  assert_eq(pf_jump.num_pieces(), 2)
  let dom = pf_jump.domain()
  assert_true(dom.a == -1.0 && dom.b == 1.0)
  // scale, add/sub domain mismatches, invalid tolerances, and duplicate breaks.
  assert_true(
    r4_is_non_finite(() => {
      let _ = pf_jump.scale(nan)
    }),
  )
  assert_true(
    r4_is_non_finite(() => {
      let _ = pf_jump.scale(inf)
    }),
  )
  let zscaled = pf_jump.scale(0.0)
  assert_eq(zscaled.eval(0.2), 0.0)
  let other_breaks = @cheb.PiecewiseChebfun::from_breaks(x => x * x, [
    -1.0, 5.0e-13, 1.0,
  ])
  let sum_p = pf_jump.add(other_breaks)
  assert_eq(sum_p.num_pieces(), 2)
  let diff_p = pf_jump.sub(other_breaks)
  assert_eq(diff_p.num_pieces(), 2)
  assert_true(
    r4_is_invalid_tolerance(() => {
      let _ = pf_jump.add(other_breaks, tol=0.0)
    }),
  )
  assert_true(
    r4_is_invalid_tolerance(() => {
      let _ = pf_jump.sub(other_breaks, tol=nan)
    }),
  )
  let mismatch = @cheb.PiecewiseChebfun::from_breaks(x => x * x, [
    -2.0, -1.0, 1.0,
  ])
  let add_bad = try {
    let _ = pf_jump.add(mismatch)
    false
  } catch {
    @types.ApproxError::DimensionMismatch(_) => true
    _ => false
  }
  assert_true(add_bad)
  let sub_bad = try {
    let _ = pf_jump.sub(mismatch)
    false
  } catch {
    @types.ApproxError::DimensionMismatch(_) => true
    _ => false
  }
  assert_true(sub_bad)
  // cumsum stays continuous across a smooth break and integrates correctly.
  let smooth2 = @cheb.PiecewiseChebfun::from_breaks(
    x => x * x,
    [-1.0, 0.2, 1.0],
    tol=1.0e-13,
  )
  let cs = smooth2.cumsum()
  let total = 2.0 / 3.0
  assert_true(Double::abs(cs.eval(1.0) - total) < 1.0e-11)
  assert_true(Double::abs(smooth2.diff().eval(0.5) - 1.0) < 1.0e-9)
}

///|
test "r4 find_roots_piecewise handles extreme domains, jumps, and multiple pieces" {
  let nan = 0.0 / 0.0
  let wide = @types.Domain::new(-1.0e6, 1.0e6)
  let pf_wide = @cheb.PiecewiseChebfun::new_splitting(x => Double::abs(x), wide)
  let rw = @roots.find_roots_piecewise(pf_wide)
  assert_eq(rw.length(), 1)
  assert_true(Double::abs(rw[0]) < 1.0e-8)
  // Pseudo-root at a jump from the left branch is filtered by pf.eval.
  let half_jump = fn(x : Double) -> Double {
    if x < 0.3 {
      x - 0.3
    } else {
      2.0
    }
  }
  let pf_half = @cheb.PiecewiseChebfun::from_breaks(
    half_jump,
    [-1.0, 0.3, 1.0],
    tol=1.0e-13,
  )
  assert_eq(@roots.find_roots_piecewise(pf_half).length(), 0)
  // Sign jump with no zero in either piece returns empty via early exit.
  let sign_jump = fn(x : Double) -> Double { if x < 0.3 { -1.0 } else { 1.0 } }
  let pf_sign = @cheb.PiecewiseChebfun::from_breaks(
    sign_jump,
    [-1.0, 0.3, 1.0],
    tol=1.0e-13,
  )
  assert_eq(@roots.find_roots_piecewise(pf_sign).length(), 0)
  // One root per piece around a continuous break, plus a zero function.
  let kink = fn(x : Double) -> Double {
    if x < 0.0 {
      x + 0.5
    } else {
      x - 0.5
    }
  }
  let pf_kink = @cheb.PiecewiseChebfun::from_breaks(
    kink,
    [-1.0, 0.0, 1.0],
    tol=1.0e-13,
  )
  let rk = @roots.find_roots_piecewise(pf_kink)
  assert_eq(rk.length(), 2)
  assert_true(Double::abs(rk[0] + 0.5) < 1.0e-10)
  assert_true(Double::abs(rk[1] - 0.5) < 1.0e-10)
  let pzero = @cheb.PiecewiseChebfun::from_breaks(_ => 0.0, [-1.0, 0.0, 1.0])
  assert_eq(@roots.find_roots_piecewise(pzero).length(), 0)
  assert_true(
    r4_is_invalid_tolerance(() => {
      let _ = @roots.find_roots_piecewise(pf_kink, tol=0.0)
    }),
  )
  assert_true(
    r4_is_invalid_tolerance(() => {
      let _ = @roots.find_roots_piecewise(pf_kink, tol=nan)
    }),
  )
}

///|
test "r4 weighted Gauss rules reject bad parameters and non-finite integrands" {
  let nan = 0.0 / 0.0
  let inf = 1.0 / 0.0
  // n bounds for all three families.
  assert_true(
    r4_is_invalid_degree(() => {
      let _ = @quad.gauss_jacobi_rule(0, 0.0, 0.0)
    }),
  )
  assert_true(
    r4_is_invalid_degree(() => {
      let _ = @quad.gauss_jacobi_rule(1025, 0.0, 0.0)
    }),
  )
  assert_true(
    r4_is_invalid_degree(() => {
      let _ = @quad.gauss_laguerre_rule(0)
    }),
  )
  assert_true(
    r4_is_invalid_degree(() => {
      let _ = @quad.gauss_laguerre_rule(1025)
    }),
  )
  assert_true(
    r4_is_invalid_degree(() => {
      let _ = @quad.gauss_hermite_rule(0)
    }),
  )
  assert_true(
    r4_is_invalid_degree(() => {
      let _ = @quad.gauss_hermite_rule(-1)
    }),
  )
  // alpha / beta constraints and non-finite parameters.
  assert_true(
    r4_is_invalid_domain(() => {
      let _ = @quad.gauss_jacobi_rule(4, -1.0, 0.0)
    }),
  )
  assert_true(
    r4_is_invalid_domain(() => {
      let _ = @quad.gauss_jacobi_rule(4, 0.0, -1.0)
    }),
  )
  assert_true(
    r4_is_invalid_domain(() => {
      let _ = @quad.gauss_jacobi_rule(4, -1.5, 0.0)
    }),
  )
  assert_true(
    r4_is_invalid_domain(() => {
      let _ = @quad.gauss_jacobi_rule(4, 0.0, -2.0)
    }),
  )
  assert_true(
    r4_is_non_finite(() => {
      let _ = @quad.gauss_jacobi_rule(4, nan, 0.0)
    }),
  )
  assert_true(
    r4_is_non_finite(() => {
      let _ = @quad.gauss_jacobi_rule(4, 0.0, inf)
    }),
  )
  assert_true(
    r4_is_non_finite(() => {
      let _ = @quad.gauss_jacobi_rule(2, 2000.0, 0.0)
    }),
  )
  // Valid single-node rules and reflection branch in gammaln.
  let (nx, wx) = @quad.gauss_jacobi_rule(1, 0.0, 0.0)
  assert_eq(nx.length(), 1)
  assert_true(nx[0] == 0.0 && Double::abs(wx[0] - 2.0) < 1.0e-12)
  let (nl, wl) = @quad.gauss_laguerre_rule(1)
  assert_true(nl[0] == 1.0 && wl[0] == 1.0)
  let (nh, wh) = @quad.gauss_hermite_rule(1)
  assert_true(
    nh[0] == 0.0 && Double::abs(wh[0] - Double::sqrt(@math.PI)) < 1.0e-14,
  )
  let (_, wref) = @quad.gauss_jacobi_rule(4, -0.75, -0.5)
  let mut wsum = 0.0
  for w in wref {
    wsum = wsum + w
  }
  assert_true(@types.is_finite(wsum) && wsum > 0.0)
  // Non-finite integrands are rejected at the nodes.
  assert_true(
    r4_is_non_finite(() => {
      let _ = @quad.quad_gauss_jacobi(_ => nan, 4, 0.0, 0.0)
    }),
  )
  assert_true(
    r4_is_non_finite(() => {
      let _ = @quad.quad_gauss_jacobi(_ => inf, 4, 0.0, 0.0)
    }),
  )
  assert_true(
    r4_is_non_finite(() => {
      let _ = @quad.quad_gauss_laguerre(_ => nan, 4)
    }),
  )
  assert_true(
    r4_is_non_finite(() => {
      let _ = @quad.quad_gauss_hermite(_ => inf, 4)
    }),
  )
}

///|
test "r4 quad_2d rejects illegal tolerances and non-finite integrands" {
  let d = @types.Domain::new(0.0, 1.0)
  let nan = 0.0 / 0.0
  let inf = 1.0 / 0.0
  assert_true(
    r4_is_invalid_tolerance(() => {
      let _ = @quad.quad_2d((x, y) => x + y, d, d, abs_tol=-1.0)
    }),
  )
  assert_true(
    r4_is_invalid_tolerance(() => {
      let _ = @quad.quad_2d((x, y) => x + y, d, d, rel_tol=-1.0)
    }),
  )
  assert_true(
    r4_is_invalid_tolerance(() => {
      let _ = @quad.quad_2d((x, y) => x + y, d, d, abs_tol=0.0, rel_tol=0.0)
    }),
  )
  assert_true(
    r4_is_invalid_tolerance(() => {
      let _ = @quad.quad_2d((x, y) => x + y, d, d, abs_tol=nan)
    }),
  )
  assert_true(
    r4_is_invalid_tolerance(() => {
      let _ = @quad.quad_2d((x, y) => x + y, d, d, rel_tol=inf)
    }),
  )
  assert_true(
    r4_is_non_finite(() => {
      let _ = @quad.quad_2d((_x, _y) => nan, d, d)
    }),
  )
  assert_true(
    r4_is_non_finite(() => {
      let _ = @quad.quad_2d(
        (x, y) => if x > 0.5 && y > 0.5 { inf } else { x + y },
        d,
        d,
      )
    }),
  )
}

///|
test "r4 AaaApprox eval_deriv covers zero-weight, support hits, and empty if mutable" {
  // Degenerate Loewner matrix: support point 0 has zero barycentric weight.
  let zero_w = @rational.aaa([0.0, 1.0, 2.0], [1.0, 0.0, 0.0], tol=1.0e-12)
  let w = zero_w.weights()
  assert_true(w.length() >= 1)
  // Exact support point whose barycentric weight is zero returns 0.0.
  let sp = zero_w.support_points()
  let mut zero_idx = -1
  for i = 0; i < w.length(); i = i + 1 {
    if w[i] == 0.0 {
      zero_idx = i
    }
  }
  if zero_idx >= 0 {
    assert_eq(zero_w.eval_deriv(sp[zero_idx]), 0.0)
  }
  assert_true(@types.is_finite(zero_w.eval_deriv(sp[0])))
  assert_true(@types.is_finite(zero_w.eval_deriv(0.5)))
  // Empty approximation branch is defensive; construct by clearing exposed
  // support arrays if field access is permitted.
  let empty = @rational.aaa([0.0, 1.0], [1.0, 2.0])
  empty.support_points.clear()
  empty.support_values.clear()
  empty.weights.clear()
  assert_eq(empty.eval_deriv(0.5), 0.0)
  // Analytic rational 1 / (1 + x): exact at support and off-support points.
  let d01 = @types.Domain::new(0.0, 1.0)
  let rat = @rational.aaa_function(
    x => 1.0 / (1.0 + x),
    d01,
    n_samples=60,
    tol=1.0e-13,
  )
  let sup = rat.support_points()
  let z0 = sup[0]
  assert_true(
    @types.is_finite(rat.eval_deriv(z0)) &&
    Double::abs(rat.eval_deriv(z0) + 1.0 / ((1.0 + z0) * (1.0 + z0))) < 1.0e-8,
  )
  assert_true(Double::abs(rat.eval_deriv(0.37) + 1.0 / (1.37 * 1.37)) < 1.0e-8)
}
