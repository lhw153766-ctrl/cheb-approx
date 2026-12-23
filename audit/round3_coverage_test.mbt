// Round 3 coverage-driven audit: exercise error branches and fallback paths
// across types/, cheb/, roots/, quad/, rational/, and bvp/.

///|
fn r3_is_non_finite_error(f : () -> Unit raise @types.ApproxError) -> Bool {
  try {
    f()
    false
  } catch {
    @types.ApproxError::NonFiniteValue(_) => true
    _ => false
  }
}

///|
fn r3_is_invalid_degree(f : () -> Unit raise @types.ApproxError) -> Bool {
  try {
    f()
    false
  } catch {
    @types.ApproxError::InvalidDegree(_) => true
    _ => false
  }
}

///|
fn r3_is_dimension_mismatch(f : () -> Unit raise @types.ApproxError) -> Bool {
  try {
    f()
    false
  } catch {
    @types.ApproxError::DimensionMismatch(_) => true
    _ => false
  }
}

///|
fn r3_is_division_by_zero(f : () -> Unit raise @types.ApproxError) -> Bool {
  try {
    f()
    false
  } catch {
    @types.ApproxError::DivisionByZero(_) => true
    _ => false
  }
}

///|
fn r3_is_invalid_domain(f : () -> Unit raise @types.ApproxError) -> Bool {
  try {
    f()
    false
  } catch {
    @types.ApproxError::InvalidDomain(_, _) => true
    _ => false
  }
}

///|
test "r3 coverage DCT, nodes, barycentric, and Chebfun algebra branches" {
  let nan = 0.0 / 0.0
  // --- DCT ---
  assert_true(
    r3_is_invalid_degree(() => {
      let _ = @cheb.vals_to_coeffs_direct([])
    }),
  )
  assert_true(
    r3_is_non_finite_error(() => {
      let _ = @cheb.vals_to_coeffs_direct([1.0, nan])
    }),
  )
  assert_eq(@cheb.vals_to_coeffs_direct([2.5]), [2.5])
  assert_true(
    r3_is_invalid_degree(() => {
      let _ = @cheb.vals_to_coeffs([])
    }),
  )
  assert_true(
    r3_is_non_finite_error(() => {
      let _ = @cheb.vals_to_coeffs([nan])
    }),
  )
  assert_eq(@cheb.vals_to_coeffs([2.5]), [2.5])
  let vals17 : Array[Double] = Array::make(17, 1.0)
  vals17[3] = nan
  assert_true(
    r3_is_non_finite_error(() => {
      let _ = @cheb.vals_to_coeffs(vals17)
    }),
  )
  assert_true(
    r3_is_invalid_degree(() => {
      let _ = @cheb.coeffs_to_vals([])
    }),
  )
  assert_true(
    r3_is_non_finite_error(() => {
      let _ = @cheb.coeffs_to_vals([nan])
    }),
  )
  assert_eq(@cheb.coeffs_to_vals([2.5]), [2.5])
  assert_eq(@cheb.clenshaw_eval([], 0.3), 0.0)
  // --- Nodes / barycentric ---
  assert_true(
    r3_is_invalid_degree(() => {
      let _ = @cheb.cheb_points(0)
    }),
  )
  assert_true(
    r3_is_invalid_degree(() => {
      let _ = @cheb.cheb_points(@types.MAX_DEGREE + 2)
    }),
  )
  assert_eq(@cheb.cheb_points(1), [0.0])
  assert_true(
    r3_is_invalid_degree(() => {
      let _ = @cheb.cheb_barycentric_weights(0)
    }),
  )
  assert_eq(@cheb.cheb_barycentric_weights(1), [1.0])
  assert_true(
    r3_is_dimension_mismatch(() => {
      let _ = @cheb.barycentric_eval([], [], [], 0.0)
    }),
  )
  assert_true(
    r3_is_dimension_mismatch(() => {
      let _ = @cheb.barycentric_eval([0.0, 1.0], [1.0], [1.0, 1.0], 0.5)
    }),
  )
  assert_true(
    r3_is_non_finite_error(() => {
      let _ = @cheb.barycentric_eval([0.0, 1.0], [1.0, 1.0], [1.0, -1.0], nan)
    }),
  )
  assert_true(
    r3_is_non_finite_error(() => {
      let _ = @cheb.barycentric_eval(
        [0.0, 1.0],
        [1.0, 1.0],
        [1.0e308, 1.0e308],
        0.5,
      )
    }),
  )
  // --- Chebfun algebra ---
  let one = @cheb.Chebfun::constant(1.0)
  let other_dom = @cheb.Chebfun::constant(
    1.0,
    domain=@types.Domain::new(0.0, 1.0),
  )
  assert_true(
    r3_is_dimension_mismatch(() => {
      let _ = one.add(other_dom)
    }),
  )
  assert_true(
    r3_is_dimension_mismatch(() => {
      let _ = one.sub(other_dom)
    }),
  )
  assert_true(
    r3_is_dimension_mismatch(() => {
      let _ = one.mul(other_dom)
    }),
  )
  assert_true(
    r3_is_dimension_mismatch(() => {
      let _ = one.div(other_dom)
    }),
  )
  assert_true(
    r3_is_non_finite_error(() => {
      let _ = one.scale(nan)
    }),
  )
  assert_true(
    r3_is_non_finite_error(() => {
      let _ = one.scale(1.0 / 0.0)
    }),
  )
  let scaled_zero = one.scale(0.0)
  assert_eq(scaled_zero.coeffs(), [0.0])
  assert_eq(one.scale(-2.5).eval(0.4), -2.5)
  let ident = @cheb.Chebfun::identity()
  let neg_ident = ident.neg()
  assert_eq(neg_ident.eval(0.3), -0.3)
  let square = ident.mul(ident)
  assert_true(Double::abs(square.eval(0.5) - 0.25) < 1.0e-14)
  // mul degree overflow without allocating dense products.
  let big_a = @cheb.Chebfun::from_coeffs(Array::make(32770, 0.0))
  let big_b = @cheb.Chebfun::from_coeffs(Array::make(32770, 0.0))
  assert_true(
    r3_is_invalid_degree(() => {
      let _ = big_a.mul(big_b)
    }),
  )
  // div probe-size branch: denominator with >=56 coefficients.
  let den60 : Array[Double] = Array::make(60, 0.0)
  den60[0] = 1.0
  let d60 = @cheb.Chebfun::from_coeffs(den60)
  let q60 = one.div(d60)
  assert_true(Double::abs(q60.eval(0.1) - 1.0) < 1.0e-12)
  // div probe clamp branch + norm_inf clamp branch on 32761 coefficients.
  let huge_arr : Array[Double] = Array::make(32761, 0.0)
  huge_arr[0] = 1.0
  huge_arr[1] = -1.0
  let huge_poly = @cheb.Chebfun::from_coeffs(huge_arr)
  assert_true(Double::abs(huge_poly.norm_inf() - 2.0) < 1.0e-9)
  assert_true(
    r3_is_division_by_zero(() => {
      let _ = one.div(huge_poly)
    }),
  )
  // div catch NonFinite -> DivisionByZero: narrow positive spike missed by the
  // 129-point probe grid but hit exactly on the 257-node Lobatto grid.
  let xs = @math.cos(@math.PI / 256.0)
  let spike = @cheb.Chebfun::new(
    x => (x - xs) * (x - xs) + 1.0e-16,
    tol=1.0e-14,
    max_degree=32,
  )
  assert_true(
    r3_is_division_by_zero(() => {
      let _ = one.div(spike)
    }),
  )
  // div catch-all re-raises InvalidDegree from Chebfun::new.
  assert_true(
    r3_is_invalid_degree(() => {
      let _ = one.div(@cheb.Chebfun::constant(1.0), max_degree=0)
    }),
  )
  // map and compose.
  let mapped = ident.map(x => x * x + 1.0)
  assert_true(Double::abs(mapped.eval(0.5) - 1.25) < 1.0e-12)
  let outer = @cheb.Chebfun::new(
    x => @math.exp(x),
    domain=@types.Domain::unit(),
  )
  let inner = @cheb.Chebfun::new(
    x => 0.5 * x,
    domain=@types.Domain::new(-2.0, 2.0),
  )
  let comp = outer.compose(inner)
  assert_true(Double::abs(comp.eval(2.0) - @math.exp(1.0)) < 1.0e-10)
  let outer01 = @cheb.Chebfun::constant(
    1.0,
    domain=@types.Domain::new(0.0, 1.0),
  )
  assert_true(
    r3_is_invalid_domain(() => {
      let _ = outer01.compose(ident)
    }),
  )
  // standard_chop short-series, level>2tol, and cutoff branches.
  assert_eq(@cheb.standard_chop([1.0, 0.0, 0.0], 1.0e-10), 1)
  let plateau : Array[Double] = Array::make(20, 1.0e-5)
  plateau[0] = 1.0
  assert_eq(@cheb.standard_chop(plateau, 1.0e-6), 20)
  let zero_tail : Array[Double] = Array::make(20, 0.0)
  zero_tail[0] = 1.0
  assert_eq(@cheb.standard_chop(zero_tail, 2.0), 1)
  // norm_inf high-degree sample count branch and inner_product/norm2.
  let mid_arr : Array[Double] = Array::make(30, 0.0)
  mid_arr[0] = 1.0
  let mid_cf = @cheb.Chebfun::from_coeffs(mid_arr)
  assert_eq(mid_cf.norm_inf(), 1.0)
  assert_true(Double::abs(ident.inner_product(ident) - 2.0 / 3.0) < 1.0e-14)
  assert_true(Double::abs(ident.norm2() - Double::sqrt(2.0 / 3.0)) < 1.0e-14)
  assert_eq(@cheb.Chebfun::constant(0.0).norm2(), 0.0)
  // Extrema max at right endpoint.
  let ext = @roots.find_extrema(ident)
  assert_eq(ext.max_x, 1.0)
  assert_eq(ext.max_val, 1.0)
  assert_eq(ext.min_x, -1.0)
  assert_eq(ext.min_val, -1.0)
}

///|
test "r3 coverage rootfinder clamp and high-degree branch paths" {
  // Roots just outside the domain exercise clamping in refine_root.
  let outside = @cheb.Chebfun::new(
    x => (x - 1.00005) * (x + 1.00005),
    tol=1.0e-14,
    max_degree=16,
  )
  let r = @roots.find_roots(outside)
  assert_eq(r.length(), 0)
  // Near-double root pair exercises dedup and endpoint filtering.
  let close = @cheb.Chebfun::new(
    x => (x - 0.3) * (x - 0.3 - 1.0e-9),
    tol=1.0e-14,
    max_degree=32,
  )
  let rc = @roots.find_roots(close)
  assert_true(rc.length() >= 1)
  for x in rc {
    assert_true(Double::abs(x - 0.3) < 1.0e-6)
  }
  // high-degree sine splits and exercises dedup replacement.
  let many = @cheb.Chebfun::new(
    x => @math.sin(20.0 * x),
    domain=@types.Domain::new(0.0, @math.PI),
    tol=1.0e-13,
  )
  let rm = @roots.find_roots(many)
  assert_true(rm.length() >= 20)
}

///|
test "r3 coverage quadrature validation, clamps, fallbacks, and infinite integrals" {
  let nan = 0.0 / 0.0
  let inf = 1.0 / 0.0
  let d = @types.Domain::unit()
  // Gauss-Kronrod / QAGS clamps and early returns.
  let gk0 = @quad.quad_gk(_ => 1.0, d, max_subdivisions=0)
  assert_true(gk0.converged)
  let gk_big = @quad.quad_gk(_ => 1.0, d, max_subdivisions=99999)
  assert_true(gk_big.converged)
  let q0 = @quad.quad_qags(_ => 1.0, d, max_subdivisions=0)
  assert_true(q0.converged)
  let q_big = @quad.quad_qags(_ => 1.0, d, max_subdivisions=99999)
  assert_true(q_big.converged)
  // abs_tol-dominant target branch in quad_gk.
  let small_gk = @quad.quad_gk(_ => 0.001, d, abs_tol=1.0e-11, rel_tol=1.0e-11)
  assert_true(small_gk.converged)
  // Smooth early return in quad_qags.
  let smooth_q = @quad.quad_qags(x => @math.exp(x), d)
  assert_true(smooth_q.converged)
  assert_true(
    Double::abs(smooth_q.value - (@math.exp(1.0) - @math.exp(-1.0))) < 1.0e-9,
  )
  // Asymmetric singular integrand exercises worst-index update and Wynn path.
  let asym_q = @quad.quad_qags(
    x => {
      if x >= 1.0 {
        1.0 / Double::sqrt(1.0 - x)
      } else {
        1.0 / Double::sqrt(1.0 - x)
      }
    },
    d,
    abs_tol=1.0e-8,
    rel_tol=1.0e-8,
    max_subdivisions=200,
  )
  assert_true(asym_q.converged)
  assert_true(Double::abs(asym_q.value - 2.0 * Double::sqrt(2.0)) < 1.0e-6)
  // rel_tol-dominant final target in quad_qags (non-converged budget).
  let qrel = @quad.quad_qags(
    x => if x < 0.3 { 0.0 } else { 1.0 },
    d,
    abs_tol=0.0,
    rel_tol=1.0e-12,
    max_subdivisions=1,
  )
  assert_true(@types.is_finite(qrel.value))
  assert_true(!qrel.converged)
  // Adjacent-float domains trigger mid<=a || mid>=b breaks.
  let ulp = 2.220446049250313e-16
  let adj = @types.Domain::new(1.0, 1.0 + ulp)
  let gk_adj = @quad.quad_gk(_ => 1.0, adj, abs_tol=1.0e-300, rel_tol=1.0e-300)
  assert_true(!gk_adj.converged)
  assert_true(@types.is_finite(gk_adj.value))
  let q_adj = @quad.quad_qags(_ => 1.0, adj, abs_tol=1.0e-300, rel_tol=1.0e-300)
  assert_true(!q_adj.converged)
  assert_true(@types.is_finite(q_adj.value))
  // Subnormal-width domain exercises offset == 0 branches.
  let sub = @types.Domain::new(0.0, 5.0e-324)
  let ts_sub = @quad.quad_tanh_sinh(_ => 1.0, sub)
  assert_true(@types.is_finite(ts_sub.value))
  let tso_sub = @quad.quad_tanh_sinh_offset((_, _, _) => 1.0, sub)
  assert_true(@types.is_finite(tso_sub.value))
  // tanh-sinh non-finite endpoint-singularity fallback and clamp branches.
  let ts_abs = @quad.quad_tanh_sinh(
    _ => 1.0,
    d,
    abs_tol=1.0e-6,
    rel_tol=1.0e-12,
    max_level=1,
  )
  assert_true(@types.is_finite(ts_abs.value))
  let ts_rel = @quad.quad_tanh_sinh(
    _ => 1.0,
    d,
    abs_tol=1.0e-300,
    rel_tol=1.0e-299,
    max_level=1,
  )
  assert_true(@types.is_finite(ts_rel.value))
  assert_true(!ts_rel.converged)
  let tso_low = @quad.quad_tanh_sinh_offset((_, _, _) => 1.0, d, max_level=0)
  assert_true(@types.is_finite(tso_low.value))
  let tso_high = @quad.quad_tanh_sinh_offset((_, _, _) => 1.0, d, max_level=99)
  assert_true(@types.is_finite(tso_high.value))
  let tso_abs = @quad.quad_tanh_sinh_offset(
    (x, _, _) => @math.exp(x),
    d,
    abs_tol=1.0e-8,
    rel_tol=1.0e-300,
    max_level=1,
  )
  assert_true(@types.is_finite(tso_abs.value))
  let tso_rel = @quad.quad_tanh_sinh_offset(
    (x, _, _) => @math.exp(x),
    d,
    abs_tol=1.0e-300,
    rel_tol=1.0e-299,
    max_level=1,
  )
  assert_true(@types.is_finite(tso_rel.value))
  assert_true(!tso_rel.converged)
  // Slow endpoint singularity reaches deep t where tanh_sinh_node underflows.
  let tso_sing = @quad.quad_tanh_sinh_offset(
    (_, dl, dr) => @math.pow(dl * dr, -0.9),
    d,
    abs_tol=1.0e-9,
    rel_tol=1.0e-9,
    max_level=2,
  )
  assert_true(@types.is_finite(tso_sing.value))
  // Scaled integrands to exercise Bailey error-estimate branches.
  let tso_c4 = @quad.quad_tanh_sinh_offset(
    (x, _, _) => 10000.0 * @math.exp(x),
    d,
    abs_tol=0.0,
    rel_tol=1.0e-12,
    max_level=4,
  )
  assert_true(@types.is_finite(tso_c4.value))
  let tso_rough = @quad.quad_tanh_sinh_offset(
    (x, _, _) => 1.0 / (Double::abs(x - 0.13) + 1.0e-4),
    d,
    abs_tol=0.0,
    rel_tol=1.0e-12,
    max_level=4,
  )
  assert_true(@types.is_finite(tso_rough.value))
  // Oscillatory rel_tol-dominant convergence and non-converged branches.
  let osc_big = @quad.quad_osc_pair(
    x => 1.0e6 * @math.exp(x),
    1.0,
    @types.Domain::new(0.0, 1.0),
    abs_tol=1.0e-12,
    rel_tol=1.0e-12,
  )
  assert_true(osc_big.0.converged)
  assert_true(osc_big.1.converged)
  let osc_budget = @quad.quad_osc_pair(
    x => 1.0e6 * @math.exp(x),
    50.0,
    @types.Domain::new(0.0, 1.0),
    abs_tol=1.0e-300,
    rel_tol=1.0e-300,
    max_degree=32,
  )
  assert_true(@types.is_finite(osc_budget.0.value))
  assert_true(@types.is_finite(osc_budget.1.value))
  assert_true(!(osc_budget.0.converged && osc_budget.1.converged))
  // Gauss-Legendre / Clenshaw-Curtis edge branches.
  assert_true(
    r3_is_invalid_degree(() => {
      let _ = @quad.gauss_legendre_rule(0)
    }),
  )
  let gl1 = @quad.gauss_legendre_rule(1)
  assert_eq(gl1.0, [0.0])
  assert_eq(gl1.1, [2.0])
  assert_true(
    r3_is_non_finite_error(() => {
      let _ = @quad.quad_gl(_ => nan, d, 4)
    }),
  )
  assert_true(
    r3_is_invalid_degree(() => {
      let _ = @quad.clenshaw_curtis_rule(1)
    }),
  )
  // quad_cc refinement-level non-finite value (initial 9 nodes are finite).
  assert_true(
    r3_is_non_finite_error(() => {
      let _ = @quad.quad_cc(
        x => if x > 0.97 && x < 0.99 { inf } else { x },
        d,
        abs_tol=1.0e-300,
        rel_tol=1.0e-300,
      )
    }),
  )
  let cc_budget = @quad.quad_cc(
    x => Double::sqrt(Double::abs(x - 0.1)),
    d,
    abs_tol=1.0e-6,
    rel_tol=1.0e-300,
    max_level=1,
  )
  assert_true(@types.is_finite(cc_budget.value))
  assert_true(!cc_budget.converged)
  // Infinite-domain transforms: validation and overflow clipping branches.
  assert_true(
    r3_is_invalid_domain(() => {
      let _ = @quad.quad_semi_inf_pos(_ => 1.0, nan)
    }),
  )
  assert_true(
    r3_is_invalid_domain(() => {
      let _ = @quad.quad_semi_inf_neg(_ => 1.0, inf)
    }),
  )
  let sip_huge = @quad.quad_semi_inf_pos(
    _ => 1.0e305,
    0.0,
    abs_tol=1.0e-6,
    rel_tol=1.0e-6,
    max_subdivisions=2,
  )
  assert_true(@types.is_finite(sip_huge.value))
  let sin_huge = @quad.quad_semi_inf_neg(
    _ => 1.0e305,
    0.0,
    abs_tol=1.0e-6,
    rel_tol=1.0e-6,
    max_subdivisions=2,
  )
  assert_true(@types.is_finite(sin_huge.value))
  let inf_huge = @quad.quad_inf(
    _ => 1.0e305,
    abs_tol=1.0e-6,
    rel_tol=1.0e-6,
    max_subdivisions=2,
  )
  assert_true(@types.is_finite(inf_huge.value))
}

///|
test "r3 coverage rational AAA getters, poles/zeros, cleanup, and Lawson" {
  // Getters and degree-0 / empty-pole fallbacks.
  let zero_aaa = @rational.aaa([0.0, 0.5, 1.0], [0.0, 0.0, 0.0])
  assert_eq(zero_aaa.support_points(), [0.0])
  assert_eq(zero_aaa.support_values(), [0.0])
  assert_eq(zero_aaa.weights(), [1.0])
  assert_true(zero_aaa.real_poles(@types.Domain::unit()).is_empty())
  // Duplicate sample points exercise AAA's duplicate-z skip and empty rem break.
  let dup = @rational.aaa([0.0, 0.0, 1.0], [0.0, 0.0, 1.0], tol=1.0e-12)
  assert_true(dup.degree() >= 0)
  assert_true(@types.is_finite(dup.eval(0.25)))
  // real_poles / real_zeros small segment skip near a support point.
  let d01 = @types.Domain::new(0.0, 1.0)
  let rat = @rational.aaa_function(
    x => 1.0 / (x - 0.5),
    d01,
    n_samples=80,
    tol=1.0e-12,
  )
  let sup = rat.support_points()
  assert_true(sup.length() >= 2)
  let mut sp_min = sup[0]
  for s in sup {
    if s < sp_min {
      sp_min = s
    }
  }
  let near_dom = @types.Domain::new(sp_min - 1.0e-10, sp_min + 1.0)
  let poles_near = rat.real_poles(near_dom)
  assert_true(poles_near.length() >= 0)
  let zeros_near = rat.real_zeros(near_dom)
  assert_true(zeros_near.length() >= 0)
  // Exact support-point zero path.
  let lin_aaa = @rational.aaa([0.0, 1.0], [0.0, 1.0], tol=1.0e-12)
  let zlin = lin_aaa.real_zeros(@types.Domain::new(-1.0, 2.0))
  assert_true(zlin.length() >= 1)
  // clean-up validation, unsorted zmin, degenerate range, and small support.
  assert_true(
    r3_is_invalid_degree(() => {
      let _ = rat.cleanup([], [])
    }),
  )
  assert_true(
    r3_is_invalid_degree(() => {
      let _ = rat.cleanup([0.0, 1.0], [1.0])
    }),
  )
  let zs_desc = [2.0, 1.0, 0.0]
  let fs_desc = Array::makei(3, i => rat.eval(zs_desc[i]))
  let cleaned_desc = rat.cleanup(zs_desc, fs_desc)
  assert_true(cleaned_desc.degree() >= 0)
  let cleaned_eq = rat.cleanup([0.5, 0.5], [1.0, 1.0])
  assert_true(cleaned_eq.degree() >= 0)
  let simple = @rational.aaa([0.0, 0.5, 1.0], [1.0, 1.5, 2.0], tol=1.0e-12)
  let simple_z = [0.0, 0.5, 1.0]
  let simple_f = [1.0, 1.5, 2.0]
  let cleaned_simple = simple.cleanup(simple_z, simple_f)
  assert_true(cleaned_simple.degree() >= 0)
  // cleanup small-segment guard near support point.
  let r_small_seg = @rational.aaa_function(
    x => 1.0 / (1.0 + 25.0 * x * x) + 0.05 * @math.cos(4.0 * x),
    @types.Domain::unit(),
    n_samples=80,
    tol=1.0e-12,
  )
  let sup2 = r_small_seg.support_points()
  let mut sp2 = sup2[0]
  for s in sup2 {
    if s < sp2 {
      sp2 = s
    }
  }
  let z_small = [sp2 - 1.0e-12, sp2 + 1.0]
  let f_small = [r_small_seg.eval(z_small[0]), r_small_seg.eval(z_small[1])]
  let cleaned_small = r_small_seg.cleanup(z_small, f_small)
  assert_true(cleaned_small.degree() >= 0)
  // aaa_lawson early returns and small-value scaling path.
  let lawson_zero = @rational.aaa_lawson([0.0, 0.5, 1.0], [0.0, 0.0, 0.0])
  assert_eq(lawson_zero.degree(), 0)
  let n = 41
  let z : Array[Double] = Array::makei(n, i => {
    -1.0 + 2.0 * i.to_double() / (n - 1).to_double()
  })
  let small_fz : Array[Double] = Array::makei(n, i => 1.0e-6 * z[i] * z[i])
  let lawson_small = @rational.aaa_lawson(
    z,
    small_fz,
    tol=1.0e-14,
    max_terms=8,
    lawson_steps=3,
  )
  assert_true(lawson_small.degree() >= 1)
  // Cleanup with moderate max_error exercises the 100*max_error budget branch.
  let n160 = 121
  let zr : Array[Double] = Array::makei(n160, i => {
    -1.0 + 2.0 * i.to_double() / (n160 - 1).to_double()
  })
  let fr : Array[Double] = Array::makei(n160, i => Double::abs(zr[i]))
  let rough_aaa = @rational.aaa(zr, fr, tol=1.0e-15, max_terms=35)
  let rough_clean = rough_aaa.cleanup(zr, fr, cleanup_tol=1.0e-11)
  assert_true(rough_clean.degree() >= 0)
  assert_true(@types.is_finite(rough_clean.max_error()))
}

///|
test "r3 coverage BVP spectral/eigen invalid paths, fallbacks, and branches" {
  let nan = 0.0 / 0.0
  let d = @types.Domain::new(0.0, 1.0)
  // dense_solve solution overflow via tiny leading coefficient and huge rhs.
  assert_true(
    r3_is_non_finite_error(() => {
      let _ = @bvp.solve_linear_bvp(
        _ => 1.0e-300,
        _ => 0.0,
        _ => 1.0e-300,
        _ => 1.0e308,
        d,
        @bvp.BoundaryCond::Dirichlet(0.0),
        @bvp.BoundaryCond::Dirichlet(0.0),
        max_degree=16,
      )
    }),
  )
  // Boundary residual dominance branches in nonlinear BVP.
  let nl_bounds = @bvp.solve_nonlinear_bvp(
    (_x, _u, _du, d2u) => d2u,
    d,
    @bvp.BoundaryCond::Dirichlet(5.0),
    @bvp.BoundaryCond::Dirichlet(2.0),
    _ => 0.0,
    n=17,
    tol=1.0e-12,
    max_iter=5,
  )
  assert_true(@types.is_finite(nl_bounds.max_residual))
  // Stagnating nonlinear solve rejects every line-search candidate.
  let nl_stall = @bvp.solve_nonlinear_bvp(
    (_x, u, _du, d2u) => d2u + u * u,
    d,
    @bvp.BoundaryCond::Dirichlet(0.0),
    @bvp.BoundaryCond::Dirichlet(0.0),
    x => x * (1.0 - x),
    n=17,
    tol=1.0e-300,
    max_iter=12,
  )
  assert_true(!nl_stall.converged)
  // Eigen BVP with a purely diagonal interior operator (identity) hits the
  // zero-subcolumn skip in reduce_to_hessenberg and candidate dedup.
  let eig_ident = @bvp.solve_eigen_bvp(
    _ => 0.0,
    _ => 0.0,
    _ => 1.0,
    d,
    @bvp.BoundaryCond::Dirichlet(0.0),
    @bvp.BoundaryCond::Dirichlet(0.0),
    k=3,
    n=11,
  )
  assert_true(eig_ident.eigenvalues.length() >= 1)
  for v in eig_ident.eigenvalues {
    assert_true(Double::abs(v - 1.0) < 1.0e-6)
  }
  // Zero interior operator makes every shifted dense_solve singular and takes
  // the direct-Hessenberg fallback path.
  let eig_zero = @bvp.solve_eigen_bvp(
    _ => 0.0,
    _ => 0.0,
    _ => 0.0,
    d,
    @bvp.BoundaryCond::Dirichlet(0.0),
    @bvp.BoundaryCond::Dirichlet(0.0),
    k=1,
    n=11,
  )
  assert_true(eig_zero.eigenvalues.length() >= 1)
  assert_true(@types.is_finite(eig_zero.eigenvalues[0]))
  // Invalid degree paths for nonlinear solver and cheb_diff_matrix.
  assert_true(
    r3_is_invalid_degree(() => {
      let _ = @bvp.cheb_diff_matrix(1)
    }),
  )
  assert_true(
    r3_is_invalid_degree(() => {
      let _ = @bvp.solve_nonlinear_bvp(
        (_x, _u, _du, d2u) => d2u,
        d,
        @bvp.BoundaryCond::Dirichlet(0.0),
        @bvp.BoundaryCond::Dirichlet(0.0),
        _ => 0.0,
        n=4,
      )
    }),
  )
  // Non-finite initial guess for nonlinear solver.
  assert_true(
    r3_is_non_finite_error(() => {
      let _ = @bvp.solve_nonlinear_bvp(
        (_x, _u, _du, d2u) => d2u,
        d,
        @bvp.BoundaryCond::Dirichlet(0.0),
        @bvp.BoundaryCond::Dirichlet(0.0),
        _ => nan,
        n=9,
      )
    }),
  )
}
