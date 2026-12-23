// Cross-method differential verification suite.
//
// Each test compares independent algorithms against one another so silent
// formula or indexing errors disagree visibly:
//   - 4-way quadrature agreement (Chebfun CC, GK15, nested CC, Tanh-Sinh)
//   - O(n^2) direct DCT-I vs O(n log n) radix-2 FFT DCT-I on random vectors
//   - Fundamental Theorem of Calculus identities in both directions
//   - Global rootfinder vs sign-change bracketing and analytical roots
//   - Spectral collocation BVP vs independent 2nd-order finite-difference Thomas solver
//   - AAA rational vs Chebfun on smooth and sharply peaked functions

///|
/// Deterministic MINSTD Lehmer PRNG for reproducible tests.
priv struct Rng {
  mut state : Int64
}

///|
fn Rng::new(seed : Int) -> Rng {
  { state: seed.to_int64() % 2147483647L, }
}

///|
fn Rng::uniform(self : Rng, lo : Double, hi : Double) -> Double {
  self.state = self.state * 48271L % 2147483647L
  lo + (hi - lo) * (self.state.to_double() / 2147483647.0)
}

///|
/// Independent 2nd-order finite-difference solver (Thomas tridiagonal algorithm)
/// for `u'' + a1(x) u' + a0(x) u = rhs(x)` with Dirichlet BCs on `[a, b]`.
fn fd_thomas_dirichlet(
  a1 : (Double) -> Double,
  a0 : (Double) -> Double,
  rhs : (Double) -> Double,
  domain : @types.Domain,
  u_left : Double,
  u_right : Double,
  n_interior : Int,
) -> (Array[Double], Array[Double]) {
  let h = domain.length() / (n_interior + 1).to_double()
  let h2 = h * h
  let xs : Array[Double] = Array::makei(n_interior, i => {
    domain.a + (i + 1).to_double() * h
  })
  let sub : Array[Double] = Array::make(n_interior, 0.0)
  let diag : Array[Double] = Array::make(n_interior, 0.0)
  let sup : Array[Double] = Array::make(n_interior, 0.0)
  let b : Array[Double] = Array::make(n_interior, 0.0)
  for i = 0; i < n_interior; i = i + 1 {
    let xi = xs[i]
    let p = a1(xi)
    let q = a0(xi)
    sub[i] = 1.0 / h2 - p / (2.0 * h)
    diag[i] = -2.0 / h2 + q
    sup[i] = 1.0 / h2 + p / (2.0 * h)
    b[i] = rhs(xi)
  }
  b[0] = b[0] - sub[0] * u_left
  b[n_interior - 1] = b[n_interior - 1] - sup[n_interior - 1] * u_right
  // Forward elimination.
  for i = 1; i < n_interior; i = i + 1 {
    let w = sub[i] / diag[i - 1]
    diag[i] = diag[i] - w * sup[i - 1]
    b[i] = b[i] - w * b[i - 1]
  }
  // Back substitution.
  let u : Array[Double] = Array::make(n_interior, 0.0)
  u[n_interior - 1] = b[n_interior - 1] / diag[n_interior - 1]
  for i = n_interior - 2; i >= 0; i = i - 1 {
    u[i] = (b[i] - sup[i] * u[i + 1]) / diag[i]
  }
  (xs, u)
}

///|
test "4-way quadrature agreement across smooth integrands" {
  let d = @types.Domain::new(-0.5, 2.5)
  let funcs : Array[(Double) -> Double] = [
    x => @math.exp(-x * x) * @math.cos(3.0 * x),
    x => 1.0 / (1.0 + 4.0 * x * x),
    x => @math.sin(2.0 * x) + 0.5 * x * x * x - 1.0,
  ]
  for f in funcs {
    let cf = @cheb.Chebfun::new(f, domain=d, tol=1.0e-13)
    let i_cheb = cf.definite_integral()
    let i_gk = @quad.quad_gk(f, d, abs_tol=1.0e-12, rel_tol=1.0e-12)
    let i_cc = @quad.quad_cc(f, d, abs_tol=1.0e-12, rel_tol=1.0e-12)
    let i_ts = @quad.quad_tanh_sinh(f, d, abs_tol=1.0e-12, rel_tol=1.0e-12)
    inspect(i_gk.converged, content="true")
    inspect(i_cc.converged, content="true")
    inspect(i_ts.converged, content="true")
    inspect(Double::abs(i_cheb - i_gk.value) < 1.0e-11, content="true")
    inspect(Double::abs(i_cheb - i_cc.value) < 1.0e-11, content="true")
    inspect(Double::abs(i_cheb - i_ts.value) < 1.0e-11, content="true")
  }
}

///|
test "fast radix-2 DCT-I matches direct DCT-I on pseudo-random vectors" {
  let rng = Rng::new(20261219)
  let sizes = [9, 17, 33, 65, 129]
  for n in sizes {
    let vals : Array[Double] = Array::makei(n, _ => rng.uniform(-5.0, 5.0))
    let c_fast = @cheb.vals_to_coeffs(vals)
    let c_dir = @cheb.vals_to_coeffs_direct(vals)
    for k = 0; k < n; k = k + 1 {
      inspect(Double::abs(c_fast[k] - c_dir[k]) < 1.0e-12, content="true")
    }
    let back = @cheb.coeffs_to_vals(c_fast)
    for j = 0; j < n; j = j + 1 {
      inspect(Double::abs(back[j] - vals[j]) < 1.0e-12, content="true")
    }
  }
}

///|
test "Fundamental Theorem of Calculus holds in both directions" {
  let d = @types.Domain::new(-1.2, 1.8)
  let f = @cheb.Chebfun::new(
    x => @math.sin(2.5 * x) * @math.exp(-0.4 * x) + 0.3 * x * x,
    domain=d,
    tol=1.0e-13,
  )
  let d_cum = f.cumsum().diff()
  let cum_d = f.diff().cumsum()
  let fa = f.eval(d.a)
  for i = 0; i <= 30; i = i + 1 {
    let x = d.a + d.length() * i.to_double() / 30.0
    inspect(Double::abs(d_cum.eval(x) - f.eval(x)) < 1.0e-10, content="true")
    inspect(
      Double::abs(cum_d.eval(x) - (f.eval(x) - fa)) < 1.0e-10,
      content="true",
    )
  }
}

///|
test "global roots match bracketing and agree with extrema derivatives" {
  let d = @types.Domain::new(-2.0, 2.0)
  let f = @cheb.Chebfun::new(
    x => @math.cos(4.0 * x) - 0.3 * x,
    domain=d,
    tol=1.0e-13,
  )
  let rs = @roots.find_roots(f)
  let mut sign_changes = 0
  let grid = 1000
  let mut prev = f.eval(d.a)
  for i = 1; i <= grid; i = i + 1 {
    let x = d.a + d.length() * i.to_double() / grid.to_double()
    let cur = f.eval(x)
    if (prev < 0.0 && cur > 0.0) || (prev > 0.0 && cur < 0.0) {
      sign_changes = sign_changes + 1
    }
    prev = cur
  }
  inspect(rs.length() == sign_changes, content="true")
  for r in rs {
    inspect(Double::abs(f.eval(r)) < 1.0e-11, content="true")
  }
  let ext = @roots.find_extrema(f)
  let df = f.diff()
  for c in ext.critical_points {
    inspect(Double::abs(df.eval(c)) < 1.0e-10, content="true")
  }
}

///|
test "spectral BVP agrees with independent finite-difference Thomas solver" {
  let d = @types.Domain::new(0.0, 2.0)
  let a1 = fn(x : Double) -> Double { 0.5 * x }
  let a0 = fn(_x : Double) -> Double { -2.0 }
  let rhs = fn(x : Double) -> Double { @math.sin(3.0 * x) + 1.0 }
  let spec = @bvp.solve_linear_bvp(
    _ => 1.0,
    a1,
    a0,
    rhs,
    d,
    @bvp.BoundaryCond::Dirichlet(1.0),
    @bvp.BoundaryCond::Dirichlet(-0.5),
    tol=1.0e-11,
  )
  inspect(spec.converged, content="true")
  let (xs, u_fd) = fd_thomas_dirichlet(a1, a0, rhs, d, 1.0, -0.5, 499)
  let mut max_diff = 0.0
  for i = 0; i < xs.length(); i = i + 1 {
    let diff = Double::abs(spec.solution.eval(xs[i]) - u_fd[i])
    if diff > max_diff {
      max_diff = diff
    }
  }
  // 2nd-order FD with h = 2/500 = 0.004 has O(h^2) ~ 1.6e-5 error.
  inspect(max_diff < 5.0e-5, content="true")
}

///|
test "AAA rational agrees with Chebfun on smooth functions and beats it on sharp peaks" {
  let d = @types.Domain::unit()
  let smooth = fn(x : Double) -> Double { @math.exp(x) * @math.cos(x) }
  let cf_s = @cheb.Chebfun::new(smooth, domain=d, tol=1.0e-13)
  let aaa_s = @rational.aaa_function(smooth, d, n_samples=150, tol=1.0e-12)
  for i = 0; i <= 20; i = i + 1 {
    let x = -1.0 + 0.1 * i.to_double()
    inspect(Double::abs(cf_s.eval(x) - aaa_s.eval(x)) < 1.0e-11, content="true")
  }
  // On a steep Runge spike, AAA needs far fewer degrees of freedom than a polynomial.
  let spike = fn(x : Double) -> Double { 1.0 / (1.0 + 1000.0 * x * x) }
  let cf_p = @cheb.Chebfun::new(spike, domain=d, tol=1.0e-10, max_degree=1024)
  let aaa_p = @rational.aaa_function(spike, d, n_samples=250, tol=1.0e-12)
  inspect(aaa_p.degree() * 10 < cf_p.degree(), content="true")
  inspect(
    Double::abs(aaa_p.eval(0.02) - cf_p.eval(0.02)) < 1.0e-9,
    content="true",
  )
}

///|
test "v0.2.0 oscillatory, offset tanh-sinh, AAA-Lawson, and eigen BVP cross-checks" {
  // 1. Offset Tanh-Sinh beats naive endpoint cancellation on 1/sqrt(1-x^2).
  let unit = @types.Domain::unit()
  let r_off = @quad.quad_tanh_sinh_offset(
    (_, dl, dr) => 1.0 / Double::sqrt(dl * dr),
    unit,
    abs_tol=1.0e-13,
    rel_tol=1.0e-13,
  )
  let r_std = @quad.quad_tanh_sinh(
    x => 1.0 / Double::sqrt(1.0 - x * x),
    unit,
    abs_tol=1.0e-13,
    rel_tol=1.0e-13,
  )
  inspect(
    Double::abs(r_off.value - @math.PI) < Double::abs(r_std.value - @math.PI),
    content="true",
  )
  inspect(Double::abs(r_off.value - @math.PI) < 1.0e-13, content="true")
  // 2. Oscillatory Filon-CC agrees with Gauss-Kronrod for moderate omega.
  let d = @types.Domain::new(0.0, 2.0)
  let f = fn(x : Double) -> Double { @math.exp(-0.5 * x) / (1.0 + x * x) }
  let (rc, rs) = @quad.quad_osc_pair(
    f,
    12.0,
    d,
    abs_tol=1.0e-11,
    rel_tol=1.0e-11,
  )
  let gk_c = @quad.quad_gk(
      x => f(x) * @math.cos(12.0 * x),
      d,
      abs_tol=1.0e-12,
      rel_tol=1.0e-12,
    ).value
  let gk_s = @quad.quad_gk(
      x => f(x) * @math.sin(12.0 * x),
      d,
      abs_tol=1.0e-12,
      rel_tol=1.0e-12,
    ).value
  inspect(Double::abs(rc.value - gk_c) < 1.0e-10, content="true")
  inspect(Double::abs(rs.value - gk_s) < 1.0e-10, content="true")
  // 3. Sturm-Liouville eigenfunction satisfies u'' + lambda u = 0 via Chebfun calculus.
  let pi_dom = @types.Domain::new(0.0, @math.PI)
  let eig = @bvp.solve_eigen_bvp(
    _ => -1.0,
    _ => 0.0,
    _ => 0.0,
    pi_dom,
    @bvp.BoundaryCond::Dirichlet(0.0),
    @bvp.BoundaryCond::Dirichlet(0.0),
    k=3,
    n=37,
  )
  for i = 0; i < 3; i = i + 1 {
    let lam = eig.eigenvalues[i]
    let u = eig.eigenfunctions[i]
    let u2 = u.diff_n(2)
    // Check ODE residual pointwise at interior points independently.
    for j = 1; j < 10; j = j + 1 {
      let x = @math.PI * j.to_double() / 10.0
      inspect(
        Double::abs(-u2.eval(x) - lam * u.eval(x)) < 1.0e-7,
        content="true",
      )
    }
  }
}

///|
test "v0.3.0 PiecewiseChebfun integrals and roots cross-check quadrature" {
  let unit = @types.Domain::unit()
  let kink = fn(x : Double) -> Double { Double::abs(x - 0.3) }
  let pf = @cheb.PiecewiseChebfun::new_splitting(kink, unit)
  let r_gk = @quad.quad_gk(kink, unit, abs_tol=1.0e-12, rel_tol=1.0e-12)
  inspect(r_gk.converged, content="true")
  // Exact integral: (1.3^2 + 0.7^2) / 2 = 1.09.
  inspect(Double::abs(pf.definite_integral() - 1.09) < 1.0e-10, content="true")
  inspect(
    Double::abs(pf.definite_integral() - r_gk.value) < 1.0e-10,
    content="true",
  )
  // Continuous piecewise-smooth function vs two independent quadratures.
  let f2 = fn(x : Double) -> Double {
    if x < 0.0 {
      x * x * x
    } else {
      x * x * x + x * x * x * x
    }
  }
  let pf2 = @cheb.PiecewiseChebfun::new_splitting(f2, unit)
  let r_ts = @quad.quad_tanh_sinh(f2, unit, abs_tol=1.0e-11, rel_tol=1.0e-11)
  let r_gk2 = @quad.quad_gk(f2, unit, abs_tol=1.0e-11, rel_tol=1.0e-11)
  inspect(r_ts.converged, content="true")
  inspect(r_gk2.converged, content="true")
  inspect(
    Double::abs(pf2.definite_integral() - r_ts.value) < 1.0e-10,
    content="true",
  )
  inspect(
    Double::abs(pf2.definite_integral() - r_gk2.value) < 1.0e-10,
    content="true",
  )
  // Piecewise roots and jump-discontinuity filtering.
  let wave = fn(x : Double) -> Double { Double::abs(x - 0.5) - 0.2 }
  let pfw = @cheb.PiecewiseChebfun::from_breaks(
    wave,
    [-1.0, 0.5, 1.0],
    tol=1.0e-13,
  )
  let rs = @roots.find_roots_piecewise(pfw)
  inspect(rs.length(), content="2")
  inspect(Double::abs(rs[0] - 0.3) < 1.0e-10, content="true")
  inspect(Double::abs(rs[1] - 0.7) < 1.0e-10, content="true")
  let jump = fn(x : Double) -> Double { if x < 0.0 { x } else { 1.0 } }
  let pfj = @cheb.PiecewiseChebfun::from_breaks(
    jump,
    [-1.0, 0.0, 1.0],
    tol=1.0e-13,
  )
  inspect(@roots.find_roots_piecewise(pfj).length(), content="0")
}

///|
test "v0.3.0 weighted Gauss rules cross-check independent quadrature" {
  let unit = @types.Domain::unit()
  let f = fn(x : Double) -> Double { @math.exp(x) * @math.cos(2.0 * x) }
  // alpha = beta = 0 recovers Gauss-Legendre / adaptive Gauss-Kronrod.
  let qj0 = @quad.quad_gauss_jacobi(f, 12, 0.0, 0.0)
  let qgk = @quad.quad_gk(f, unit, abs_tol=1.0e-12, rel_tol=1.0e-12)
  inspect(Double::abs(qj0 - qgk.value) < 1.0e-11, content="true")
  // alpha = 1, beta = 0: polynomial weight (1 - x).
  let qj1 = @quad.quad_gauss_jacobi(f, 12, 1.0, 0.0)
  let qgk1 = @quad.quad_gk(
    x => (1.0 - x) * f(x),
    unit,
    abs_tol=1.0e-12,
    rel_tol=1.0e-12,
  )
  inspect(Double::abs(qj1 - qgk1.value) < 1.0e-11, content="true")
  // Chebyshev special case weights sum to pi.
  let (_, wc) = @quad.gauss_jacobi_rule(8, -0.5, -0.5)
  let mut sumc = 0.0
  for w in wc {
    sumc = sumc + w
  }
  inspect(Double::abs(sumc - @math.PI) < 1.0e-11, content="true")
  // Gauss-Laguerre vs independent semi-infinite transform.
  let ql = @quad.quad_gauss_laguerre(x => @math.cos(x), 24)
  let rl = @quad.quad_semi_inf_pos(
    x => @math.exp(-x) * @math.cos(x),
    0.0,
    abs_tol=1.0e-10,
    rel_tol=1.0e-10,
  )
  inspect(rl.converged, content="true")
  inspect(Double::abs(ql - 0.5) < 1.0e-10, content="true")
  inspect(Double::abs(ql - rl.value) < 1.0e-9, content="true")
  // Gauss-Hermite vs independent full-line transform.
  let sqpi = Double::sqrt(@math.PI)
  let exact_h = sqpi * @math.exp(-0.25)
  let qh = @quad.quad_gauss_hermite(x => @math.cos(x), 20)
  let rh = @quad.quad_inf(
    x => @math.exp(-x * x) * @math.cos(x),
    abs_tol=1.0e-10,
    rel_tol=1.0e-10,
  )
  inspect(rh.converged, content="true")
  inspect(Double::abs(qh - exact_h) < 1.0e-10, content="true")
  inspect(Double::abs(qh - rh.value) < 1.0e-9, content="true")
}

///|
test "v0.3.0 AAA analytic derivative matches Chebfun and central differences" {
  let d = @types.Domain::new(-1.0, 1.0)
  let g = fn(x : Double) -> Double { @math.exp(x) * @math.cos(x) }
  let aaa = @rational.aaa_function(g, d, n_samples=150, tol=1.0e-12)
  let cf = @cheb.Chebfun::new(g, domain=d, tol=1.0e-13)
  let dcf = cf.diff()
  let h = 1.0e-6
  for k = 1; k <= 8; k = k + 1 {
    let x = -1.0 + 0.2 * k.to_double()
    let ad = aaa.eval_deriv(x)
    let cd = (aaa.eval(x + h) - aaa.eval(x - h)) / (2.0 * h)
    inspect(Double::abs(ad - cd) < 1.0e-6, content="true")
    inspect(Double::abs(ad - dcf.eval(x)) < 1.0e-7, content="true")
  }
  // Exact rational 1/(1 + x) including an exact support-point derivative.
  let d01 = @types.Domain::new(0.0, 1.0)
  let rat = fn(x : Double) -> Double { 1.0 / (1.0 + x) }
  let ar = @rational.aaa_function(
    rat,
    d01,
    n_samples=80,
    tol=1.0e-13,
    max_terms=10,
  )
  for k = 1; k <= 8; k = k + 1 {
    let x = 0.1 * k.to_double()
    let exact = -1.0 / ((1.0 + x) * (1.0 + x))
    inspect(Double::abs(ar.eval_deriv(x) - exact) < 1.0e-9, content="true")
  }
  let sup = ar.support_points()
  let z = sup[0]
  let dz = ar.eval_deriv(z)
  inspect(@types.is_finite(dz), content="true")
  inspect(
    Double::abs(dz + 1.0 / ((1.0 + z) * (1.0 + z))) < 1.0e-9,
    content="true",
  )
}

///|
test "v0.3.0 quad_2d matches closed forms and separable products" {
  let d01 = @types.Domain::new(0.0, 1.0)
  let r1 = @quad.quad_2d((x, y) => x * x + y * y, d01, d01)
  inspect(r1.converged, content="true")
  inspect(Double::abs(r1.value - 2.0 / 3.0) < 1.0e-10, content="true")
  let r2 = @quad.quad_2d((x, y) => @math.exp(x + y), d01, d01)
  let exact_e = (@math.exp(1.0) - 1.0) * (@math.exp(1.0) - 1.0)
  inspect(r2.converged, content="true")
  inspect(Double::abs(r2.value - exact_e) < 1.0e-10, content="true")
  let xd = @types.Domain::new(0.0, @math.PI)
  let yd = @types.Domain::new(0.0, 0.5 * @math.PI)
  let sinx = fn(x : Double) -> Double { @math.sin(x) }
  let cosy = fn(y : Double) -> Double { @math.cos(y) }
  let r3 = @quad.quad_2d((x, y) => sinx(x) * cosy(y), xd, yd)
  let ix = @quad.quad_gk(sinx, xd, abs_tol=1.0e-12, rel_tol=1.0e-12)
  let iy = @quad.quad_gk(cosy, yd, abs_tol=1.0e-12, rel_tol=1.0e-12)
  inspect(r3.converged, content="true")
  inspect(Double::abs(r3.value - ix.value * iy.value) < 1.0e-10, content="true")
  inspect(Double::abs(r3.value - 2.0) < 1.0e-10, content="true")
}
