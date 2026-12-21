///|
test "quad_tanh_sinh_offset reaches machine precision on 1/sqrt(1 - x^2)" {
  let d = @types.Domain::unit()
  let r = quad_tanh_sinh_offset(
    (_, dl, dr) => 1.0 / Double::sqrt(dl * dr),
    d,
    abs_tol=1.0e-13,
    rel_tol=1.0e-13,
  )
  inspect(r.converged, content="true")
  inspect(Double::abs(r.value - @math.PI) < 1.0e-13, content="true")
}

///|
test "quad_tanh_sinh_offset handles shifted asymmetric endpoint singularities" {
  // int_2^5 1 / sqrt((x - 2) * (5 - x)) dx = pi (affine invariance).
  let d = @types.Domain::new(2.0, 5.0)
  let r = quad_tanh_sinh_offset(
    (_, dl, dr) => 1.0 / Double::sqrt(dl * dr),
    d,
    abs_tol=1.0e-13,
    rel_tol=1.0e-13,
  )
  inspect(r.converged, content="true")
  inspect(Double::abs(r.value - @math.PI) < 1.0e-13, content="true")
  // int_0^1 (1 - x)^(-1/2) * ln(x) dx = 2 * (ln(4) - 2) = 4 ln(2) - 4.
  let u01 = @types.Domain::new(0.0, 1.0)
  let r2 = quad_tanh_sinh_offset(
    (_, dl, dr) => @math.ln(dl) / Double::sqrt(dr),
    u01,
    abs_tol=1.0e-12,
    rel_tol=1.0e-12,
  )
  let exact2 = 4.0 * @math.ln(2.0) - 4.0
  inspect(r2.converged, content="true")
  inspect(Double::abs(r2.value - exact2) < 1.0e-12, content="true")
}

///|
test "quad_osc_pair matches direct quadrature for Chebyshev basis across small and large theta" {
  let unit = @types.Domain::unit()
  for theta in [0.0, 1.0e-5, 0.5, 4.0, 25.0] {
    for k = 0; k <= 8; k = k + 1 {
      let tk = fn(t : Double) -> Double {
        @math.cos(k.to_double() * @math.acos(t))
      }
      let (rc, rs) = quad_osc_pair(
        tk,
        theta,
        unit,
        abs_tol=1.0e-12,
        rel_tol=1.0e-12,
      )
      let ref_c = quad_gk(
          t => tk(t) * @math.cos(theta * t),
          unit,
          abs_tol=1.0e-13,
          rel_tol=1.0e-13,
        ).value
      let ref_s = quad_gk(
          t => tk(t) * @math.sin(theta * t),
          unit,
          abs_tol=1.0e-13,
          rel_tol=1.0e-13,
        ).value
      inspect(Double::abs(rc.value - ref_c) < 1.0e-10, content="true")
      inspect(Double::abs(rs.value - ref_s) < 1.0e-10, content="true")
    }
  }
}

///|
test "quad_osc_pair matches closed-form exp(x) e^(i omega x) up to omega=100000" {
  let d = @types.Domain::new(0.0, 1.0)
  let e = @math.exp(1.0)
  let mut evals_1 = 0
  let mut evals_big = 0
  for omega in [0.0, 1.0e-4, 1.0, 10.0, 50.0, 1000.0, 100000.0] {
    let (rc, rs) = quad_osc_pair(
      x => @math.exp(x),
      omega,
      d,
      abs_tol=1.0e-12,
      rel_tol=1.0e-12,
    )
    let denom = 1.0 + omega * omega
    let a = e * @math.cos(omega) - 1.0
    let b = e * @math.sin(omega)
    let exact_c = (a + omega * b) / denom
    let exact_s = (b - omega * a) / denom
    inspect(rc.converged, content="true")
    inspect(rs.converged, content="true")
    inspect(Double::abs(rc.value - exact_c) < 1.0e-12, content="true")
    inspect(Double::abs(rs.value - exact_s) < 1.0e-12, content="true")
    if omega == 1.0 {
      evals_1 = rc.evaluations
    }
    if omega == 100000.0 {
      evals_big = rc.evaluations
    }
  }
  // Evaluation count is independent of frequency omega.
  inspect(evals_big == evals_1, content="true")
}

///|
test "quad_osc_cos and quad_osc_sin agree with negative omega and smooth envelopes" {
  let d = @types.Domain::new(-1.0, 2.0)
  let f = fn(x : Double) -> Double { 1.0 / (1.0 + 4.0 * x * x) }
  let omega = -7.5
  let rc = quad_osc_cos(f, omega, d, abs_tol=1.0e-11, rel_tol=1.0e-11)
  let rs = quad_osc_sin(f, omega, d, abs_tol=1.0e-11, rel_tol=1.0e-11)
  let ref_c = quad_gk(
      x => f(x) * @math.cos(omega * x),
      d,
      abs_tol=1.0e-12,
      rel_tol=1.0e-12,
    ).value
  let ref_s = quad_gk(
      x => f(x) * @math.sin(omega * x),
      d,
      abs_tol=1.0e-12,
      rel_tol=1.0e-12,
    ).value
  inspect(rc.converged, content="true")
  inspect(rs.converged, content="true")
  inspect(Double::abs(rc.value - ref_c) < 1.0e-10, content="true")
  inspect(Double::abs(rs.value - ref_s) < 1.0e-10, content="true")
}
