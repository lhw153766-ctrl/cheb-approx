// Tests for Golub-Welsch Gauss-Legendre and adaptive Gauss-Kronrod quadrature.

///|
test "gauss_legendre_rule integrates polynomials of degree 2n-1 exactly" {
  let (nodes, weights) = @quad.gauss_legendre_rule(8)
  let mut wsum = 0.0
  for w in weights {
    wsum = wsum + w
  }
  inspect(Double::abs(wsum - 2.0) < 1.0e-14, content="true")
  // Nodes must be symmetric and strictly increasing.
  for i = 0; i < 4; i = i + 1 {
    inspect(Double::abs(nodes[i] + nodes[7 - i]) < 1.0e-14, content="true")
    inspect(nodes[i] < nodes[i + 1], content="true")
  }
  // Exact for x^14 on [-1, 1] -> integral = 2/15.
  let d = @types.Domain::unit()
  let val = @quad.quad_gl(x => @math.pow(x, 14.0), d, 8)
  inspect(Double::abs(val - 2.0 / 15.0) < 1.0e-14, content="true")
  // Odd polynomial x^15 -> 0.
  let odd = @quad.quad_gl(x => @math.pow(x, 15.0), d, 8)
  inspect(Double::abs(odd) < 1.0e-14, content="true")
}

///|
test "quad_gk integrates smooth, oscillatory, and peaked functions" {
  let d01 = @types.Domain::new(0.0, 1.0)
  let r1 = @quad.quad_gk(
    x => @math.exp(x),
    d01,
    abs_tol=1.0e-13,
    rel_tol=1.0e-13,
  )
  inspect(r1.converged, content="true")
  inspect(
    Double::abs(r1.value - (@math.exp(1.0) - 1.0)) < 1.0e-13,
    content="true",
  )
  // Oscillatory: integral_0^pi sin(30x) dx = 0.
  let dpi = @types.Domain::new(0.0, @math.PI)
  let r2 = @quad.quad_gk(
    x => @math.sin(30.0 * x),
    dpi,
    abs_tol=1.0e-11,
    rel_tol=1.0e-11,
  )
  inspect(r2.converged, content="true")
  inspect(Double::abs(r2.value) < 1.0e-11, content="true")
  // Sharp Lorentzian peak: integral_-1^1 1/(1 + 1000 x^2) dx = 2 atan(sqrt(1000)) / sqrt(1000)
  let s = Double::sqrt(1000.0)
  let exact_peak = 2.0 * @math.atan(s) / s
  let r3 = @quad.quad_gk(
    x => 1.0 / (1.0 + 1000.0 * x * x),
    @types.Domain::unit(),
    abs_tol=1.0e-12,
    rel_tol=1.0e-12,
  )
  inspect(r3.converged, content="true")
  inspect(Double::abs(r3.value - exact_peak) < 1.0e-12, content="true")
}

///|
test "quad_qags handles integrable endpoint singularities" {
  let d = @types.Domain::new(0.0, 1.0)
  let r_sqrt = @quad.quad_qags(
    x => 1.0 / Double::sqrt(x),
    d,
    abs_tol=1.0e-9,
    rel_tol=1.0e-9,
  )
  inspect(Double::abs(r_sqrt.value - 2.0) < 1.0e-8, content="true")
  let r_log = @quad.quad_qags(
    x => @math.ln(x),
    d,
    abs_tol=1.0e-10,
    rel_tol=1.0e-10,
  )
  inspect(r_log.converged, content="true")
  inspect(Double::abs(r_log.value + 1.0) < 1.0e-9, content="true")
}

///|
test "infinite and semi-infinite Gauss-Kronrod transforms" {
  let r_gauss = @quad.quad_semi_inf_pos(
    x => @math.exp(-x * x),
    0.0,
    abs_tol=1.0e-11,
    rel_tol=1.0e-11,
  )
  inspect(r_gauss.converged, content="true")
  inspect(
    Double::abs(r_gauss.value - 0.5 * Double::sqrt(@math.PI)) < 1.0e-10,
    content="true",
  )
  let r_neg = @quad.quad_semi_inf_neg(
    x => @math.exp(x),
    0.0,
    abs_tol=1.0e-11,
    rel_tol=1.0e-11,
  )
  inspect(r_neg.converged, content="true")
  inspect(Double::abs(r_neg.value - 1.0) < 1.0e-10, content="true")
  let r_full = @quad.quad_inf(
    x => 1.0 / (1.0 + x * x),
    abs_tol=1.0e-11,
    rel_tol=1.0e-11,
  )
  inspect(r_full.converged, content="true")
  inspect(Double::abs(r_full.value - @math.PI) < 1.0e-10, content="true")
}
