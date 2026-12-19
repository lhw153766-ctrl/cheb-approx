// Tests for nested Clenshaw-Curtis and Tanh-Sinh double-exponential quadrature.

///|
test "clenshaw_curtis_rule weights sum to 2 and integrate polynomials exactly" {
  let (nodes, weights) = @quad.clenshaw_curtis_rule(17)
  let mut wsum = 0.0
  for w in weights {
    wsum = wsum + w
  }
  inspect(Double::abs(wsum - 2.0) < 1.0e-14, content="true")
  // Integrate x^10 on [-1, 1] -> 2/11.
  let mut acc = 0.0
  for j = 0; j < nodes.length(); j = j + 1 {
    acc = acc + weights[j] * @math.pow(nodes[j], 10.0)
  }
  inspect(Double::abs(acc - 2.0 / 11.0) < 1.0e-14, content="true")
}

///|
test "quad_cc converges rapidly on smooth integrands" {
  let d = @types.Domain::new(0.0, 2.0)
  let r = @quad.quad_cc(
    x => @math.exp(x) * @math.sin(3.0 * x),
    d,
    abs_tol=1.0e-13,
    rel_tol=1.0e-13,
  )
  inspect(r.converged, content="true")
  let exact = (@math.exp(2.0) * (@math.sin(6.0) - 3.0 * @math.cos(6.0)) + 3.0) /
    10.0
  inspect(Double::abs(r.value - exact) < 1.0e-12, content="true")
}

///|
test "quad_tanh_sinh achieves high accuracy on singular and smooth integrals" {
  let d01 = @types.Domain::new(0.0, 1.0)
  // Smooth test.
  let rs = @quad.quad_tanh_sinh(
    x => @math.exp(x),
    d01,
    abs_tol=1.0e-13,
    rel_tol=1.0e-13,
  )
  inspect(rs.converged, content="true")
  inspect(
    Double::abs(rs.value - (@math.exp(1.0) - 1.0)) < 1.0e-13,
    content="true",
  )
  // Endpoint singularity: integral_0^1 x^(-1/2) dx = 2.
  let r_inv_sqrt = @quad.quad_tanh_sinh(
    x => 1.0 / Double::sqrt(x),
    d01,
    abs_tol=1.0e-12,
    rel_tol=1.0e-12,
  )
  inspect(r_inv_sqrt.converged, content="true")
  inspect(Double::abs(r_inv_sqrt.value - 2.0) < 1.0e-12, content="true")
  // Strong singularity: integral_0^1 x^(-0.8) dx = 5.
  let r_pow = @quad.quad_tanh_sinh(
    x => @math.pow(x, -0.8),
    d01,
    abs_tol=1.0e-11,
    rel_tol=1.0e-11,
  )
  inspect(r_pow.converged, content="true")
  inspect(Double::abs(r_pow.value - 5.0) < 1.0e-10, content="true")
  // Logarithmic singularity: integral_0^1 ln(x) dx = -1.
  let r_ln = @quad.quad_tanh_sinh(
    x => @math.ln(x),
    d01,
    abs_tol=1.0e-12,
    rel_tol=1.0e-12,
  )
  inspect(r_ln.converged, content="true")
  inspect(Double::abs(r_ln.value + 1.0) < 1.0e-12, content="true")
  // Symmetric endpoint singularity: integral_-1^1 1 / sqrt(1 - x^2) dx = pi.
  // Evaluating 1 - x^2 directly from x loses precision once offset < 1e-16,
  // capping accuracy at ~sqrt(eps) = 1e-8.
  let r_arcsin = @quad.quad_tanh_sinh(
    x => 1.0 / Double::sqrt(1.0 - x * x),
    @types.Domain::unit(),
    abs_tol=1.0e-7,
    rel_tol=1.0e-7,
  )
  inspect(Double::abs(r_arcsin.value - @math.PI) < 1.0e-7, content="true")
}
