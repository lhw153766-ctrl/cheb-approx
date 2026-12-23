// Tests for 2D rectangular quadrature (`quad_2d`).

///|
test "quad_2d integrates polynomials and smooth functions on rectangles" {
  let d01 = @types.Domain::new(0.0, 1.0)
  let r_poly = @quad.quad_2d((x, y) => x * x + y * y, d01, d01)
  inspect(r_poly.converged, content="true")
  inspect(Double::abs(r_poly.value - 2.0 / 3.0) < 1.0e-10, content="true")
  inspect(r_poly.evaluations > 0, content="true")
  inspect(r_poly.error_estimate < 1.0e-10, content="true")
  let r_exp = @quad.quad_2d((x, y) => @math.exp(x + y), d01, d01)
  let exact_exp = (@math.exp(1.0) - 1.0) * (@math.exp(1.0) - 1.0)
  inspect(r_exp.converged, content="true")
  inspect(Double::abs(r_exp.value - exact_exp) < 1.0e-10, content="true")
  // Smooth non-separable integrand with closed form:
  // integral_0^2 integral_0^1 (x^2 y + x y^2) dy dx = 1 + ? computed exactly.
  let dx = @types.Domain::new(0.0, 2.0)
  let r_mix = @quad.quad_2d((x, y) => x * x * y + x * y * y, dx, d01)
  // int_0^2 x^2 dx = 8/3, int_0^1 y dy = 1/2 -> 4/3;
  // int_0^2 x dx = 2, int_0^1 y^2 dy = 1/3 -> 2/3; total = 2.
  inspect(r_mix.converged, content="true")
  inspect(Double::abs(r_mix.value - 2.0) < 1.0e-10, content="true")
}

///|
test "quad_2d matches separable product of 1D quadrature" {
  let xd = @types.Domain::new(0.0, @math.PI)
  let yd = @types.Domain::new(0.0, 0.5 * @math.PI)
  let fx = fn(x : Double) -> Double { @math.sin(x) }
  let fy = fn(y : Double) -> Double { @math.cos(y) }
  let r2 = @quad.quad_2d((x, y) => fx(x) * fy(y), xd, yd)
  let ix = @quad.quad_gk(fx, xd, abs_tol=1.0e-12, rel_tol=1.0e-12)
  let iy = @quad.quad_gk(fy, yd, abs_tol=1.0e-12, rel_tol=1.0e-12)
  inspect(r2.converged, content="true")
  inspect(Double::abs(r2.value - ix.value * iy.value) < 1.0e-10, content="true")
  // Exact value: (int_0^pi sin) * (int_0^{pi/2} cos) = 2 * 1 = 2.
  inspect(Double::abs(r2.value - 2.0) < 1.0e-10, content="true")
}

///|
test "quad_2d validates tolerances and propagates non-finite values" {
  let d = @types.Domain::new(0.0, 1.0)
  let bad_zero = try {
    let _ = @quad.quad_2d((x, y) => x + y, d, d, abs_tol=0.0, rel_tol=0.0)
    false
  } catch {
    @types.ApproxError::InvalidTolerance(_) => true
    _ => false
  }
  inspect(bad_zero, content="true")
  let bad_neg = try {
    let _ = @quad.quad_2d((x, y) => x + y, d, d, abs_tol=-1.0, rel_tol=1.0e-8)
    false
  } catch {
    @types.ApproxError::InvalidTolerance(_) => true
    _ => false
  }
  inspect(bad_neg, content="true")
  let nanf = fn(x : Double, _y : Double) -> Double {
    if x > 0.6 {
      0.0 / 0.0
    } else {
      x
    }
  }
  let bad_val = try {
    let _ = @quad.quad_2d(nanf, d, d)
    false
  } catch {
    @types.ApproxError::NonFiniteValue(_) => true
    _ => false
  }
  inspect(bad_val, content="true")
}
