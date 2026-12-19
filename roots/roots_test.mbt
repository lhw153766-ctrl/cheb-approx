// Tests for colleague-matrix global rootfinding and extrema.

///|
test "find_roots recovers all exact roots of Chebyshev polynomials T_n" {
  let degrees = [1, 2, 3, 5, 10, 20]
  let pi = @math.PI
  for n in degrees {
    let c : Array[Double] = Array::make(n + 1, 0.0)
    c[n] = 1.0
    let cf = @cheb.Chebfun::from_coeffs(c)
    let roots = @roots.find_roots(cf)
    inspect(roots.length() == n, content="true")
    for k = 0; k < n; k = k + 1 {
      // Exact roots sorted ascending: cos((2*(n-k)-1) * pi / (2n))
      let idx = n - k
      let exact = @math.cos(
        (2 * idx - 1).to_double() * pi / (2.0 * n.to_double()),
      )
      inspect(Double::abs(roots[k] - exact) < 1.0e-11, content="true")
      inspect(Double::abs(cf.eval(roots[k])) < 1.0e-11, content="true")
    }
  }
}

///|
test "find_roots finds all 21 roots of sin(20x) on [0, pi] (exercises Boyd bisection)" {
  let pi = @math.PI
  let d = @types.Domain::new(0.0, pi)
  let cf = @cheb.Chebfun::new(x => @math.sin(20.0 * x), domain=d, tol=1.0e-13)
  inspect(cf.degree() > 48, content="true")
  let roots = @roots.find_roots(cf)
  inspect(roots.length(), content="21")
  for k = 0; k < 21; k = k + 1 {
    let exact = k.to_double() * pi / 20.0
    inspect(Double::abs(roots[k] - exact) < 1.0e-10, content="true")
    inspect(Double::abs(cf.eval(roots[k])) < 1.0e-11, content="true")
  }
}

///|
test "find_roots handles oscillatory sum sin(10x) + 0.5 cos(7x)" {
  let d = @types.Domain::unit()
  let cf = @cheb.Chebfun::new(
    x => @math.sin(10.0 * x) + 0.5 * @math.cos(7.0 * x),
    domain=d,
    tol=1.0e-13,
  )
  let roots = @roots.find_roots(cf)
  // Verify every returned root is genuinely small.
  for r in roots {
    inspect(Double::abs(cf.eval(r)) < 1.0e-11, content="true")
  }
  // Independently count sign changes on a fine grid.
  let mut sign_changes = 0
  let grid = 2000
  let mut prev = cf.eval(-1.0)
  for i = 1; i <= grid; i = i + 1 {
    let x = -1.0 + 2.0 * i.to_double() / grid.to_double()
    let cur = cf.eval(x)
    if (prev < 0.0 && cur > 0.0) || (prev > 0.0 && cur < 0.0) {
      sign_changes = sign_changes + 1
    }
    prev = cur
  }
  inspect(roots.length() == sign_changes, content="true")
}

///|
test "find_extrema recovers global min and max of sin(5x) * exp(-x)" {
  let d = @types.Domain::new(0.0, 2.0)
  let cf = @cheb.Chebfun::new(
    x => @math.sin(5.0 * x) * @math.exp(-x),
    domain=d,
    tol=1.0e-13,
  )
  let ext = @roots.find_extrema(cf)
  // Exact derivative vanishes when tan(5x) = 5 -> x_k = (atan(5) + k*pi) / 5.
  let x_max_exact = @math.atan(5.0) / 5.0
  let max_exact = @math.sin(5.0 * x_max_exact) * @math.exp(-x_max_exact)
  let x_min_exact = (@math.atan(5.0) + @math.PI) / 5.0
  let min_exact = @math.sin(5.0 * x_min_exact) * @math.exp(-x_min_exact)
  inspect(Double::abs(ext.max_x - x_max_exact) < 1.0e-10, content="true")
  inspect(Double::abs(ext.max_val - max_exact) < 1.0e-11, content="true")
  inspect(Double::abs(ext.min_x - x_min_exact) < 1.0e-10, content="true")
  inspect(Double::abs(ext.min_val - min_exact) < 1.0e-11, content="true")
  inspect(ext.critical_points.length(), content="3")
  // Regression test: decaying oscillatory function must recover all 4 roots.
  let roots = @roots.find_roots(cf)
  inspect(roots.length(), content="4")
  for k = 0; k < 4; k = k + 1 {
    let exact_r = k.to_double() * @math.PI / 5.0
    inspect(Double::abs(roots[k] - exact_r) < 1.0e-11, content="true")
  }
}
