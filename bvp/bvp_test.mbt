// Tests for 1D Chebyshev spectral collocation linear and nonlinear BVPs.

///|
test "linear Dirichlet BVP u'' - u = 0 matches sinh(x) to machine precision" {
  let d = @types.Domain::new(0.0, 1.0)
  let res = @bvp.solve_linear_bvp(
    _ => 1.0,
    _ => 0.0,
    _ => -1.0,
    _ => 0.0,
    d,
    @bvp.BoundaryCond::Dirichlet(0.0),
    @bvp.BoundaryCond::Dirichlet(@math.sinh(1.0)),
    tol=1.0e-12,
  )
  inspect(res.converged, content="true")
  inspect(res.degree, content="16")
  for i = 0; i <= 20; i = i + 1 {
    let x = 0.05 * i.to_double()
    inspect(
      Double::abs(res.solution.eval(x) - @math.sinh(x)) < 1.0e-12,
      content="true",
    )
  }
}

///|
test "boundary-layer BVP 0.01 u'' - u' = 0 resolves steep exponential layer" {
  let d = @types.Domain::new(0.0, 1.0)
  let res = @bvp.solve_linear_bvp(
    _ => 0.01,
    _ => -1.0,
    _ => 0.0,
    _ => 0.0,
    d,
    @bvp.BoundaryCond::Dirichlet(0.0),
    @bvp.BoundaryCond::Dirichlet(1.0),
    tol=1.0e-10,
    max_degree=128,
  )
  inspect(res.converged, content="true")
  // Exact: (exp(100x) - 1) / (exp(100) - 1) = exp(100*(x-1)) * (1 - exp(-100x)) / (1 - exp(-100))
  let denom = 1.0 - @math.exp(-100.0)
  for i = 0; i <= 20; i = i + 1 {
    let x = 0.05 * i.to_double()
    let exact = @math.exp(100.0 * (x - 1.0)) *
      (1.0 - @math.exp(-100.0 * x)) /
      denom
    inspect(Double::abs(res.solution.eval(x) - exact) < 1.0e-9, content="true")
  }
}

///|
test "linear Neumann and Robin BVPs match exact analytical solutions" {
  // u'' = -cos(x) on [0, pi], u'(0) = 0, u(pi) = -1 -> u(x) = cos(x).
  let dpi = @types.Domain::new(0.0, @math.PI)
  let rn = @bvp.solve_linear_bvp(
    _ => 1.0,
    _ => 0.0,
    _ => 0.0,
    x => -@math.cos(x),
    dpi,
    @bvp.BoundaryCond::Neumann(0.0),
    @bvp.BoundaryCond::Dirichlet(-1.0),
    tol=1.0e-12,
  )
  inspect(rn.converged, content="true")
  for i = 0; i <= 10; i = i + 1 {
    let x = @math.PI * i.to_double() / 10.0
    inspect(
      Double::abs(rn.solution.eval(x) - @math.cos(x)) < 1.0e-11,
      content="true",
    )
  }
  // u'' = 0 on [0, 1], 2*u(0) - u'(0) = 0, u(1) = 3 -> unique exact u(x) = 2x + 1.
  let d01 = @types.Domain::new(0.0, 1.0)
  let rr = @bvp.solve_linear_bvp(
    _ => 1.0,
    _ => 0.0,
    _ => 0.0,
    _ => 0.0,
    d01,
    @bvp.BoundaryCond::Robin(2.0, -1.0, 0.0),
    @bvp.BoundaryCond::Dirichlet(3.0),
    tol=1.0e-12,
  )
  inspect(rr.converged, content="true")
  for i = 0; i <= 10; i = i + 1 {
    let x = 0.1 * i.to_double()
    inspect(
      Double::abs(rr.solution.eval(x) - (2.0 * x + 1.0)) < 1.0e-12,
      content="true",
    )
  }
}

///|
test "nonlinear Bratu equation u'' + exp(u) = 0 matches exact analytical solution" {
  let d = @types.Domain::new(0.0, 1.0)
  let res = @bvp.solve_nonlinear_bvp(
    (_x, u, _up, upp) => upp + @math.exp(u),
    d,
    @bvp.BoundaryCond::Dirichlet(0.0),
    @bvp.BoundaryCond::Dirichlet(0.0),
    x => 0.5 * x * (1.0 - x),
    n=33,
    tol=1.0e-12,
  )
  inspect(res.converged, content="true")
  inspect(res.max_residual < 1.0e-12, content="true")
  // Solve theta = sqrt(2) * cosh(theta / 4) for the smaller Bratu branch.
  let mut theta = 1.5
  for _i = 0; _i < 40; _i = _i + 1 {
    theta = Double::sqrt(2.0) * @math.cosh(0.25 * theta)
  }
  let c = @math.cosh(0.25 * theta)
  for i = 0; i <= 20; i = i + 1 {
    let x = 0.05 * i.to_double()
    let exact = -2.0 * @math.ln(@math.cosh(0.5 * theta * (x - 0.5)) / c)
    inspect(Double::abs(res.solution.eval(x) - exact) < 1.0e-11, content="true")
  }
}
