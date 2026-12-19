// Demonstrates AAA rational compression vs Chebyshev polynomial degree on a
// sharp Lorentzian spike, analytic-continuation pole detection, and 1D
// spectral collocation for a boundary-layer BVP and the nonlinear Bratu BVP.
//
// Run from the project root:
//   moon run examples/rational_and_bvp

///|
fn fmt_doubles(xs : Array[Double]) -> String {
  let buf = StringBuilder()
  buf.write_string("[")
  for i = 0; i < xs.length(); i = i + 1 {
    if i > 0 {
      buf.write_string(", ")
    }
    buf.write_string(xs[i].to_string())
  }
  buf.write_string("]")
  buf.to_string()
}

///|
fn main raise {
  let unit = @types.Domain::unit()
  let spike = fn(x : Double) -> Double { 1.0 / (1.0 + 1000.0 * x * x) }
  let cf_spike = @cheb.Chebfun::new(
    spike,
    domain=unit,
    tol=1.0e-10,
    max_degree=1024,
  )
  let aaa_spike = @rational.aaa_function(
    spike,
    unit,
    n_samples=250,
    tol=1.0e-12,
  )
  println("Sharp Runge peak f(x) = 1 / (1 + 1000 x^2) on [-1, 1]")
  println("  Chebfun degree : \{cf_spike.degree()} (tol=1e-10)")
  println(
    "  AAA degree     : \{aaa_spike.degree()} (max_err = \{aaa_spike.max_error()})",
  )
  let rat = fn(x : Double) -> Double { (x * x + 1.0) / (x * x - 4.0) }
  let aaa_rat = @rational.aaa_function(rat, unit, n_samples=100, tol=1.0e-12)
  let poles = aaa_rat.real_poles(@types.Domain::new(-3.0, 3.0))
  println(
    "Analytic continuation of (x^2 + 1)/(x^2 - 4) sampled only on [-1, 1]",
  )
  println(
    "  AAA degree     : \{aaa_rat.degree()}, poles found on [-3, 3] = \{fmt_doubles(poles)}",
  )
  let d01 = @types.Domain::new(0.0, 1.0)
  let bl = @bvp.solve_linear_bvp(
    _ => 0.01,
    _ => -1.0,
    _ => 0.0,
    _ => 0.0,
    d01,
    @bvp.BoundaryCond::Dirichlet(0.0),
    @bvp.BoundaryCond::Dirichlet(1.0),
    tol=1.0e-10,
    max_degree=128,
  )
  let denom = 1.0 - @math.exp(-100.0)
  let bl_err = {
    let mut worst = 0.0
    for i = 0; i <= 20; i = i + 1 {
      let x = 0.05 * i.to_double()
      let exact = @math.exp(100.0 * (x - 1.0)) *
        (1.0 - @math.exp(-100.0 * x)) /
        denom
      let e = Double::abs(bl.solution.eval(x) - exact)
      if e > worst {
        worst = e
      }
    }
    worst
  }
  println("Boundary-layer BVP: 0.01 u'' - u' = 0, u(0)=0, u(1)=1")
  println(
    "  degree = \{bl.degree}, converged = \{bl.converged}, max_err = \{bl_err}",
  )
  let bratu = @bvp.solve_nonlinear_bvp(
    (_x, u, _up, upp) => upp + @math.exp(u),
    d01,
    @bvp.BoundaryCond::Dirichlet(0.0),
    @bvp.BoundaryCond::Dirichlet(0.0),
    x => 0.5 * x * (1.0 - x),
    n=33,
    tol=1.0e-12,
  )
  println("Nonlinear Bratu BVP: u'' + exp(u) = 0, u(0)=u(1)=0")
  println(
    "  iters = \{bratu.iterations}, converged = \{bratu.converged}, residual = \{bratu.max_residual}, u(0.5) = \{bratu.solution.eval(0.5)}",
  )
}
