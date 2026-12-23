// v0.3.0 showcase: piecewise Chebyshev splitting, weighted Gauss rules,
// two-dimensional quadrature, and analytic derivatives of AAA approximants.
//
// Run from the project root:
//   moon run examples/piecewise_and_weighted_quad

///|
fn main raise {
  let unit = @types.Domain::unit()

  // 1. Auto-splitting on |x| + Heaviside(x - 0.5): cusp plus jump.
  println("1. PiecewiseChebfun auto-splitting (cusp at 0, jump at 0.5)")
  let f = fn(x : Double) -> Double {
    let step = if x < 0.5 { 0.0 } else { 1.0 }
    Double::abs(x) + step
  }
  let pf = @cheb.PiecewiseChebfun::new_splitting(f, unit)
  println(
    "   pieces = \{pf.num_pieces()}, breaks = \{pf.breaks().length()} points",
  )
  let mut max_err = 0.0
  for i = 0; i <= 40; i = i + 1 {
    let x = -1.0 + 0.05 * i.to_double()
    if Double::abs(x - 0.5) > 1.0e-8 {
      let e = Double::abs(pf.eval(x) - f(x))
      if e > max_err {
        max_err = e
      }
    }
  }
  println("   max eval error away from jump = \{max_err}")
  let exact_int = 1.5
  println(
    "   integral = \{pf.definite_integral()}  (exact = \{exact_int}, err = \{Double::abs(pf.definite_integral() - exact_int)})",
  )

  // Rootfinding across a jump: left piece has a pseudo-root at x = 0.3
  // because of the one-sided limit, right piece has the true root x = 0.6.
  println("   jump-aware rootfinding (pseudo-root at 0.3 filtered):")
  let h = fn(x : Double) -> Double { if x < 0.3 { x - 0.3 } else { x - 0.6 } }
  let pfh = @cheb.PiecewiseChebfun::from_breaks(h, [-1.0, 0.3, 1.0])
  let roots = @roots.find_roots_piecewise(pfh)
  for r in roots {
    println("     root x = \{r}  (pf.eval = \{pfh.eval(r)})")
  }

  // 2. Weighted Gauss rules.
  println("2. Weighted Gauss quadrature")
  let qj = @quad.quad_gauss_jacobi(x => x * x * x * x, 4, 1.0, 0.0)
  println(
    "   Jacobi(alpha=1,beta=0) int (1-x) x^4 = \{qj}  (exact = 0.4, err = \{Double::abs(qj - 0.4)})",
  )
  let qc = @quad.quad_gauss_jacobi(x => 1.0 - x * x, 6, -0.5, -0.5)
  println(
    "   Chebyshev int sqrt(1-x^2) = \{qc}  (exact = pi/2 = \{0.5 * @math.PI}, err = \{Double::abs(qc - 0.5 * @math.PI)})",
  )
  let ql = @quad.quad_gauss_laguerre(x => @math.cos(x), 24)
  println(
    "   Laguerre int_0^inf e^-x cos(x) = \{ql}  (exact = 0.5, err = \{Double::abs(ql - 0.5)})",
  )
  let sqpi = Double::sqrt(@math.PI)
  let exact_h = sqpi * @math.exp(-0.25)
  let qh = @quad.quad_gauss_hermite(x => @math.cos(x), 20)
  println(
    "   Hermite int e^-x^2 cos(x) = \{qh}  (exact = \{exact_h}, err = \{Double::abs(qh - exact_h)})",
  )

  // 3. Two-dimensional quadrature.
  println("3. quad_2d nested Gauss-Kronrod")
  let d01 = @types.Domain::new(0.0, 1.0)
  let r2 = @quad.quad_2d((x, y) => @math.exp(x + y), d01, d01)
  let exact2 = (@math.exp(1.0) - 1.0) * (@math.exp(1.0) - 1.0)
  println(
    "   int_0^1 int_0^1 exp(x+y) = \{r2.value}  (exact = \{exact2}, err = \{Double::abs(r2.value - exact2)})",
  )
  println(
    "   converged = \{r2.converged}, error_estimate = \{r2.error_estimate}, evals = \{r2.evaluations}",
  )
  let xd = @types.Domain::new(0.0, @math.PI)
  let yd = @types.Domain::new(0.0, 0.5 * @math.PI)
  let rsep = @quad.quad_2d((x, y) => @math.sin(x) * @math.cos(y), xd, yd)
  println(
    "   int_0^pi int_0^(pi/2) sin(x)cos(y) = \{rsep.value}  (exact = 2.0, err = \{Double::abs(rsep.value - 2.0)})",
  )

  // 4. Analytic derivative of an AAA rational approximant at a support point.
  println("4. AAA eval_deriv at exact support point")
  let rat = fn(x : Double) -> Double { 1.0 / (1.0 + x) }
  let aaa = @rational.aaa_function(rat, d01, n_samples=80, tol=1.0e-13)
  let z = aaa.support_points()[0]
  let dz = aaa.eval_deriv(z)
  let exact_dz = -1.0 / ((1.0 + z) * (1.0 + z))
  println("   support point z = \{z}")
  println(
    "   r'(z) = \{dz}, exact = \{exact_dz}, err = \{Double::abs(dz - exact_dz)}",
  )
  let x = 0.37
  let dx = aaa.eval_deriv(x)
  println(
    "   r'(0.37) = \{dx}, exact = \{-1.0 / (1.37 * 1.37)}, err = \{Double::abs(dx + 1.0 / (1.37 * 1.37))}",
  )
}
