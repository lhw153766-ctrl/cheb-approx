// Tests for adaptive Chebfun, algebra, and spectral calculus.

///|
test "adaptive chebfun approximates smooth and Runge functions accurately" {
  let d = @types.Domain::unit()
  let f_exp = @cheb.Chebfun::new(x => @math.exp(x), domain=d, tol=1.0e-14)
  inspect(f_exp.degree() <= 24, content="true")
  for i = 0; i <= 20; i = i + 1 {
    let x = -1.0 + 0.1 * i.to_double()
    inspect(Double::abs(f_exp.eval(x) - @math.exp(x)) < 1.0e-13, content="true")
  }
  let f_sin = @cheb.Chebfun::new(
    x => @math.sin(15.0 * x),
    domain=d,
    tol=1.0e-13,
  )
  for i = 0; i <= 40; i = i + 1 {
    let x = -1.0 + 0.05 * i.to_double()
    inspect(
      Double::abs(f_sin.eval(x) - @math.sin(15.0 * x)) < 1.0e-12,
      content="true",
    )
  }
  let runge = @cheb.Chebfun::new(
    x => 1.0 / (1.0 + 25.0 * x * x),
    domain=d,
    tol=1.0e-12,
  )
  for i = 0; i <= 40; i = i + 1 {
    let x = -1.0 + 0.05 * i.to_double()
    let exact = 1.0 / (1.0 + 25.0 * x * x)
    inspect(Double::abs(runge.eval(x) - exact) < 1.0e-11, content="true")
  }
}

///|
test "function algebra satisfies pointwise identities" {
  let d = @types.Domain::new(-1.0, 2.0)
  let f = @cheb.Chebfun::new(x => @math.sin(x) + 1.5, domain=d, tol=1.0e-13)
  let g = @cheb.Chebfun::new(x => 2.0 + 0.5 * x * x, domain=d, tol=1.0e-13)
  let sum = f.add(g)
  let diff = f.sub(g)
  let prod = f.mul(g)
  let quot = f.div(g, tol=1.0e-12)
  for i = 0; i <= 15; i = i + 1 {
    let x = -1.0 + 0.2 * i.to_double()
    let fx = @math.sin(x) + 1.5
    let gx = 2.0 + 0.5 * x * x
    inspect(Double::abs(sum.eval(x) - (fx + gx)) < 1.0e-12, content="true")
    inspect(Double::abs(diff.eval(x) - (fx - gx)) < 1.0e-12, content="true")
    inspect(Double::abs(prod.eval(x) - fx * gx) < 1.0e-12, content="true")
    inspect(Double::abs(quot.eval(x) - fx / gx) < 1.0e-11, content="true")
  }
  // Division by function with a zero on domain raises DivisionByZero.
  let x_id = @cheb.Chebfun::identity(domain=d)
  let div_zero = try {
    let _ = f.div(x_id)
    false
  } catch {
    @types.ApproxError::DivisionByZero(_) => true
    _ => false
  }
  inspect(div_zero, content="true")
}

///|
test "spectral diff, cumsum, and definite_integral satisfy exact identities" {
  let d = @types.Domain::new(0.0, 3.0)
  let f = @cheb.Chebfun::new(
    x => @math.exp(x) * @math.cos(2.0 * x),
    domain=d,
    tol=1.0e-13,
  )
  let df = f.diff()
  let d2f = f.diff_n(2)
  let antideriv = f.cumsum()
  let recovered = antideriv.diff()
  inspect(Double::abs(antideriv.eval(0.0)) < 1.0e-13, content="true")
  for i = 0; i <= 15; i = i + 1 {
    let x = 0.2 * i.to_double()
    let exact_df = @math.exp(x) *
      (@math.cos(2.0 * x) - 2.0 * @math.sin(2.0 * x))
    let exact_d2f = @math.exp(x) *
      (-3.0 * @math.cos(2.0 * x) - 4.0 * @math.sin(2.0 * x))
    inspect(Double::abs(df.eval(x) - exact_df) < 1.0e-10, content="true")
    inspect(Double::abs(d2f.eval(x) - exact_d2f) < 1.0e-8, content="true")
    inspect(
      Double::abs(recovered.eval(x) - f.eval(x)) < 1.0e-11,
      content="true",
    )
  }
  // Exact integral of e^x cos(2x) from 0 to 3: [e^x (cos 2x + 2 sin 2x) / 5]_0^3
  let exact_int = (
      @math.exp(3.0) * (@math.cos(6.0) + 2.0 * @math.sin(6.0)) - 1.0
    ) /
    5.0
  inspect(
    Double::abs(f.definite_integral() - exact_int) < 1.0e-13,
    content="true",
  )
  inspect(
    Double::abs(antideriv.eval(3.0) - exact_int) < 1.0e-13,
    content="true",
  )
}
