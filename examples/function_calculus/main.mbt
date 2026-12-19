// Adaptive Chebfun calculus, global rootfinding, and extrema on a damped
// oscillating function: f(x) = sin(5x) * exp(-x) on [0, 2].
//
// Run from the project root:
//   moon run examples/function_calculus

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
  let d = @types.Domain::new(0.0, 2.0)
  let f = @cheb.Chebfun::new(
    x => @math.sin(5.0 * x) * @math.exp(-x),
    domain=d,
    tol=1.0e-13,
  )
  let df = f.diff()
  let antideriv = f.cumsum()
  let roots = @roots.find_roots(f)
  let ext = @roots.find_extrema(f)
  // Exact integral: [e^(-x) (-sin 5x - 5 cos 5x) / 26]_0^2
  let exact_int = (
      @math.exp(-2.0) * (-@math.sin(10.0) - 5.0 * @math.cos(10.0)) + 5.0
    ) /
    26.0
  let num_int = f.definite_integral()
  let err_int = Double::abs(num_int - exact_int)
  let max_df_err = {
    let mut worst = 0.0
    for i = 0; i <= 20; i = i + 1 {
      let x = 0.1 * i.to_double()
      let exact_df = @math.exp(-x) *
        (5.0 * @math.cos(5.0 * x) - @math.sin(5.0 * x))
      let e = Double::abs(df.eval(x) - exact_df)
      if e > worst {
        worst = e
      }
    }
    worst
  }
  println("f(x) = sin(5x) * exp(-x) on [0, 2]")
  println("  Chebfun degree     : \{f.degree()}")
  println("  max |f'(x) err|    : \{max_df_err}")
  println("  definite integral  : \{num_int}  (err = \{err_int})")
  println("  cumsum(2.0)        : \{antideriv.eval(2.0)}")
  println("  roots found (\{roots.length()})    : \{fmt_doubles(roots)}")
  println("  global max         : f(\{ext.max_x}) = \{ext.max_val}")
  println("  global min         : f(\{ext.min_x}) = \{ext.min_val}")
  println("  critical points    : \{ext.critical_points.length()}")
}
