// Comparing adaptive Gauss-Kronrod, QAGS (Wynn epsilon), Clenshaw-Curtis,
// Tanh-Sinh double-exponential quadrature, and infinite-interval transforms.
//
// Run from the project root:
//   moon run examples/singular_quadrature

///|
fn main raise {
  let d01 = @types.Domain::new(0.0, 1.0)
  println("Singular and improper quadrature benchmark")
  let exact_pow = 5.0
  let r_ts_pow = @quad.quad_tanh_sinh(
    x => @math.pow(x, -0.8),
    d01,
    abs_tol=1.0e-11,
    rel_tol=1.0e-11,
  )
  println(
    "  int_0^1 x^(-0.8) dx [Tanh-Sinh] : \{r_ts_pow.value}  (err = \{Double::abs(r_ts_pow.value - exact_pow)}, evals = \{r_ts_pow.evaluations})",
  )
  let r_ts_ln = @quad.quad_tanh_sinh(
    x => @math.ln(x),
    d01,
    abs_tol=1.0e-12,
    rel_tol=1.0e-12,
  )
  let r_qags_ln = @quad.quad_qags(
    x => @math.ln(x),
    d01,
    abs_tol=1.0e-10,
    rel_tol=1.0e-10,
  )
  println(
    "  int_0^1 ln(x) dx    [Tanh-Sinh] : \{r_ts_ln.value}  (err = \{Double::abs(r_ts_ln.value + 1.0)}, evals = \{r_ts_ln.evaluations})",
  )
  println(
    "  int_0^1 ln(x) dx    [QAGS]      : \{r_qags_ln.value}  (err = \{Double::abs(r_qags_ln.value + 1.0)}, evals = \{r_qags_ln.evaluations})",
  )
  let r_ts_sqrt = @quad.quad_tanh_sinh(
    x => 1.0 / Double::sqrt(x),
    d01,
    abs_tol=1.0e-12,
    rel_tol=1.0e-12,
  )
  let r_qags_sqrt = @quad.quad_qags(
    x => 1.0 / Double::sqrt(x),
    d01,
    abs_tol=1.0e-9,
    rel_tol=1.0e-9,
  )
  println(
    "  int_0^1 x^(-1/2) dx [Tanh-Sinh] : \{r_ts_sqrt.value}  (err = \{Double::abs(r_ts_sqrt.value - 2.0)}, evals = \{r_ts_sqrt.evaluations})",
  )
  println(
    "  int_0^1 x^(-1/2) dx [QAGS]      : \{r_qags_sqrt.value}  (err = \{Double::abs(r_qags_sqrt.value - 2.0)}, evals = \{r_qags_sqrt.evaluations})",
  )
  let r_gauss = @quad.quad_semi_inf_pos(
    x => @math.exp(-x * x),
    0.0,
    abs_tol=1.0e-11,
    rel_tol=1.0e-11,
  )
  let exact_g = 0.5 * Double::sqrt(@math.PI)
  println(
    "  int_0^inf e^(-x^2)  [GK inf]    : \{r_gauss.value}  (err = \{Double::abs(r_gauss.value - exact_g)}, evals = \{r_gauss.evaluations})",
  )
  let r_full = @quad.quad_inf(
    x => 1.0 / (1.0 + x * x),
    abs_tol=1.0e-11,
    rel_tol=1.0e-11,
  )
  println(
    "  int_-inf^inf 1/(1+x^2) [GK inf] : \{r_full.value}  (err = \{Double::abs(r_full.value - @math.PI)}, evals = \{r_full.evaluations})",
  )
}
