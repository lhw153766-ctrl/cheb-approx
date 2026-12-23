// Two-dimensional rectangular quadrature by nested adaptive Gauss-Kronrod.

///|
/// Integrate `f(x, y)` over the rectangle `x_domain x y_domain` using nested
/// adaptive Gauss-Kronrod G7-K15 quadrature: the inner `quad_gk` integrates
/// in `y` for each outer `x` node required by the outer `quad_gk` in `x`.
///
/// The absolute tolerance is split between the outer rule and the inner
/// integrals (scaled by the x-interval length), and the reported
/// `error_estimate` combines the outer estimate with the propagated inner
/// error bound. `evaluations` counts actual scalar evaluations of `f` and
/// `subdivisions` counts the outer interval subdivisions.
///
/// Raises `InvalidTolerance` for invalid tolerances and `NonFiniteValue` if
/// `f` produces a non-finite value.
pub fn quad_2d(
  f : (Double, Double) -> Double,
  x_domain : @types.Domain,
  y_domain : @types.Domain,
  abs_tol? : Double = 1.0e-10,
  rel_tol? : Double = 1.0e-10,
) -> QuadResult raise @types.ApproxError {
  @types.check_quad_tols(abs_tol, rel_tol)
  let x_len = x_domain.length()
  let inner_abs = 0.25 * abs_tol / x_len
  let inner_rel = 0.25 * rel_tol
  let outer_abs = 0.5 * abs_tol
  let outer_rel = 0.5 * rel_tol
  // state[0] = maximum inner error estimate observed, state[1] = total f evals.
  let state : Array[Double] = [0.0, 0.0]
  let g = fn(x : Double) -> Double {
    let inner : @types.Domain = y_domain
    let integrand = fn(y : Double) -> Double { f(x, y) }
    let res : QuadResult = quad_gk(
      integrand,
      inner,
      abs_tol=inner_abs,
      rel_tol=inner_rel,
    ) catch {
      _ =>
        {
          value: 0.0 / 0.0,
          error_estimate: 0.0,
          evaluations: 0,
          subdivisions: 0,
          converged: false,
        }
    }
    if res.value.is_nan() {
      return 0.0 / 0.0
    }
    state[1] = state[1] + res.evaluations.to_double()
    if res.error_estimate > state[0] {
      state[0] = res.error_estimate
    }
    res.value
  }
  let outer = quad_gk(g, x_domain, abs_tol=outer_abs, rel_tol=outer_rel)
  let propagated = state[0] * x_len
  let total_err = outer.error_estimate + propagated
  let target = if abs_tol > rel_tol * Double::abs(outer.value) {
    abs_tol
  } else {
    rel_tol * Double::abs(outer.value)
  }
  {
    value: outer.value,
    error_estimate: total_err,
    evaluations: state[1].to_int(),
    subdivisions: outer.subdivisions,
    converged: outer.converged && total_err <= target,
  }
}
