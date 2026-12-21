// Endpoint-offset Tanh-Sinh double-exponential quadrature.
//
// Standard `quad_tanh_sinh` passes only `x` to the integrand, so formulas like
// `1 / sqrt(1 - x^2)` on `[-1, 1]` suffer catastrophic cancellation in
// `1 - x^2` near `x = +-1` (limiting accuracy to ~sqrt(eps) = 1e-8).
// `quad_tanh_sinh_offset` passes `(x, delta_left, delta_right)` where
// `delta_left = x - a` and `delta_right = b - x` are evaluated without
// cancellation, allowing full ~1e-15 precision on double-endpoint singularities.

///|
/// Evaluate a single Tanh-Sinh pair at `t > 0`, forwarding cancellation-free
/// endpoint distances `(x, delta_left, delta_right)` to `f`.
fn tanh_sinh_offset_pair(
  f : (Double, Double, Double) -> Double,
  a : Double,
  b : Double,
  len : Double,
  half : Double,
  t : Double,
) -> (Double, Int) {
  let (d, w) = tanh_sinh_node(t)
  if d == 0.0 || w == 0.0 {
    return (0.0, 0)
  }
  let offset = half * d
  if offset == 0.0 {
    return (0.0, 0)
  }
  let far = len - offset
  let far_ok = far > 0.0
  let xl = a + offset
  let xr = b - offset
  let mut sum = 0.0
  let mut count = 0
  let dr_left = if far_ok { far } else { 0.0 }
  let fl = f(xl, offset, dr_left)
  if @types.is_finite(fl) {
    sum = sum + fl
    count = count + 1
  }
  let dl_right = if far_ok { far } else { 0.0 }
  let fr = f(xr, dl_right, offset)
  if @types.is_finite(fr) {
    sum = sum + fr
    count = count + 1
  }
  (w * sum, count)
}

///|
/// Adaptive Tanh-Sinh quadrature whose integrand receives
/// `(x, delta_left, delta_right)` with cancellation-free distances
/// `delta_left = x - domain.a` and `delta_right = domain.b - x`.
///
/// Example: integrate `1 / sqrt(1 - x^2)` on `[-1, 1]` via
/// `(_, dl, dr) => 1.0 / Double::sqrt(dl * dr)` to reach ~1e-15 accuracy.
pub fn quad_tanh_sinh_offset(
  f : (Double, Double, Double) -> Double,
  domain : @types.Domain,
  abs_tol? : Double = 1.0e-12,
  rel_tol? : Double = 1.0e-12,
  max_level? : Int = 9,
) -> QuadResult raise @types.ApproxError {
  @types.check_quad_tols(abs_tol, rel_tol)
  let levels = if max_level < 1 {
    1
  } else if max_level > 12 {
    12
  } else {
    max_level
  }
  let a = domain.a
  let b = domain.b
  let len = domain.length()
  let mid = domain.midpoint()
  let half = 0.5 * len
  let half_pi = 0.5 * @math.PI
  let fmid = f(mid, half, half)
  if !@types.is_finite(fmid) {
    raise @types.ApproxError::NonFiniteValue(
      "quad_tanh_sinh_offset: integrand is non-finite at midpoint x=" +
      mid.to_string(),
    )
  }
  let mut h = 1.0
  let mut unweighted_sum = half_pi * fmid
  let mut evals = 1
  for k = 1; k <= 64; k = k + 1 {
    let t = k.to_double() * h
    if t > 7.5 {
      break
    }
    let (contrib, c) = tanh_sinh_offset_pair(f, a, b, len, half, t)
    evals = evals + c
    unweighted_sum = unweighted_sum + contrib
    if c == 0 ||
      (k > 2 && Double::abs(contrib) <= 1.0e-16 * Double::abs(unweighted_sum)) {
      break
    }
  }
  let mut prev = half * h * unweighted_sum
  let mut last_err = 1.0e300
  let mut prev_err = 1.0e300
  for level = 1; level <= levels; level = level + 1 {
    h = 0.5 * h
    let mut new_sum = 0.0
    let mut k = 1
    while true {
      let t = k.to_double() * h
      if t > 7.5 {
        break
      }
      let (contrib, c) = tanh_sinh_offset_pair(f, a, b, len, half, t)
      evals = evals + c
      new_sum = new_sum + contrib
      if c == 0 ||
        (
          k > 4 &&
          Double::abs(contrib) <=
          1.0e-16 * (Double::abs(unweighted_sum) + Double::abs(new_sum))
        ) {
        break
      }
      k = k + 2
    }
    unweighted_sum = unweighted_sum + new_sum
    let cur = half * h * unweighted_sum
    let d1 = Double::abs(cur - prev)
    let err = if level >= 2 && d1 > 0.0 && prev_err > 0.0 && d1 < prev_err {
      let d2 = prev_err
      let ratio = @math.ln(d1) / @math.ln(d2)
      let est = if ratio > 1.0 && d1 < 1.0 {
        let p = @math.pow(d1, 2.0)
        if p > d1 * 1.0e-2 {
          p
        } else {
          d1
        }
      } else {
        d1
      }
      if est < d1 {
        est
      } else {
        d1
      }
    } else {
      d1
    }
    prev_err = d1
    prev = cur
    last_err = err
    let target = if abs_tol > rel_tol * Double::abs(cur) {
      abs_tol
    } else {
      rel_tol * Double::abs(cur)
    }
    if err <= target {
      return {
        value: cur,
        error_estimate: err,
        evaluations: evals,
        subdivisions: level,
        converged: true,
      }
    }
  }
  let target = if abs_tol > rel_tol * Double::abs(prev) {
    abs_tol
  } else {
    rel_tol * Double::abs(prev)
  }
  {
    value: prev,
    error_estimate: last_err,
    evaluations: evals,
    subdivisions: levels,
    converged: last_err <= target,
  }
}
