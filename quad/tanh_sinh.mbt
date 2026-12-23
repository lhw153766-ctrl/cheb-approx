// Cancellation-free Tanh-Sinh (double-exponential) quadrature (Takahasi &
// Mori 1974; Bailey, Jeyabalan & Li 2005).
//
// Evaluates nodes via distance-from-endpoint coordinate:
//   d(t) = 1 - tanh((pi/2) sinh(t)) = 2 * exp(-2s) / (1 + exp(-2s))
// where s = (pi/2) sinh(t), avoiding catastrophic cancellation near endpoints
// so integrable singularities like x^(-1/2), x^(-0.8), and ln(x) reach near
// machine precision in a few dozen evaluations.

///|
/// Double-exponential abscissa offset `d = 1 - tanh(s)` and weight
/// `w = (pi/2) cosh(t) / cosh^2(s)` computed without overflow or cancellation.
fn tanh_sinh_node(t : Double) -> (Double, Double) {
  let half_pi = 0.5 * @math.PI
  let sh = @math.sinh(t)
  let ch = @math.cosh(t)
  let s = half_pi * sh
  if s > 350.0 {
    return (0.0, 0.0)
  }
  let em2s = @math.exp(-2.0 * s)
  let op = 1.0 + em2s
  let d = 2.0 * em2s / op
  let w = 4.0 * half_pi * ch * em2s / (op * op)
  (d, w)
}

///|
/// Evaluate a single Tanh-Sinh point pair at `t > 0`, returning `(contrib, evals)`
/// while skipping underflowed endpoints that hit a singularity exactly.
fn tanh_sinh_pair(
  f : (Double) -> Double,
  a : Double,
  b : Double,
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
  let xl = a + offset
  let xr = b - offset
  // Do not discard nodes whose offset rounds to the endpoint (this happens
  // on ultra-narrow domains or deep double-exponential tails). They still
  // carry weight and sample the endpoint value; non-finite endpoint values
  // (improper endpoint singularities) are filtered below.
  let mut sum = 0.0
  let mut count = 0
  let fl = f(xl)
  if @types.is_finite(fl) {
    sum = sum + fl
    count = count + 1
  }
  let fr = f(xr)
  if @types.is_finite(fr) {
    sum = sum + fr
    count = count + 1
  }
  (w * sum, count)
}

///|
/// Adaptive Tanh-Sinh double-exponential quadrature on `domain`.
///
/// Reuses all function evaluations when halving step size `h -> h / 2`.
pub fn quad_tanh_sinh(
  f : (Double) -> Double,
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
  let mid = domain.midpoint()
  let half = 0.5 * domain.length()
  let half_pi = 0.5 * @math.PI
  let fmid = f(mid)
  if !@types.is_finite(fmid) {
    raise @types.ApproxError::NonFiniteValue(
      "quad_tanh_sinh: integrand is non-finite at midpoint x=" + mid.to_string(),
    )
  }
  let mut h = 1.0
  let mut unweighted_sum = half_pi * fmid
  let mut evals = 1
  // Base level (k = 1, 2, ... at spacing h = 1.0).
  for k = 1; k <= 64; k = k + 1 {
    let t = k.to_double() * h
    if t > 7.5 {
      break
    }
    let (contrib, c) = tanh_sinh_pair(f, a, b, half, t)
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
    // Sample only odd multiples of the new h (even multiples were already summed).
    let mut k = 1
    while true {
      let t = k.to_double() * h
      if t > 7.5 {
        break
      }
      let (contrib, c) = tanh_sinh_pair(f, a, b, half, t)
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
    // Bailey's conservative error estimate for double-exponential quadrature.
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
