// Adaptive Gauss-Kronrod G7-K15 quadrature, QAGS with Wynn's epsilon
// acceleration for integrable endpoint singularities, and infinite-interval
// coordinate transforms.

///|
/// Positive half-nodes of the 15-point Kronrod rule on `[-1, 1]`.
let xgk : Array[Double] = [
  0.991455371120812639206854697526329, 0.949107912342758524526189684047851, 0.864864423359769072789712788640926,
  0.741531185599394439863864773280788, 0.586087235467691130294144838258730, 0.405845151377397166906606412076961,
  0.207784955007898467600689403773245, 0.0,
]

///|
/// Corresponding 15-point Kronrod weights.
let wgk : Array[Double] = [
  0.022935322010529224963732008058970, 0.063092092629978553290700663189204, 0.104790010322250183839876322541518,
  0.140653259715525918745189590510238, 0.169004726639267902826583426598550, 0.190350578064785409913256402421014,
  0.204432940075298892414161999234649, 0.209482141084727828012999174891714,
]

///|
/// Embedded 7-point Gauss weights aligned with `xgk[1], xgk[3], xgk[5], xgk[7]`.
let wg : Array[Double] = [
  0.129484966168869693270611432679082, 0.279705391489276667901467771423780, 0.381830050505118944950369775488975,
  0.417959183673469387755102040816327,
]

///|
/// Evaluate the G7-K15 rule on `[a, b]`, returning `(estimate, error)`.
fn qk15(
  f : (Double) -> Double,
  a : Double,
  b : Double,
) -> (Double, Double) raise @types.ApproxError {
  let center = 0.5 * (a + b)
  let half = 0.5 * (b - a)
  let fc = f(center)
  if !@types.is_finite(fc) {
    raise @types.ApproxError::NonFiniteValue(
      "qk15: integrand produced non-finite value at x=" + center.to_string(),
    )
  }
  let mut resg = fc * wg[3]
  let mut resk = fc * wgk[7]
  let mut resabs = Double::abs(fc) * wgk[7]
  let fv1 : Array[Double] = Array::make(7, 0.0)
  let fv2 : Array[Double] = Array::make(7, 0.0)
  for j = 0; j < 7; j = j + 1 {
    let dx = half * xgk[j]
    let f1 = f(center - dx)
    let f2 = f(center + dx)
    if !@types.is_finite(f1) || !@types.is_finite(f2) {
      raise @types.ApproxError::NonFiniteValue(
        "qk15: integrand produced non-finite value",
      )
    }
    fv1[j] = f1
    fv2[j] = f2
    let fsum = f1 + f2
    resk = resk + wgk[j] * fsum
    resabs = resabs + wgk[j] * (Double::abs(f1) + Double::abs(f2))
    if j % 2 == 1 {
      resg = resg + wg[j / 2] * fsum
    }
  }
  let reskh = 0.5 * resk
  let mut resasc = wgk[7] * Double::abs(fc - reskh)
  for j = 0; j < 7; j = j + 1 {
    resasc = resasc +
      wgk[j] * (Double::abs(fv1[j] - reskh) + Double::abs(fv2[j] - reskh))
  }
  let result = resk * half
  let abs_half = Double::abs(half)
  let mut err = Double::abs((resk - resg) * half)
  let scale_asc = resasc * abs_half
  if scale_asc != 0.0 && err != 0.0 {
    let ratio = 200.0 * err / scale_asc
    err = if ratio < 1.0 {
      scale_asc * @math.pow(ratio, 1.5)
    } else {
      scale_asc
    }
  }
  let abs_int = resabs * abs_half
  let round_floor = 50.0 * 2.220446049250313e-16 * abs_int
  if abs_int > 1.0e-300 && err < round_floor {
    err = round_floor
  }
  (result, err)
}

///|
/// Priority-subdivision adaptive Gauss-Kronrod G7-K15 integration on `domain`.
pub fn quad_gk(
  f : (Double) -> Double,
  domain : @types.Domain,
  abs_tol? : Double = 1.0e-11,
  rel_tol? : Double = 1.0e-11,
  max_subdivisions? : Int = 512,
) -> QuadResult raise @types.ApproxError {
  @types.check_quad_tols(abs_tol, rel_tol)
  let limit = if max_subdivisions < 1 {
    1
  } else if max_subdivisions > @types.MAX_SUBINTERVALS {
    @types.MAX_SUBINTERVALS
  } else {
    max_subdivisions
  }
  let (r0, e0) = qk15(f, domain.a, domain.b)
  let mut evals = 15
  let mut total = r0
  let mut err_sum = e0
  let target0 = if abs_tol > rel_tol * Double::abs(total) {
    abs_tol
  } else {
    rel_tol * Double::abs(total)
  }
  if err_sum <= target0 {
    return {
      value: total,
      error_estimate: err_sum,
      evaluations: evals,
      subdivisions: 1,
      converged: true,
    }
  }
  let a_list : Array[Double] = [domain.a]
  let b_list : Array[Double] = [domain.b]
  let r_list : Array[Double] = [r0]
  let e_list : Array[Double] = [e0]
  while a_list.length() < limit {
    // Pick subinterval with largest error estimate.
    let mut worst = 0
    let mut worst_e = e_list[0]
    for i = 1; i < e_list.length(); i = i + 1 {
      if e_list[i] > worst_e {
        worst_e = e_list[i]
        worst = i
      }
    }
    let a = a_list[worst]
    let b = b_list[worst]
    let mid = 0.5 * (a + b)
    if mid <= a || mid >= b {
      break
    }
    let (r1, e1) = qk15(f, a, mid)
    let (r2, e2) = qk15(f, mid, b)
    evals = evals + 30
    total = total + (r1 + r2 - r_list[worst])
    err_sum = err_sum + (e1 + e2 - e_list[worst])
    if err_sum < 0.0 {
      err_sum = 0.0
    }
    a_list[worst] = a
    b_list[worst] = mid
    r_list[worst] = r1
    e_list[worst] = e1
    a_list.push(mid)
    b_list.push(b)
    r_list.push(r2)
    e_list.push(e2)
    let target = if abs_tol > rel_tol * Double::abs(total) {
      abs_tol
    } else {
      rel_tol * Double::abs(total)
    }
    if err_sum <= target {
      return {
        value: total,
        error_estimate: err_sum,
        evaluations: evals,
        subdivisions: a_list.length(),
        converged: true,
      }
    }
  }
  let target = if abs_tol > rel_tol * Double::abs(total) {
    abs_tol
  } else {
    rel_tol * Double::abs(total)
  }
  {
    value: total,
    error_estimate: err_sum,
    evaluations: evals,
    subdivisions: a_list.length(),
    converged: err_sum <= target,
  }
}

///|
/// Apply Wynn's epsilon algorithm to extrapolate a sequence `seq` of partial
/// estimates, returning `(extrapolated_value, estimated_error)`.
fn wynn_epsilon(seq : Array[Double]) -> (Double, Double) {
  let n = seq.length()
  if n == 0 {
    return (0.0, 0.0)
  }
  if n == 1 {
    return (seq[0], 1.0e300)
  }
  // Keep working table of size up to 52 (matching QUADPACK qelg).
  let start = if n > 52 { n - 52 } else { 0 }
  let len = n - start
  let ep : Array[Double] = Array::makei(len, i => seq[start + i])
  let mut best_val = ep[len - 1]
  let mut best_err = Double::abs(ep[len - 1] - ep[len - 2])
  let mut prev_diag : Array[Double] = Array::make(len, 0.0)
  for k = 1; k < len; k = k + 1 {
    let cur_len = len - k
    let next_diag : Array[Double] = Array::make(cur_len, 0.0)
    for i = 0; i < cur_len; i = i + 1 {
      let diff = ep[i + 1] - ep[i]
      if Double::abs(diff) <= 1.0e-300 {
        next_diag[i] = 1.0e300
      } else {
        let base = if k >= 2 { prev_diag[i + 1] } else { 0.0 }
        let cand = base + 1.0 / diff
        next_diag[i] = if @types.is_finite(cand) { cand } else { 1.0e300 }
      }
    }
    prev_diag = ep.copy()
    for i = 0; i < cur_len; i = i + 1 {
      ep[i] = next_diag[i]
    }
    if k % 2 == 0 {
      let val = ep[cur_len - 1]
      if @types.is_finite(val) && Double::abs(val) < 1.0e200 {
        let err = if cur_len >= 2 {
          Double::abs(val - ep[cur_len - 2])
        } else {
          Double::abs(val - best_val)
        }
        if err < best_err {
          best_err = err
          best_val = val
        }
      }
    }
  }
  (best_val, best_err)
}

///|
/// Adaptive Gauss-Kronrod G7-K15 with Wynn's epsilon-algorithm extrapolation
/// (QUADPACK `QAGS` style), effective for integrable endpoint singularities.
pub fn quad_qags(
  f : (Double) -> Double,
  domain : @types.Domain,
  abs_tol? : Double = 1.0e-10,
  rel_tol? : Double = 1.0e-10,
  max_subdivisions? : Int = 512,
) -> QuadResult raise @types.ApproxError {
  @types.check_quad_tols(abs_tol, rel_tol)
  let limit = if max_subdivisions < 1 {
    1
  } else if max_subdivisions > @types.MAX_SUBINTERVALS {
    @types.MAX_SUBINTERVALS
  } else {
    max_subdivisions
  }
  let (r0, e0) = qk15(f, domain.a, domain.b)
  let mut evals = 15
  let mut total = r0
  let mut err_sum = e0
  let a_list : Array[Double] = [domain.a]
  let b_list : Array[Double] = [domain.b]
  let r_list : Array[Double] = [r0]
  let e_list : Array[Double] = [e0]
  let mut best_val = total
  let mut best_err = err_sum
  let target0 = if abs_tol > rel_tol * Double::abs(best_val) {
    abs_tol
  } else {
    rel_tol * Double::abs(best_val)
  }
  if best_err <= target0 {
    return {
      value: best_val,
      error_estimate: best_err,
      evaluations: evals,
      subdivisions: 1,
      converged: true,
    }
  }
  let seq : Array[Double] = [total]
  let mut prev_max_size = domain.length()
  while a_list.length() < limit {
    let mut worst = 0
    let mut worst_e = e_list[0]
    for i = 1; i < e_list.length(); i = i + 1 {
      if e_list[i] > worst_e {
        worst_e = e_list[i]
        worst = i
      }
    }
    let a = a_list[worst]
    let b = b_list[worst]
    let mid = 0.5 * (a + b)
    if mid <= a || mid >= b {
      break
    }
    let (r1, e1) = qk15(f, a, mid)
    let (r2, e2) = qk15(f, mid, b)
    evals = evals + 30
    total = total + (r1 + r2 - r_list[worst])
    err_sum = err_sum + (e1 + e2 - e_list[worst])
    if err_sum < 0.0 {
      err_sum = 0.0
    }
    a_list[worst] = a
    b_list[worst] = mid
    r_list[worst] = r1
    e_list[worst] = e1
    a_list.push(mid)
    b_list.push(b)
    r_list.push(r2)
    e_list.push(e2)
    if err_sum < best_err {
      best_val = total
      best_err = err_sum
    }
    // Feed sequence when interval level halves to keep Wynn's table smooth.
    let mut cur_max = 0.0
    for i = 0; i < a_list.length(); i = i + 1 {
      let sz = b_list[i] - a_list[i]
      if sz > cur_max {
        cur_max = sz
      }
    }
    if cur_max <= 0.5 * prev_max_size || a_list.length() % 8 == 0 {
      seq.push(total)
      prev_max_size = cur_max
      if seq.length() >= 4 {
        let (ex_val, ex_err) = wynn_epsilon(seq)
        if ex_err < best_err {
          best_val = ex_val
          best_err = ex_err
        }
      }
    }
    let target = if abs_tol > rel_tol * Double::abs(best_val) {
      abs_tol
    } else {
      rel_tol * Double::abs(best_val)
    }
    if best_err <= target {
      return {
        value: best_val,
        error_estimate: best_err,
        evaluations: evals,
        subdivisions: a_list.length(),
        converged: true,
      }
    }
  }
  let target = if abs_tol > rel_tol * Double::abs(best_val) {
    abs_tol
  } else {
    rel_tol * Double::abs(best_val)
  }
  {
    value: best_val,
    error_estimate: best_err,
    evaluations: evals,
    subdivisions: a_list.length(),
    converged: best_err <= target,
  }
}

///|
/// Integrate `f` over `[a, +infinity)` via `x = a + (1 - t) / t`, `t in (0, 1]`.
pub fn quad_semi_inf_pos(
  f : (Double) -> Double,
  a : Double,
  abs_tol? : Double = 1.0e-10,
  rel_tol? : Double = 1.0e-10,
  max_subdivisions? : Int = 512,
) -> QuadResult raise @types.ApproxError {
  if !@types.is_finite(a) {
    raise @types.ApproxError::InvalidDomain(a, a)
  }
  let transformed = fn(t : Double) -> Double {
    if t <= 0.0 {
      0.0
    } else {
      let x = a + (1.0 - t) / t
      let v = f(x) / (t * t)
      if @types.is_finite(v) {
        v
      } else {
        0.0
      }
    }
  }
  quad_gk(
    transformed,
    @types.Domain::new(0.0, 1.0),
    abs_tol~,
    rel_tol~,
    max_subdivisions~,
  )
}

///|
/// Integrate `f` over `(-infinity, b]` via `x = b - (1 - t) / t`, `t in (0, 1]`.
pub fn quad_semi_inf_neg(
  f : (Double) -> Double,
  b : Double,
  abs_tol? : Double = 1.0e-10,
  rel_tol? : Double = 1.0e-10,
  max_subdivisions? : Int = 512,
) -> QuadResult raise @types.ApproxError {
  if !@types.is_finite(b) {
    raise @types.ApproxError::InvalidDomain(b, b)
  }
  let transformed = fn(t : Double) -> Double {
    if t <= 0.0 {
      0.0
    } else {
      let x = b - (1.0 - t) / t
      let v = f(x) / (t * t)
      if @types.is_finite(v) {
        v
      } else {
        0.0
      }
    }
  }
  quad_gk(
    transformed,
    @types.Domain::new(0.0, 1.0),
    abs_tol~,
    rel_tol~,
    max_subdivisions~,
  )
}

///|
/// Integrate `f` over `(-infinity, +infinity)` via `x = t / (1 - t^2)`,
/// `t in (-1, 1)`.
pub fn quad_inf(
  f : (Double) -> Double,
  abs_tol? : Double = 1.0e-10,
  rel_tol? : Double = 1.0e-10,
  max_subdivisions? : Int = 512,
) -> QuadResult raise @types.ApproxError {
  let transformed = fn(t : Double) -> Double {
    let om = 1.0 - t * t
    if om <= 0.0 {
      0.0
    } else {
      let x = t / om
      let jac = (1.0 + t * t) / (om * om)
      let v = f(x) * jac
      if @types.is_finite(v) {
        v
      } else {
        0.0
      }
    }
  }
  quad_gk(
    transformed,
    @types.Domain::unit(),
    abs_tol~,
    rel_tol~,
    max_subdivisions~,
  )
}
