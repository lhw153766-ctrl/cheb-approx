// Filon-Clenshaw-Curtis oscillatory quadrature (Dominguez, Graham & Smythe 2011).
//
// Computes:
//   int_a^b f(x) cos(omega * x) dx
//   int_a^b f(x) sin(omega * x) dx
// by expanding the smooth envelope f(mid + half * t) in Chebyshev polynomials
// via fast DCT-I and evaluating the exact modified Chebyshev moments:
//   M_k(theta) = int_{-1}^1 T_k(t) cos(theta * t) dt   (even k nonzero)
//   S_k(theta) = int_{-1}^1 T_k(t) sin(theta * t) dt   (odd k nonzero)
// with theta = omega * (b - a) / 2.
//
// Because the oscillation is resolved analytically inside the moments, cost is
// independent of `omega`: `omega = 100000` takes the same number of evaluations
// of `f` as `omega = 1`.

///|
/// Compute alternating real modified Chebyshev moments `y[0..=n]` for
/// `theta >= 0`:
/// - `y[2p]   = int_{-1}^1 T_{2p}(t)   cos(theta * t) dt`
/// - `y[2p+1] = int_{-1}^1 T_{2p+1}(t) sin(theta * t) dt`
///
/// Uses forward recurrence when `theta >= n` (where it is well-conditioned) and
/// solves the decoupled real tridiagonal system with partial pivoting when
/// `theta < n` (preventing backward/forward exponential blow-up).
fn modified_cheb_moments(n : Int, theta : Double) -> Array[Double] {
  if n < 0 {
    return []
  }
  let out : Array[Double] = Array::make(n + 1, 0.0)
  // Exact theta = 0 limit (Clenshaw-Curtis weights).
  if theta == 0.0 {
    for k = 0; k <= n; k = k + 2 {
      let kd = k.to_double()
      out[k] = 2.0 / (1.0 - kd * kd)
    }
    return out
  }
  // M_0(theta) = 2 sin(theta) / theta and S_1(theta) = (M_0 - 2 cos(theta)) / theta.
  let m0 = if theta < 1.0e-3 {
    let t2 = theta * theta
    2.0 * (1.0 - t2 / 6.0 + t2 * t2 / 120.0 - t2 * t2 * t2 / 5040.0)
  } else {
    2.0 * @math.sin(theta) / theta
  }
  out[0] = m0
  if n == 0 {
    return out
  }
  let s1 = if theta < 1.0e-2 {
    let t2 = theta * theta
    2.0 *
    theta *
    (1.0 / 3.0 - t2 / 30.0 + t2 * t2 / 840.0 - t2 * t2 * t2 / 45360.0)
  } else {
    (m0 - 2.0 * @math.cos(theta)) / theta
  }
  out[1] = s1
  if n == 1 {
    return out
  }
  let cos_t = @math.cos(theta)
  let sin_t = @math.sin(theta)
  // Forward recurrence is stable when theta >= n (well before turning point).
  if theta >= n.to_double() {
    for j = 2; j <= n; j = j + 1 {
      let jd = j.to_double()
      let rhs = if j % 2 == 0 {
        -4.0 * cos_t / (jd * jd - 1.0)
      } else {
        -4.0 * sin_t / (jd * jd - 1.0)
      }
      if j % 2 == 0 {
        // -theta/(j+1) * y[j+1] + 2*y[j] + theta/(j-1) * y[j-1] = rhs
        // Shift index down by 1: solve for y[j] from y[j-1] and y[j-2].
        let jm1 = jd - 1.0
        let rhs_prev = -4.0 * sin_t / (jm1 * jm1 - 1.0)
        // Only valid for j >= 3; compute j=2 explicitly below.
        if j == 2 {
          // Exact identity: theta * (M_2 - M_0) = -4 * S_1.
          out[2] = m0 - 4.0 * s1 / theta
        } else {
          out[j] = jd /
            theta *
            (rhs_prev - 2.0 * out[j - 1] + theta / (jd - 2.0) * out[j - 2])
        }
      } else {
        let jm1 = jd - 1.0
        let rhs_prev = -4.0 * cos_t / (jm1 * jm1 - 1.0)
        out[j] = -jd /
          theta *
          (rhs_prev - 2.0 * out[j - 1] - theta / (jd - 2.0) * out[j - 2])
      }
      let _ = rhs
    }
    return out
  }
  // Tridiagonal boundary-value solve for j = 2..M with y[1] = s1 and y[M+1] = 0.
  let pad = if theta.to_int() + 64 > 64 { theta.to_int() + 64 } else { 64 }
  let m_end = n + pad
  let dim = m_end - 1 // unknowns are j = 2, 3, ..., m_end -> index idx = j - 2
  let sub : Array[Double] = Array::make(dim, 0.0)
  let diag : Array[Double] = Array::make(dim, 2.0)
  let sup : Array[Double] = Array::make(dim, 0.0)
  let sup2 : Array[Double] = Array::make(dim, 0.0)
  let rhs : Array[Double] = Array::make(dim, 0.0)
  for idx = 0; idx < dim; idx = idx + 1 {
    let j = idx + 2
    let jd = j.to_double()
    if j % 2 == 0 {
      sub[idx] = theta / (jd - 1.0)
      sup[idx] = -theta / (jd + 1.0)
      rhs[idx] = -4.0 * cos_t / (jd * jd - 1.0)
    } else {
      sub[idx] = -theta / (jd - 1.0)
      sup[idx] = theta / (jd + 1.0)
      rhs[idx] = -4.0 * sin_t / (jd * jd - 1.0)
    }
  }
  // Eliminate known y[1] = s1 from row 0 (j = 2).
  rhs[0] = rhs[0] - sub[0] * s1
  sub[0] = 0.0
  // Tridiagonal LU with partial pivoting (at most one extra fill band `sup2`).
  for i = 0; i < dim - 1; i = i + 1 {
    if Double::abs(sub[i + 1]) > Double::abs(diag[i]) {
      // Swap rows i and i + 1.
      let td = diag[i]
      diag[i] = sub[i + 1]
      sub[i + 1] = td
      let ts = sup[i]
      sup[i] = diag[i + 1]
      diag[i + 1] = ts
      let t2 = sup2[i]
      sup2[i] = sup[i + 1]
      sup[i + 1] = t2
      let tr = rhs[i]
      rhs[i] = rhs[i + 1]
      rhs[i + 1] = tr
    }
    let piv = diag[i]
    if piv == 0.0 {
      continue
    }
    let factor = sub[i + 1] / piv
    diag[i + 1] = diag[i + 1] - factor * sup[i]
    sup[i + 1] = sup[i + 1] - factor * sup2[i]
    rhs[i + 1] = rhs[i + 1] - factor * rhs[i]
  }
  let sol : Array[Double] = Array::make(dim, 0.0)
  for i = dim - 1; i >= 0; i = i - 1 {
    let mut acc = rhs[i]
    if i + 1 < dim {
      acc = acc - sup[i] * sol[i + 1]
    }
    if i + 2 < dim {
      acc = acc - sup2[i] * sol[i + 2]
    }
    sol[i] = if diag[i] == 0.0 { 0.0 } else { acc / diag[i] }
  }
  for j = 2; j <= n; j = j + 1 {
    out[j] = sol[j - 2]
  }
  out
}

///|
/// Shared adaptive Filon-Clenshaw-Curtis driver returning both cosine and sine
/// integrals `(int f(x) cos(omega x) dx, int f(x) sin(omega x) dx)`.
pub fn quad_osc_pair(
  f : (Double) -> Double,
  omega : Double,
  domain : @types.Domain,
  abs_tol? : Double = 1.0e-12,
  rel_tol? : Double = 1.0e-12,
  max_degree? : Int = 256,
) -> (QuadResult, QuadResult) raise @types.ApproxError {
  @types.check_quad_tols(abs_tol, rel_tol)
  if !@types.is_finite(omega) {
    raise @types.ApproxError::NonFiniteValue(
      "quad_osc_pair: omega must be finite",
    )
  }
  if max_degree < 8 || max_degree > 2048 {
    raise @types.ApproxError::InvalidDegree(max_degree)
  }
  let mid = domain.midpoint()
  let half = 0.5 * domain.length()
  let theta_raw = omega * half
  let neg = theta_raw < 0.0
  let theta = Double::abs(theta_raw)
  let cos_wm = @math.cos(omega * mid)
  let sin_wm = @math.sin(omega * mid)
  let mut m = if 16 < max_degree { 16 } else { max_degree }
  let mut prev_cos = 0.0
  let mut prev_sin = 0.0
  let mut has_prev = false
  let mut total_evals = 0
  let mut level = 0
  while true {
    level = level + 1
    let n = m + 1
    let xs = @cheb.cheb_points_on(n, domain)
    let vals : Array[Double] = Array::make(n, 0.0)
    for i = 0; i < n; i = i + 1 {
      let y = f(xs[i])
      if !@types.is_finite(y) {
        raise @types.ApproxError::NonFiniteValue(
          "quad_osc_pair: integrand is non-finite at x=" + xs[i].to_string(),
        )
      }
      vals[i] = y
    }
    total_evals = total_evals + n
    let c = @cheb.vals_to_coeffs(vals)
    let moments = modified_cheb_moments(m, theta)
    let mut ic = 0.0
    let mut isin = 0.0
    for k = 0; k <= m; k = k + 1 {
      if k % 2 == 0 {
        ic = ic + c[k] * moments[k]
      } else {
        isin = isin + c[k] * moments[k]
      }
    }
    if neg {
      isin = -isin
    }
    let val_cos = half * (cos_wm * ic - sin_wm * isin)
    let val_sin = half * (sin_wm * ic + cos_wm * isin)
    let norm = @types.max_abs(c)
    let tail_start = if c.length() > 4 {
      c.length() - 3
    } else {
      c.length() - 1
    }
    let mut tail = 0.0
    for k = tail_start; k < c.length(); k = k + 1 {
      let a = Double::abs(c[k])
      if a > tail {
        tail = a
      }
    }
    let env_scale = if norm > 1.0 { norm } else { 1.0 }
    if has_prev {
      let err_c = Double::abs(val_cos - prev_cos)
      let err_s = Double::abs(val_sin - prev_sin)
      let tc = if abs_tol > rel_tol * Double::abs(val_cos) {
        abs_tol
      } else {
        rel_tol * Double::abs(val_cos)
      }
      let ts = if abs_tol > rel_tol * Double::abs(val_sin) {
        abs_tol
      } else {
        rel_tol * Double::abs(val_sin)
      }
      let tail_ok = tail <= 1.0e-12 * env_scale
      if (err_c <= tc && err_s <= ts) ||
        (tail_ok && m >= 16 && err_c <= 10.0 * tc && err_s <= 10.0 * ts) {
        let rc : QuadResult = {
          value: val_cos,
          error_estimate: err_c,
          evaluations: total_evals,
          subdivisions: level,
          converged: err_c <= tc,
        }
        let rs : QuadResult = {
          value: val_sin,
          error_estimate: err_s,
          evaluations: total_evals,
          subdivisions: level,
          converged: err_s <= ts,
        }
        return (rc, rs)
      }
    }
    if m >= max_degree {
      let err_c = if has_prev {
        Double::abs(val_cos - prev_cos)
      } else {
        half * tail
      }
      let err_s = if has_prev {
        Double::abs(val_sin - prev_sin)
      } else {
        half * tail
      }
      let tc = if abs_tol > rel_tol * Double::abs(val_cos) {
        abs_tol
      } else {
        rel_tol * Double::abs(val_cos)
      }
      let ts = if abs_tol > rel_tol * Double::abs(val_sin) {
        abs_tol
      } else {
        rel_tol * Double::abs(val_sin)
      }
      return (
        {
          value: val_cos,
          error_estimate: err_c,
          evaluations: total_evals,
          subdivisions: level,
          converged: err_c <= tc,
        },
        {
          value: val_sin,
          error_estimate: err_s,
          evaluations: total_evals,
          subdivisions: level,
          converged: err_s <= ts,
        },
      )
    }
    prev_cos = val_cos
    prev_sin = val_sin
    has_prev = true
    let next_m = m * 2
    m = if next_m > max_degree { max_degree } else { next_m }
  }
  abort("unreachable")
}

///|
/// Oscillatory cosine integral `int_a^b f(x) cos(omega * x) dx` via adaptive
/// Filon-Clenshaw-Curtis quadrature.
pub fn quad_osc_cos(
  f : (Double) -> Double,
  omega : Double,
  domain : @types.Domain,
  abs_tol? : Double = 1.0e-12,
  rel_tol? : Double = 1.0e-12,
  max_degree? : Int = 256,
) -> QuadResult raise @types.ApproxError {
  let (rc, _) = quad_osc_pair(f, omega, domain, abs_tol~, rel_tol~, max_degree~)
  rc
}

///|
/// Oscillatory sine integral `int_a^b f(x) sin(omega * x) dx` via adaptive
/// Filon-Clenshaw-Curtis quadrature.
pub fn quad_osc_sin(
  f : (Double) -> Double,
  omega : Double,
  domain : @types.Domain,
  abs_tol? : Double = 1.0e-12,
  rel_tol? : Double = 1.0e-12,
  max_degree? : Int = 256,
) -> QuadResult raise @types.ApproxError {
  let (_, rs) = quad_osc_pair(f, omega, domain, abs_tol~, rel_tol~, max_degree~)
  rs
}
