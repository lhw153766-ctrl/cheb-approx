// AAA rational approximation (Nakatsukasa, Sete & Trefethen 2018) with
// one-sided Jacobi SVD and real pole detection.
//
// Represents a rational function in barycentric form:
//   r(x) = (sum_j w_j f_j / (x - z_j)) / (sum_j w_j / (x - z_j))
// which is free of Vandermonde ill-conditioning and can accurately approximate
// functions with sharp peaks, singularities, or nearby poles using far fewer
// terms than a global polynomial expansion.

///|
/// Rational approximant in barycentric form produced by the AAA algorithm.
pub struct AaaApprox {
  support_points : Array[Double]
  support_values : Array[Double]
  weights : Array[Double]
  max_error : Double
} derive(Debug)

///|
/// Number of barycentric support points (order = `m - 1` when non-degenerate).
pub fn AaaApprox::degree(self : AaaApprox) -> Int {
  if self.support_points.length() > 0 {
    self.support_points.length() - 1
  } else {
    0
  }
}

///|
/// Copy of the chosen support points `z_j`.
pub fn AaaApprox::support_points(self : AaaApprox) -> Array[Double] {
  self.support_points.copy()
}

///|
/// Copy of the support values `f(z_j)`.
pub fn AaaApprox::support_values(self : AaaApprox) -> Array[Double] {
  self.support_values.copy()
}

///|
/// Copy of the barycentric weights `w_j`.
pub fn AaaApprox::weights(self : AaaApprox) -> Array[Double] {
  self.weights.copy()
}

///|
/// Maximum absolute error observed on the sample set.
pub fn AaaApprox::max_error(self : AaaApprox) -> Double {
  self.max_error
}

///|
/// Evaluate the barycentric rational approximant at `x`, handling exact
/// support-point hits without division by zero.
pub fn AaaApprox::eval(self : AaaApprox, x : Double) -> Double {
  let m = self.support_points.length()
  if m == 0 {
    return 0.0
  }
  let mut num = 0.0
  let mut den = 0.0
  for j = 0; j < m; j = j + 1 {
    let diff = x - self.support_points[j]
    if diff == 0.0 {
      return self.support_values[j]
    }
    let term = self.weights[j] / diff
    num = num + term * self.support_values[j]
    den = den + term
  }
  num / den
}

///|
/// One-sided Jacobi SVD on a column-stored `rows x cols` matrix.
/// Returns the unit right singular vector corresponding to the smallest
/// singular value.
fn smallest_right_singular_vector(cols : Array[Array[Double]]) -> Array[Double] {
  let m = cols.length()
  if m == 1 {
    return [1.0]
  }
  let rows = cols[0].length()
  // V initialized to identity (stored by columns: v_cols[j][i] = V[i, j]).
  let v_cols : Array[Array[Double]] = Array::makei(m, j => {
    let col : Array[Double] = Array::make(m, 0.0)
    col[j] = 1.0
    col
  })
  let eps = 1.0e-15
  for _sweep = 0; _sweep < 80; _sweep = _sweep + 1 {
    let mut converged = true
    for p = 0; p < m; p = p + 1 {
      let cp = cols[p]
      let vp = v_cols[p]
      for q = p + 1; q < m; q = q + 1 {
        let cq = cols[q]
        let vq = v_cols[q]
        let mut alpha = 0.0
        let mut beta = 0.0
        let mut gamma = 0.0
        for r = 0; r < rows; r = r + 1 {
          alpha = alpha + cp[r] * cp[r]
          beta = beta + cq[r] * cq[r]
          gamma = gamma + cp[r] * cq[r]
        }
        if Double::abs(gamma) <= eps * Double::sqrt(alpha * beta) {
          continue
        }
        converged = false
        let zeta = (beta - alpha) / (2.0 * gamma)
        let abs_z = Double::abs(zeta)
        let t_mag = 1.0 / (abs_z + Double::sqrt(1.0 + zeta * zeta))
        let t = if zeta >= 0.0 { t_mag } else { -t_mag }
        let c = 1.0 / Double::sqrt(1.0 + t * t)
        let s = t * c
        for r = 0; r < rows; r = r + 1 {
          let pr = cp[r]
          let qr = cq[r]
          cp[r] = c * pr - s * qr
          cq[r] = s * pr + c * qr
        }
        for r = 0; r < m; r = r + 1 {
          let pr = vp[r]
          let qr = vq[r]
          vp[r] = c * pr - s * qr
          vq[r] = s * pr + c * qr
        }
      }
    }
    if converged {
      break
    }
  }
  // Pick column with minimum norm (smallest singular value).
  let mut min_j = 0
  let mut min_norm_sq = 0.0
  for r = 0; r < rows; r = r + 1 {
    min_norm_sq = min_norm_sq + cols[0][r] * cols[0][r]
  }
  for j = 1; j < m; j = j + 1 {
    let mut nsq = 0.0
    let cj = cols[j]
    for r = 0; r < rows; r = r + 1 {
      nsq = nsq + cj[r] * cj[r]
    }
    if nsq < min_norm_sq {
      min_norm_sq = nsq
      min_j = j
    }
  }
  v_cols[min_j]
}

///|
/// Build an AAA rational approximation from sample pairs `(z, fz)`.
pub fn aaa(
  z : Array[Double],
  fz : Array[Double],
  tol? : Double = 1.0e-12,
  max_terms? : Int = 60,
) -> AaaApprox raise @types.ApproxError {
  let n = z.length()
  if n < 2 || fz.length() != n {
    raise @types.ApproxError::DimensionMismatch(
      "aaa: z and fz must have equal length >= 2",
    )
  }
  @types.check_tol(tol, "aaa")
  if max_terms < 1 {
    raise @types.ApproxError::InvalidDegree(max_terms)
  }
  for i = 0; i < n; i = i + 1 {
    if !@types.is_finite(z[i]) || !@types.is_finite(fz[i]) {
      raise @types.ApproxError::NonFiniteValue(
        "aaa: sample points and values must be finite",
      )
    }
  }
  let f_scale = @types.max_abs(fz)
  if f_scale == 0.0 {
    return {
      support_points: [z[0]],
      support_values: [0.0],
      weights: [1.0],
      max_error: 0.0,
    }
  }
  let mut mean = 0.0
  for v in fz {
    mean = mean + v
  }
  mean = mean / n.to_double()
  let r_vals : Array[Double] = Array::make(n, mean)
  let used : Array[Bool] = Array::make(n, false)
  let sup_z : Array[Double] = []
  let sup_f : Array[Double] = []
  let mut best_sup_z : Array[Double] = [z[0]]
  let mut best_sup_f : Array[Double] = [fz[0]]
  let mut best_w : Array[Double] = [1.0]
  let mut best_err = f_scale
  let limit = if max_terms < n { max_terms } else { n }
  for _m = 1; _m <= limit; _m = _m + 1 {
    // 1. Greedy selection: pick unused sample point with largest residual.
    let mut pick = -1
    let mut worst = -1.0
    for i = 0; i < n; i = i + 1 {
      if !used[i] {
        let e = Double::abs(fz[i] - r_vals[i])
        if e > worst {
          worst = e
          pick = i
        }
      }
    }
    if pick < 0 {
      break
    }
    used[pick] = true
    sup_z.push(z[pick])
    sup_f.push(fz[pick])
    let m = sup_z.length()
    // Collect remaining indices whose z differs from every support point.
    let rem : Array[Int] = []
    for i = 0; i < n; i = i + 1 {
      if !used[i] {
        let mut distinct = true
        for k = 0; k < m; k = k + 1 {
          if z[i] == sup_z[k] {
            distinct = false
            break
          }
        }
        if distinct {
          rem.push(i)
        }
      }
    }
    if rem.length() == 0 {
      break
    }
    // 2. Build Loewner matrix columns A[:, k] = (f_i - f_k) / (z_i - z_k).
    let rows = rem.length()
    let cols : Array[Array[Double]] = Array::makei(m, k => {
      let col : Array[Double] = Array::make(rows, 0.0)
      let zk = sup_z[k]
      let fk = sup_f[k]
      for r = 0; r < rows; r = r + 1 {
        let idx = rem[r]
        col[r] = (fz[idx] - fk) / (z[idx] - zk)
      }
      col
    })
    // 3. Solve least-squares Loewner problem via one-sided Jacobi SVD.
    let w = smallest_right_singular_vector(cols)
    // 4. Evaluate approximant on remaining points and measure max error.
    let mut err = 0.0
    for idx in rem {
      let zi = z[idx]
      let mut num = 0.0
      let mut den = 0.0
      for k = 0; k < m; k = k + 1 {
        let term = w[k] / (zi - sup_z[k])
        num = num + term * sup_f[k]
        den = den + term
      }
      let rv = if den == 0.0 { fz[idx] } else { num / den }
      r_vals[idx] = rv
      let e = Double::abs(fz[idx] - rv)
      if e > err {
        err = e
      }
    }
    if err < best_err {
      best_err = err
      best_sup_z = sup_z.copy()
      best_sup_f = sup_f.copy()
      best_w = w.copy()
    }
    if err <= tol * f_scale {
      return {
        support_points: sup_z,
        support_values: sup_f,
        weights: w,
        max_error: err,
      }
    }
  }
  {
    support_points: best_sup_z,
    support_values: best_sup_f,
    weights: best_w,
    max_error: best_err,
  }
}

///|
/// Sample `f` uniformly across `domain` and construct its AAA rational
/// approximation.
pub fn aaa_function(
  f : (Double) -> Double,
  domain : @types.Domain,
  n_samples? : Int = 200,
  tol? : Double = 1.0e-12,
  max_terms? : Int = 60,
) -> AaaApprox raise @types.ApproxError {
  if n_samples < 4 {
    raise @types.ApproxError::InvalidDegree(n_samples)
  }
  let z : Array[Double] = Array::make(n_samples, 0.0)
  let fz : Array[Double] = Array::make(n_samples, 0.0)
  let step = domain.length() / (n_samples - 1).to_double()
  for i = 0; i < n_samples; i = i + 1 {
    let x = if i == n_samples - 1 {
      domain.b
    } else {
      domain.a + i.to_double() * step
    }
    let y = f(x)
    if !@types.is_finite(y) {
      raise @types.ApproxError::NonFiniteValue(
        "aaa_function: f produced non-finite value at x=" + x.to_string(),
      )
    }
    z[i] = x
    fz[i] = y
  }
  aaa(z, fz, tol~, max_terms~)
}

///|
/// Evaluate barycentric numerator and denominator `(N(x), D(x))` away from
/// support points.
fn AaaApprox::bary_nd(self : AaaApprox, x : Double) -> (Double, Double) {
  let mut num = 0.0
  let mut den = 0.0
  for j = 0; j < self.support_points.length(); j = j + 1 {
    let term = self.weights[j] / (x - self.support_points[j])
    num = num + term * self.support_values[j]
    den = den + term
  }
  (num, den)
}

///|
/// Detect real poles of the barycentric rational approximant inside `domain`
/// by finding sign changes of the denominator `D(x)` between support points,
/// bisecting to precision `tol`, and discarding Froissart doublets where `N(x)`
/// vanishes simultaneously.
pub fn AaaApprox::real_poles(
  self : AaaApprox,
  domain : @types.Domain,
  tol? : Double = 1.0e-12,
) -> Array[Double] {
  let m = self.support_points.length()
  if m <= 1 {
    return []
  }
  // Collect open subintervals strictly avoiding support points in `domain`.
  let cuts : Array[Double] = [domain.a]
  for sp in self.support_points {
    if sp > domain.a && sp < domain.b {
      cuts.push(sp)
    }
  }
  cuts.push(domain.b)
  cuts.sort()
  let poles : Array[Double] = []
  let f_scale = @types.max_abs(self.support_values)
  let guard_eps = 1.0e-9 * domain.length()
  for seg = 0; seg < cuts.length() - 1; seg = seg + 1 {
    let lo_raw = cuts[seg]
    let hi_raw = cuts[seg + 1]
    if hi_raw - lo_raw <= 4.0 * guard_eps {
      continue
    }
    let lo = if seg == 0 { lo_raw } else { lo_raw + guard_eps }
    let hi = if seg == cuts.length() - 2 { hi_raw } else { hi_raw - guard_eps }
    let sub_steps = 128
    let dx = (hi - lo) / sub_steps.to_double()
    let mut x_prev = lo
    let (_, d_prev_init) = self.bary_nd(x_prev)
    let mut d_prev = d_prev_init
    for i = 1; i <= sub_steps; i = i + 1 {
      let x_cur = if i == sub_steps { hi } else { lo + i.to_double() * dx }
      let (_, d_cur) = self.bary_nd(x_cur)
      if (d_prev < 0.0 && d_cur > 0.0) || (d_prev > 0.0 && d_cur < 0.0) {
        // Bisect root of D(x).
        let mut a = x_prev
        let mut b = x_cur
        let mut da = d_prev
        for _it = 0; _it < 70; _it = _it + 1 {
          let mid = 0.5 * (a + b)
          if b - a <= tol * (1.0 + Double::abs(mid)) {
            a = mid
            b = mid
            break
          }
          let (_, dm) = self.bary_nd(mid)
          if dm == 0.0 {
            a = mid
            b = mid
            break
          }
          if (da < 0.0 && dm < 0.0) || (da > 0.0 && dm > 0.0) {
            a = mid
            da = dm
          } else {
            b = mid
          }
        }
        let p = 0.5 * (a + b)
        let (np, _) = self.bary_nd(p)
        // Filter Froissart doublets where numerator vanishes together with D.
        if Double::abs(np) >
          1.0e-7 * (if f_scale > 1.0 { f_scale } else { 1.0 }) {
          if poles.length() == 0 ||
            p - poles[poles.length() - 1] > 1.0e-7 * domain.length() {
            poles.push(p)
          }
        }
      }
      x_prev = x_cur
      d_prev = d_cur
    }
  }
  poles
}
