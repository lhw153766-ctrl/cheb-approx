// Extended AAA utilities:
// - Analytic pole & residue extraction (`real_poles_and_residues`)
// - Real zero detection (`real_zeros`)
// - Standalone Froissart-doublet cleanup (`cleanup`)
// - AAA-Lawson minimax IRLS rational approximation (Nakatsukasa & Trefethen 2020)

///|
/// Evaluate barycentric numerator, denominator, and denominator derivative
/// `(N(x), D(x), D'(x))` away from support points.
fn AaaApprox::bary_nd_deriv(
  self : AaaApprox,
  x : Double,
) -> (Double, Double, Double) {
  let mut num = 0.0
  let mut den = 0.0
  let mut dden = 0.0
  for j = 0; j < self.support_points.length(); j = j + 1 {
    let diff = x - self.support_points[j]
    let term = self.weights[j] / diff
    num = num + term * self.support_values[j]
    den = den + term
    dden = dden - term / diff
  }
  (num, den, dden)
}

///|
/// Return sorted `(pole, residue)` pairs for real poles inside `domain`.
///
/// Residues are computed analytically via `res(p) = N(p) / D'(p)` where
/// `D'(p) = -sum_j w_j / (p - z_j)^2`.
pub fn AaaApprox::real_poles_and_residues(
  self : AaaApprox,
  domain : @types.Domain,
  tol? : Double = 1.0e-12,
) -> Array[(Double, Double)] {
  let poles = self.real_poles(domain, tol~)
  let out : Array[(Double, Double)] = []
  for p in poles {
    let (np, _, ddp) = self.bary_nd_deriv(p)
    if ddp != 0.0 && @types.is_finite(np) && @types.is_finite(ddp) {
      let res = np / ddp
      if @types.is_finite(res) {
        out.push((p, res))
      }
    }
  }
  out
}

///|
/// Detect real zeros of the barycentric rational approximant inside `domain`
/// by locating sign changes of `N(x)` between support points, bisecting, and
/// discarding Froissart doublets where `D(x)` vanishes simultaneously.
pub fn AaaApprox::real_zeros(
  self : AaaApprox,
  domain : @types.Domain,
  tol? : Double = 1.0e-12,
) -> Array[Double] {
  let m = self.support_points.length()
  if m == 0 {
    return []
  }
  let cuts : Array[Double] = [domain.a]
  for sp in self.support_points {
    if sp > domain.a && sp < domain.b {
      cuts.push(sp)
    }
  }
  cuts.push(domain.b)
  cuts.sort()
  let zeros : Array[Double] = []
  let w_scale = @types.max_abs(self.weights)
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
    let (n_prev_init, _) = self.bary_nd(x_prev)
    let mut n_prev = n_prev_init
    for i = 1; i <= sub_steps; i = i + 1 {
      let x_cur = if i == sub_steps { hi } else { lo + i.to_double() * dx }
      let (n_cur, _) = self.bary_nd(x_cur)
      if (n_prev < 0.0 && n_cur > 0.0) || (n_prev > 0.0 && n_cur < 0.0) {
        let mut a = x_prev
        let mut b = x_cur
        let mut na = n_prev
        for _it = 0; _it < 70; _it = _it + 1 {
          let mid = 0.5 * (a + b)
          if b - a <= tol * (1.0 + Double::abs(mid)) {
            a = mid
            b = mid
            break
          }
          let (nm, _) = self.bary_nd(mid)
          if nm == 0.0 {
            a = mid
            b = mid
            break
          }
          if (na < 0.0 && nm < 0.0) || (na > 0.0 && nm > 0.0) {
            a = mid
            na = nm
          } else {
            b = mid
          }
        }
        let z0 = 0.5 * (a + b)
        let (_, dz) = self.bary_nd(z0)
        let rz = self.eval(z0)
        let r_tol = 1.0e-6 * (if f_scale > 1.0 { f_scale } else { 1.0 })
        // Reject Froissart doublets where denominator vanishes simultaneously
        // or the true rational value fails to approach zero.
        if Double::abs(dz) >
          1.0e-7 * (if w_scale > 1.0 { w_scale } else { 1.0 }) &&
          Double::abs(rz) <= r_tol {
          if zeros.length() == 0 ||
            z0 - zeros[zeros.length() - 1] > 1.0e-7 * domain.length() {
            zeros.push(z0)
          }
        }
      }
      x_prev = x_cur
      n_prev = n_cur
    }
  }
  // Check exact support points where f(z_j) == 0.
  let z_tol = 1.0e-12 * (if f_scale > 1.0 { f_scale } else { 1.0 })
  for j = 0; j < m; j = j + 1 {
    let sj = self.support_points[j]
    if sj >= domain.a &&
      sj <= domain.b &&
      Double::abs(self.support_values[j]) <= z_tol {
      let mut dup = false
      for existing in zeros {
        if Double::abs(existing - sj) <= 1.0e-7 * domain.length() {
          dup = true
          break
        }
      }
      if !dup {
        zeros.push(sj)
      }
    }
  }
  zeros.sort()
  zeros
}

///|
/// Recompute barycentric weights via Loewner SVD for a fixed support set.
fn solve_fixed_support_weights(
  z : Array[Double],
  fz : Array[Double],
  sup_z : Array[Double],
  sup_f : Array[Double],
) -> (Array[Double], Double) {
  let n = z.length()
  let m = sup_z.length()
  if m <= 1 {
    let mut err = 0.0
    for i = 0; i < n; i = i + 1 {
      let e = Double::abs(fz[i] - sup_f[0])
      if e > err {
        err = e
      }
    }
    return ([1.0], err)
  }
  let rem : Array[Int] = []
  for i = 0; i < n; i = i + 1 {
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
  if rem.length() == 0 {
    return (Array::make(m, 1.0 / Double::sqrt(m.to_double())), 0.0)
  }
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
  let w = smallest_right_singular_vector(cols)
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
    let e = Double::abs(fz[idx] - rv)
    if e > err {
      err = e
    }
  }
  (w, err)
}

///|
/// Remove spurious Froissart-doublet support points whose poles on `[min(z), max(z)]`
/// carry negligible residue (`|res| <= cleanup_tol * max|f|`), refitting the
/// Loewner weights after each deletion (Nakatsukasa, Sete & Trefethen 2018).
pub fn AaaApprox::cleanup(
  self : AaaApprox,
  z : Array[Double],
  fz : Array[Double],
  cleanup_tol? : Double = 1.0e-11,
) -> AaaApprox raise @types.ApproxError {
  let n = z.length()
  if n == 0 || fz.length() != n {
    raise @types.ApproxError::InvalidDegree(n)
  }
  let mut zmin = z[0]
  let mut zmax = z[0]
  for x in z {
    if x < zmin {
      zmin = x
    }
    if x > zmax {
      zmax = x
    }
  }
  if zmax <= zmin {
    return self
  }
  let dom = @types.Domain::new(zmin, zmax)
  let f_scale_raw = @types.max_abs(fz)
  let f_scale = if f_scale_raw > 1.0 { f_scale_raw } else { 1.0 }
  let mut cur = self
  let mut sup_z = self.support_points.copy()
  let mut sup_f = self.support_values.copy()
  for _pass = 0; _pass < self.support_points.length(); _pass = _pass + 1 {
    if sup_z.length() <= 2 {
      break
    }
    // Find any real pole inside dom whose residue is negligible (Froissart doublet).
    let cuts : Array[Double] = [dom.a]
    for sp in sup_z {
      if sp > dom.a && sp < dom.b {
        cuts.push(sp)
      }
    }
    cuts.push(dom.b)
    cuts.sort()
    let guard_eps = 1.0e-11 * dom.length()
    let mut drop_pole : Double? = None
    for seg = 0; seg < cuts.length() - 1; seg = seg + 1 {
      let lo_raw = cuts[seg]
      let hi_raw = cuts[seg + 1]
      if hi_raw - lo_raw <= 4.0 * guard_eps {
        continue
      }
      let lo = if seg == 0 { lo_raw } else { lo_raw + guard_eps }
      let hi = if seg == cuts.length() - 2 {
        hi_raw
      } else {
        hi_raw - guard_eps
      }
      let steps = 64
      let dx = (hi - lo) / steps.to_double()
      let mut xp = lo
      let (_, dp0) = cur.bary_nd(xp)
      let mut dp = dp0
      for i = 1; i <= steps; i = i + 1 {
        let xc = if i == steps { hi } else { lo + i.to_double() * dx }
        let (_, dc) = cur.bary_nd(xc)
        if (dp < 0.0 && dc > 0.0) || (dp > 0.0 && dc < 0.0) {
          let mut a = xp
          let mut b = xc
          let mut da = dp
          for _it = 0; _it < 60; _it = _it + 1 {
            let mid = 0.5 * (a + b)
            if b - a <= 1.0e-12 * (1.0 + Double::abs(mid)) {
              a = mid
              b = mid
              break
            }
            let (_, dm) = cur.bary_nd(mid)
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
          let (np, _, ddp) = cur.bary_nd_deriv(p)
          if ddp != 0.0 && Double::abs(np / ddp) <= cleanup_tol * f_scale {
            drop_pole = Some(p)
            break
          }
        }
        xp = xc
        dp = dc
      }
      if drop_pole is Some(_) {
        break
      }
    }
    match drop_pole {
      None => break
      Some(p) => {
        // Delete support point closest to the spurious pole.
        let mut drop_idx = 0
        let mut best_d = Double::abs(sup_z[0] - p)
        for j = 1; j < sup_z.length(); j = j + 1 {
          let d = Double::abs(sup_z[j] - p)
          if d < best_d {
            best_d = d
            drop_idx = j
          }
        }
        let next_z : Array[Double] = []
        let next_f : Array[Double] = []
        for j = 0; j < sup_z.length(); j = j + 1 {
          if j != drop_idx {
            next_z.push(sup_z[j])
            next_f.push(sup_f[j])
          }
        }
        let (next_w, next_err) = solve_fixed_support_weights(
          z, fz, next_z, next_f,
        )
        let err_budget = if cleanup_tol * f_scale > 100.0 * cur.max_error {
          cleanup_tol * f_scale
        } else {
          100.0 * cur.max_error
        }
        if next_err > err_budget {
          break
        }
        sup_z = next_z
        sup_f = next_f
        cur = {
          support_points: sup_z,
          support_values: sup_f,
          weights: next_w,
          max_error: next_err,
        }
      }
    }
  }
  cur
}

///|
/// AAA-Lawson minimax IRLS rational approximation (Nakatsukasa & Trefethen 2020).
///
/// Initializes with standard `aaa(z, fz, tol~, max_terms~)`, then relaxes the
/// exact interpolation constraint at support points and performs iteratively
/// reweighted least-squares (Lawson) updates over the barycentric linearization
/// `[diag(sqrt(w)) C, -diag(sqrt(w)) F C]` to drive the error curve toward
/// minimax equioscillation. Returns the best iterate observed across steps.
pub fn aaa_lawson(
  z : Array[Double],
  fz : Array[Double],
  tol? : Double = 1.0e-12,
  max_terms? : Int = 60,
  lawson_steps? : Int = 20,
) -> AaaApprox raise @types.ApproxError {
  let init = aaa(z, fz, tol~, max_terms~)
  let m = init.support_points.length()
  let n = z.length()
  if m <= 1 || lawson_steps <= 0 || n <= 2 * m {
    return init
  }
  let sup_z = init.support_points.copy()
  // Collect sample indices excluding exact support points.
  let rem : Array[Int] = []
  let sup_idx : Array[Int] = Array::make(m, -1)
  for i = 0; i < n; i = i + 1 {
    let mut hit = -1
    for k = 0; k < m; k = k + 1 {
      if z[i] == sup_z[k] {
        hit = k
        break
      }
    }
    if hit >= 0 {
      sup_idx[hit] = i
    } else {
      rem.push(i)
    }
  }
  if rem.length() == 0 {
    return init
  }
  // Initialize uniform Lawson weights across all n sample points.
  let lw : Array[Double] = Array::make(n, 1.0 / n.to_double())
  let mut best = init
  // Pre-build Cauchy matrix on non-support rows: C[r, k] = 1 / (z[rem[r]] - sup_z[k]).
  let rows_rem = rem.length()
  let total_rows = rows_rem + m
  let cauchy : Array[Array[Double]] = Array::makei(m, k => {
    Array::makei(rows_rem, r => 1.0 / (z[rem[r]] - sup_z[k]))
  })
  // Large weight enforcing soft interpolation consistency at support rows.
  let mut f_scale = @types.max_abs(fz)
  if f_scale < 1.0 {
    f_scale = 1.0
  }
  // Update initial residuals using init approximation.
  let cur_res : Array[Double] = Array::make(n, 0.0)
  for i = 0; i < n; i = i + 1 {
    cur_res[i] = Double::abs(fz[i] - init.eval(z[i]))
  }
  for _step = 0; _step < lawson_steps; _step = _step + 1 {
    // Lawson weight update: w_i <- w_i * |f_i - r(z_i)|, normalized to sum = 1.
    let mut w_sum = 0.0
    for i = 0; i < n; i = i + 1 {
      let nw = lw[i] * cur_res[i]
      lw[i] = nw
      w_sum = w_sum + nw
    }
    if w_sum == 0.0 || !@types.is_finite(w_sum) {
      break
    }
    for i = 0; i < n; i = i + 1 {
      lw[i] = lw[i] / w_sum
    }
    // Build 2m columns for unknowns [N_0..N_{m-1}, D_0..D_{m-1}]:
    //   sum_k N_k / (z_i - z_k) - f_i sum_k D_k / (z_i - z_k) ≈ 0.
    // Wait: at support point z_k, lim (z -> z_k) (z - z_k)(N - f D) = N_k - f_k D_k.
    let cols : Array[Array[Double]] = Array::makei(2 * m, _ => {
      Array::make(total_rows, 0.0)
    })
    for r = 0; r < rows_rem; r = r + 1 {
      let idx = rem[r]
      let sw = Double::sqrt(lw[idx])
      let fi = fz[idx]
      for k = 0; k < m; k = k + 1 {
        let cval = sw * cauchy[k][r]
        cols[k][r] = cval
        cols[m + k][r] = -cval * fi
      }
    }
    // Support rows enforce sqrt(w_k) * (N_k - f(z_k) * D_k) ≈ 0 scaled properly.
    for k = 0; k < m; k = k + 1 {
      let sidx = sup_idx[k]
      if sidx >= 0 {
        // Scale by mean |C[:, k]| so support rows balance Cauchy rows cleanly.
        let mut cnorm = 0.0
        for r = 0; r < rows_rem; r = r + 1 {
          cnorm = cnorm + cauchy[k][r] * cauchy[k][r]
        }
        let scale = Double::sqrt(
          lw[sidx] *
          (if cnorm > 0.0 { cnorm / rows_rem.to_double() } else { 1.0 }),
        )
        cols[k][rows_rem + k] = scale
        cols[m + k][rows_rem + k] = -scale * fz[sidx]
      }
    }
    let vec = smallest_right_singular_vector(cols)
    // Recover effective support values f_k = N_k / D_k and weights w_k = D_k.
    let d_vec : Array[Double] = Array::makei(m, k => vec[m + k])
    let n_vec : Array[Double] = Array::makei(m, k => vec[k])
    let mut usable = true
    let cand_f : Array[Double] = Array::make(m, 0.0)
    for k = 0; k < m; k = k + 1 {
      if Double::abs(d_vec[k]) <= 1.0e-15 {
        usable = false
        break
      }
      let fk = n_vec[k] / d_vec[k]
      if !@types.is_finite(fk) {
        usable = false
        break
      }
      cand_f[k] = fk
    }
    if !usable {
      continue
    }
    // Measure true max error on ALL sample points (including support points).
    let mut max_e = 0.0
    for i = 0; i < n; i = i + 1 {
      let zi = z[i]
      let mut num = 0.0
      let mut den = 0.0
      let mut exact_hit = -1
      for k = 0; k < m; k = k + 1 {
        let diff = zi - sup_z[k]
        if diff == 0.0 {
          exact_hit = k
          break
        }
        let term = d_vec[k] / diff
        num = num + term * cand_f[k]
        den = den + term
      }
      let rv = if exact_hit >= 0 {
        cand_f[exact_hit]
      } else if den == 0.0 {
        fz[i]
      } else {
        num / den
      }
      let e = Double::abs(fz[i] - rv)
      cur_res[i] = e
      if e > max_e {
        max_e = e
      }
    }
    if max_e < best.max_error {
      best = {
        support_points: sup_z.copy(),
        support_values: cand_f,
        weights: d_vec,
        max_error: max_e,
      }
    }
  }
  best
}

///|
/// Analytic derivative `r'(x)` of the barycentric rational approximant.
///
/// Away from support points this evaluates
/// `(N'(x) D(x) - N(x) D'(x)) / D(x)^2` with
/// `N'(x) = -sum_j w_j f_j / (x - z_j)^2` and
/// `D'(x) = -sum_j w_j / (x - z_j)^2`. At an exact support point `z_k` the
/// removable singularity is evaluated via the barycentric limit
/// `r'(z_k) = sum_{j != k} (w_j / w_k) (f_j - f_k) / (z_k - z_j)`,
/// returning `0.0` when `w_k == 0`. Returns `0.0` for an empty approximant.
pub fn AaaApprox::eval_deriv(self : AaaApprox, x : Double) -> Double {
  let m = self.support_points.length()
  if m == 0 {
    return 0.0
  }
  // Exact support-point hit: evaluate the removable limit analytically.
  for k = 0; k < m; k = k + 1 {
    if x == self.support_points[k] {
      let wk = self.weights[k]
      if wk == 0.0 {
        return 0.0
      }
      let zk = self.support_points[k]
      let fk = self.support_values[k]
      let mut sum = 0.0
      for j = 0; j < m; j = j + 1 {
        if j == k {
          continue
        }
        let dz = zk - self.support_points[j]
        if dz == 0.0 {
          continue
        }
        sum = sum + self.weights[j] / wk * (self.support_values[j] - fk) / dz
      }
      return sum
    }
  }
  let mut num = 0.0
  let mut den = 0.0
  let mut dnum = 0.0
  let mut dden = 0.0
  for j = 0; j < m; j = j + 1 {
    let diff = x - self.support_points[j]
    let term = self.weights[j] / diff
    num = num + term * self.support_values[j]
    den = den + term
    let term2 = term / diff
    dnum = dnum - term2 * self.support_values[j]
    dden = dden - term2
  }
  (dnum * den - num * dden) / (den * den)
}
