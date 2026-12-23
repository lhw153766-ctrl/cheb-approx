// Global rootfinding for `Chebfun` via the Chebyshev colleague matrix,
// EISPACK `hqr` real upper-Hessenberg double-shift QR, and Boyd subdivision.

///|
/// Build the `d x d` upper-Hessenberg Chebyshev colleague matrix (row-major)
/// for `sum_{k=0}^{d} c[k] T_k(t)` with `c[d] != 0`.
fn colleague_matrix(c : Array[Double], d : Int) -> Array[Double] {
  let h : Array[Double] = Array::make(d * d, 0.0)
  // Superdiagonal: 0.5
  for k = 0; k < d - 1; k = k + 1 {
    h[k * d + (k + 1)] = 0.5
  }
  // Subdiagonal: H[1, 0] = 1.0, H[k+1, k] = 0.5 for k >= 1.
  if d >= 2 {
    h[d] = 1.0
    for k = 1; k < d - 1; k = k + 1 {
      h[(k + 1) * d + k] = 0.5
    }
  }
  // Last column correction from leading coefficient c[d].
  let inv = 1.0 / (2.0 * c[d])
  for j = 0; j < d; j = j + 1 {
    h[j * d + (d - 1)] = h[j * d + (d - 1)] - c[j] * inv
  }
  h
}

///|
/// Compute the eigenvalues of a real upper-Hessenberg `n x n` matrix `h_in`
/// using the EISPACK `hqr` Francis implicit double-shift QR algorithm.
///
/// Returns only the real eigenvalues (ignoring complex-conjugate pairs with
/// non-negligible imaginary part).
pub fn hessenberg_real_eigenvalues(
  h_in : Array[Double],
  n_in : Int,
) -> Array[Double] raise @types.ApproxError {
  if n_in == 0 {
    return []
  }
  let h = h_in.copy()
  let stride = n_in
  let real_evals : Array[Double] = []
  // Matrix 1-norm for deflation scaling.
  let mut norm = 0.0
  for i = 0; i < n_in; i = i + 1 {
    let start_j = if i > 0 { i - 1 } else { 0 }
    for j = start_j; j < n_in; j = j + 1 {
      norm = norm + Double::abs(h[i * stride + j])
    }
  }
  let eps = 2.220446049250313e-16
  let mut n = n_in - 1
  let mut t = 0.0
  let mut total_its = 0
  let max_total_its = 60 * n_in + 60
  while n >= 0 {
    let mut its = 0
    while true {
      // Search for a single small subdiagonal element.
      let mut l = n
      while l > 0 {
        let mut s = Double::abs(h[(l - 1) * stride + (l - 1)]) +
          Double::abs(h[l * stride + l])
        if s == 0.0 {
          s = norm
        }
        if Double::abs(h[l * stride + (l - 1)]) <= eps * s {
          h[l * stride + (l - 1)] = 0.0
          break
        }
        l = l - 1
      }
      let x = h[n * stride + n]
      if l == n {
        // One real eigenvalue converged.
        real_evals.push(x + t)
        n = n - 1
        break
      }
      let y = h[(n - 1) * stride + (n - 1)]
      let mut w = h[n * stride + (n - 1)] * h[(n - 1) * stride + n]
      if l == n - 1 {
        // Two eigenvalues from 2x2 diagonal block.
        let p = 0.5 * (y - x)
        let q = p * p + w
        let z = Double::sqrt(Double::abs(q))
        if q >= 0.0 {
          let z_signed = if p >= 0.0 { p + z } else { p - z }
          let r1 = x + z_signed + t
          let r2 = if z_signed != 0.0 { x - w / z_signed + t } else { r1 }
          real_evals.push(r1)
          real_evals.push(r2)
        } else if z <= 1.0e-7 * (Double::abs(x + p + t) + 1.0) {
          // Treat near-zero imaginary part (e.g. double real root perturbed by
          // roundoff) as a candidate real root; Newton refinement filters it.
          real_evals.push(x + p + t)
        }
        n = n - 2
        break
      }
      if total_its >= max_total_its {
        raise @types.ApproxError::NotConverged(
          "hessenberg_real_eigenvalues: QR iteration limit exceeded",
        )
      }
      let mut shift_x = x
      let mut shift_y = y
      if its == 10 || its == 20 {
        // Ad-hoc exceptional shift to escape periodic cycling.
        t = t + shift_x
        for i = 0; i <= n; i = i + 1 {
          h[i * stride + i] = h[i * stride + i] - shift_x
        }
        let s = Double::abs(h[n * stride + (n - 1)]) +
          Double::abs(h[(n - 1) * stride + (n - 2)])
        shift_x = 0.75 * s
        shift_y = shift_x
        w = -0.4375 * s * s
      }
      its = its + 1
      total_its = total_its + 1
      // Look for two consecutive small subdiagonal elements.
      let mut m = n - 2
      let mut p = 0.0
      let mut q = 0.0
      let mut r = 0.0
      while m >= l {
        let z = h[m * stride + m]
        r = shift_x - z
        let s = shift_y - z
        p = (r * s - w) / h[(m + 1) * stride + m] + h[m * stride + (m + 1)]
        q = h[(m + 1) * stride + (m + 1)] - z - r - s
        r = h[(m + 2) * stride + (m + 1)]
        let sc = Double::abs(p) + Double::abs(q) + Double::abs(r)
        if sc > 0.0 {
          p = p / sc
          q = q / sc
          r = r / sc
        }
        if m == l {
          break
        }
        let lhs = Double::abs(h[m * stride + (m - 1)]) *
          (Double::abs(q) + Double::abs(r))
        let rhs = eps *
          Double::abs(p) *
          (
            Double::abs(h[(m - 1) * stride + (m - 1)]) +
            Double::abs(z) +
            Double::abs(h[(m + 1) * stride + (m + 1)])
          )
        if lhs <= rhs {
          break
        }
        m = m - 1
      }
      for i = m + 2; i <= n; i = i + 1 {
        h[i * stride + (i - 2)] = 0.0
        if i != m + 2 {
          h[i * stride + (i - 3)] = 0.0
        }
      }
      // Double QR step on rows l..n and columns m..n.
      for k = m; k < n; k = k + 1 {
        let not_last = k != n - 1
        if k != m {
          p = h[k * stride + (k - 1)]
          q = h[(k + 1) * stride + (k - 1)]
          r = if not_last { h[(k + 2) * stride + (k - 1)] } else { 0.0 }
          let x_mag = Double::abs(p) + Double::abs(q) + Double::abs(r)
          if x_mag == 0.0 {
            continue
          }
          p = p / x_mag
          q = q / x_mag
          r = r / x_mag
          let s_raw = Double::sqrt(p * p + q * q + r * r)
          let s = if p < 0.0 { -s_raw } else { s_raw }
          h[k * stride + (k - 1)] = -s * x_mag
          p = p + s
          let p_inv = 1.0 / p
          let x_div = p / s
          let y_div = q / s
          let z_div = r / s
          q = q * p_inv
          r = r * p_inv
          // Row modification.
          for j = k; j <= n; j = j + 1 {
            let mut sum = h[k * stride + j] + q * h[(k + 1) * stride + j]
            if not_last {
              sum = sum + r * h[(k + 2) * stride + j]
              h[(k + 2) * stride + j] = h[(k + 2) * stride + j] - sum * z_div
            }
            h[(k + 1) * stride + j] = h[(k + 1) * stride + j] - sum * y_div
            h[k * stride + j] = h[k * stride + j] - sum * x_div
          }
          // Column modification.
          let end_i = if k + 3 < n { k + 3 } else { n }
          for i = l; i <= end_i; i = i + 1 {
            let mut sum = x_div * h[i * stride + k] +
              y_div * h[i * stride + (k + 1)]
            if not_last {
              sum = sum + z_div * h[i * stride + (k + 2)]
              h[i * stride + (k + 2)] = h[i * stride + (k + 2)] - sum * r
            }
            h[i * stride + (k + 1)] = h[i * stride + (k + 1)] - sum * q
            h[i * stride + k] = h[i * stride + k] - sum
          }
        } else {
          let x_mag = Double::abs(p) + Double::abs(q) + Double::abs(r)
          if x_mag == 0.0 {
            continue
          }
          let s_raw = Double::sqrt(p * p + q * q + r * r)
          let s = if p < 0.0 { -s_raw } else { s_raw }
          p = p + s
          let p_inv = 1.0 / p
          let x_div = p / s
          let y_div = q / s
          let z_div = r / s
          q = q * p_inv
          r = r * p_inv
          // Row modification.
          for j = k; j <= n; j = j + 1 {
            let mut sum = h[k * stride + j] + q * h[(k + 1) * stride + j]
            if not_last {
              sum = sum + r * h[(k + 2) * stride + j]
              h[(k + 2) * stride + j] = h[(k + 2) * stride + j] - sum * z_div
            }
            h[(k + 1) * stride + j] = h[(k + 1) * stride + j] - sum * y_div
            h[k * stride + j] = h[k * stride + j] - sum * x_div
          }
          // Column modification.
          let end_i = if k + 3 < n { k + 3 } else { n }
          for i = l; i <= end_i; i = i + 1 {
            let mut sum = x_div * h[i * stride + k] +
              y_div * h[i * stride + (k + 1)]
            if not_last {
              sum = sum + z_div * h[i * stride + (k + 2)]
              h[i * stride + (k + 2)] = h[i * stride + (k + 2)] - sum * r
            }
            h[i * stride + (k + 1)] = h[i * stride + (k + 1)] - sum * q
            h[i * stride + k] = h[i * stride + k] - sum
          }
        }
      }
    }
  }
  real_evals
}

///|
/// Refine a candidate root on `cf` with safeguarded Newton steps.
///
/// Multiple roots converge only linearly under Newton's method (error factor
/// `(m - 1) / m` for multiplicity `m`), so allow enough iterations for high
/// multiplicity roots while stopping early once the step underflows relative
/// to `x` (or `f(x)` is exactly zero).
fn refine_root(
  cf : @cheb.Chebfun,
  df : @cheb.Chebfun,
  x0 : Double,
  domain : @types.Domain,
) -> Double {
  let mut x = if x0 < domain.a {
    domain.a
  } else if x0 > domain.b {
    domain.b
  } else {
    x0
  }
  for _step = 0; _step < 96; _step = _step + 1 {
    let fx = cf.eval(x)
    if fx == 0.0 {
      break
    }
    let dfx = df.eval(x)
    if dfx == 0.0 {
      break
    }
    let delta = fx / dfx
    if !@types.is_finite(delta) {
      break
    }
    let next = x - delta
    if !@types.is_finite(next) ||
      next < domain.a - 1.0e-12 * domain.length() ||
      next > domain.b + 1.0e-12 * domain.length() {
      break
    }
    let x_next = if next < domain.a {
      domain.a
    } else if next > domain.b {
      domain.b
    } else {
      next
    }
    if x_next == x {
      break
    }
    x = x_next
    if Double::abs(delta) <= 1.0e-15 * (1.0 + Double::abs(x)) {
      break
    }
  }
  x
}

///|
/// Internal recursive Boyd subdivision + colleague-matrix rootfinder.
fn find_roots_rec(
  cf : @cheb.Chebfun,
  df : @cheb.Chebfun,
  root_tol : Double,
  scale : Double,
  depth : Int,
) -> Array[Double] raise @types.ApproxError {
  let dom = cf.domain()
  // Trim tiny tail noise before forming the colleague matrix; dividing by a
  // ~1e-12 leading coefficient inflates the last column by 1e+11 and degrades
  // Francis QR accuracy. Original full-precision `cf` is used in Newton polish.
  let trim_tol = if depth >= 1 { 1.0e-9 * scale } else { 1.0e-10 * scale }
  let coeffs = @cheb.trim_coeffs(cf.coeffs(), trim_tol)
  let d = coeffs.length() - 1
  if d <= 0 {
    return []
  }
  if d == 1 {
    if coeffs[1] == 0.0 {
      return []
    }
    let t = -coeffs[0] / coeffs[1]
    if t >= -1.0 - 1.0e-6 && t <= 1.0 + 1.0e-6 {
      let x = dom.from_unit(t)
      let xr = refine_root(cf, df, x, dom)
      if Double::abs(cf.eval(xr)) <= root_tol {
        return [xr]
      }
    }
    return []
  }
  let lead_ratio = Double::abs(coeffs[d]) / scale
  if (d > 24 || (d > 12 && lead_ratio < 1.0e-7 && depth < 3)) && depth < 14 {
    let mid = dom.midpoint()
    let (left_dom, right_dom) = dom.split(mid)
    let left_cf = @cheb.Chebfun::new(
      x => cf.eval(x),
      domain=left_dom,
      tol=1.0e-13,
      max_degree=256,
    )
    let right_cf = @cheb.Chebfun::new(
      x => cf.eval(x),
      domain=right_dom,
      tol=1.0e-13,
      max_degree=256,
    )
    let out = find_roots_rec(left_cf, df, root_tol, scale, depth + 1)
    let right_roots = find_roots_rec(right_cf, df, root_tol, scale, depth + 1)
    for r in right_roots {
      out.push(r)
    }
    return out
  }
  let h = colleague_matrix(coeffs, d)
  let eigs = hessenberg_real_eigenvalues(h, d)
  let out : Array[Double] = []
  for t in eigs {
    if t >= -1.0 - 1.0e-4 && t <= 1.0 + 1.0e-4 {
      let x = dom.from_unit(t)
      let xr = refine_root(cf, df, x, dom)
      if Double::abs(cf.eval(xr)) <= root_tol {
        out.push(xr)
      }
    }
  }
  out
}

///|
/// Find all real roots of `cf` inside `cf.domain()` in ascending order.
///
/// Uses the Chebyshev colleague matrix + Francis double-shift QR (`hqr`) for
/// degrees `<= 48`, and Boyd recursive bisection for higher degrees. Candidate
/// roots are refined with safeguarded Newton iterations on `cf`.
pub fn find_roots(
  cf : @cheb.Chebfun,
  tol? : Double = 1.0e-11,
) -> Array[Double] raise @types.ApproxError {
  @types.check_tol(tol, "find_roots")
  let dom = cf.domain()
  let norm = @types.max_abs(cf.coeffs())
  if norm == 0.0 {
    return []
  }
  let df = cf.diff()
  let scale = if norm > 1.0 { norm } else { 1.0 }
  let root_tol = tol * scale
  let raw = find_roots_rec(cf, df, root_tol, norm, 0)
  // Include exact endpoint roots explicitly (small perturbations can push a
  // boundary eigenvalue just outside [-1, 1] before Newton refinement).
  if Double::abs(cf.eval(dom.a)) <= root_tol {
    raw.push(dom.a)
  }
  if Double::abs(cf.eval(dom.b)) <= root_tol {
    raw.push(dom.b)
  }
  // Also refine against the original global `cf` in case subdivision ran.
  let refined : Array[Double] = []
  for r in raw {
    let xr = refine_root(cf, df, r, dom)
    if dom.contains(xr, tol=1.0e-12 * dom.length()) &&
      Double::abs(cf.eval(xr)) <= root_tol {
      refined.push(xr)
    }
  }
  refined.sort()
  if refined.length() <= 1 {
    return refined
  }
  // Deduplicate nearby roots (keeping the one with smallest |cf(r)|).
  let dedup_tol = 1.0e-8 * dom.length()
  let out : Array[Double] = [refined[0]]
  for i = 1; i < refined.length(); i = i + 1 {
    let cur = refined[i]
    let last_idx = out.length() - 1
    if cur - out[last_idx] <= dedup_tol {
      if Double::abs(cf.eval(cur)) < Double::abs(cf.eval(out[last_idx])) {
        out[last_idx] = cur
      }
    } else {
      out.push(cur)
    }
  }
  out
}
