// 1D Chebyshev spectral Sturm-Liouville / differential eigenvalue BVP solver.
//
// Solves:
//   a2(x) u''(x) + a1(x) u'(x) + a0(x) u(x) = lambda * w(x) u(x)
// on `domain` with homogeneous boundary conditions:
//   Dirichlet(0.0), Neumann(0.0), or Robin(alpha, beta, 0.0)
// (the inhomogeneous offset `g` is ignored for the linear eigenproblem).
//
// Eliminates boundary unknowns via the exact 2x2 Schur complement onto interior
// Chebyshev-Lobatto nodes, reduces the resulting dense matrix to upper
// Hessenberg form via Householder reflections, extracts real eigenvalues with
// EISPACK `hqr` (reused from `@roots`), and reconstructs L2-normalized
// eigenfunctions via shifted inverse iteration.

///|
/// Result of a 1D spectral eigenvalue BVP computation.
pub(all) struct EigenBvpResult {
  /// Smallest (by real part or magnitude) real eigenvalues found.
  eigenvalues : Array[Double]
  /// Corresponding L2-normalized eigenfunctions as `Chebfun`s on `domain`.
  eigenfunctions : Array[@cheb.Chebfun]
  /// Discretized operator residual `||M u_i - lambda u_i||_2 / ||u_i||_2`.
  residuals : Array[Double]
  /// Collocation polynomial degree (`n - 1`).
  degree : Int
} derive(Debug)

///|
/// Reduce an `m x m` dense row-major matrix to upper Hessenberg form in-place
/// via Householder similarity transformations (`Q^T A Q`).
fn reduce_to_hessenberg(a : Array[Double], m : Int) -> Unit {
  if m <= 2 {
    return
  }
  for k = 0; k < m - 2; k = k + 1 {
    let len = m - k - 1
    let v : Array[Double] = Array::make(len, 0.0)
    let mut norm_sq = 0.0
    for i = 0; i < len; i = i + 1 {
      let val = a[(k + 1 + i) * m + k]
      v[i] = val
      norm_sq = norm_sq + val * val
    }
    let norm_x = Double::sqrt(norm_sq)
    if norm_x == 0.0 {
      continue
    }
    let sign = if v[0] >= 0.0 { 1.0 } else { -1.0 }
    v[0] = v[0] + sign * norm_x
    let mut vnorm_sq = 0.0
    for x in v {
      vnorm_sq = vnorm_sq + x * x
    }
    if vnorm_sq == 0.0 {
      continue
    }
    let beta = 2.0 / vnorm_sq
    // Left multiply: A[k+1:m, k:m] -= beta * v * (v^T * A[k+1:m, k:m]).
    for j = k; j < m; j = j + 1 {
      let mut dot = 0.0
      for i = 0; i < len; i = i + 1 {
        dot = dot + v[i] * a[(k + 1 + i) * m + j]
      }
      let scale = beta * dot
      for i = 0; i < len; i = i + 1 {
        a[(k + 1 + i) * m + j] = a[(k + 1 + i) * m + j] - scale * v[i]
      }
    }
    // Right multiply: A[0:m, k+1:m] -= beta * (A[0:m, k+1:m] * v) * v^T.
    for i = 0; i < m; i = i + 1 {
      let base = i * m
      let mut dot = 0.0
      for j = 0; j < len; j = j + 1 {
        dot = dot + a[base + k + 1 + j] * v[j]
      }
      let scale = beta * dot
      for j = 0; j < len; j = j + 1 {
        a[base + k + 1 + j] = a[base + k + 1 + j] - scale * v[j]
      }
    }
    // Enforce exact zeros below subdiagonal.
    for i = k + 2; i < m; i = i + 1 {
      a[i * m + k] = 0.0
    }
  }
}

///|
/// Reconstruct an eigenvector of `mat` (`m x m`) for real eigenvalue `lambda`
/// using shifted inverse iteration with a deterministic starting vector.
fn inverse_iteration_eigvec(
  mat : Array[Double],
  m : Int,
  lambda : Double,
) -> (Array[Double], Double) {
  let eps_shift = 1.0e-12 * (1.0 + Double::abs(lambda))
  let shifted = mat.copy()
  for i = 0; i < m; i = i + 1 {
    shifted[i * m + i] = shifted[i * m + i] - (lambda + eps_shift)
  }
  // Deterministic non-symmetric starting vector.
  let mut v : Array[Double] = Array::makei(m, i => {
    @math.sin((i + 1).to_double() * 1.618033988749895) +
    0.5 * @math.cos((i + 1).to_double() * 2.718281828459045)
  })
  let mut nv = 0.0
  for x in v {
    nv = nv + x * x
  }
  nv = Double::sqrt(nv)
  if nv > 0.0 {
    for i = 0; i < m; i = i + 1 {
      v[i] = v[i] / nv
    }
  }
  for _step = 0; _step < 6; _step = _step + 1 {
    let w = dense_solve(shifted, v, m) catch { _ => break }
    let mut nw = 0.0
    for x in w {
      nw = nw + x * x
    }
    nw = Double::sqrt(nw)
    if nw == 0.0 || !@types.is_finite(nw) {
      break
    }
    // Check relative residual early.
    let next_v : Array[Double] = Array::makei(m, i => w[i] / nw)
    v = next_v
    let mv = matvec(mat, v, m)
    let mut res_sq = 0.0
    for i = 0; i < m; i = i + 1 {
      let d = mv[i] - lambda * v[i]
      res_sq = res_sq + d * d
    }
    if Double::sqrt(res_sq) <= 1.0e-12 * (1.0 + Double::abs(lambda)) {
      break
    }
  }
  let mv = matvec(mat, v, m)
  let mut res_sq = 0.0
  for i = 0; i < m; i = i + 1 {
    let d = mv[i] - lambda * v[i]
    res_sq = res_sq + d * d
  }
  (v, Double::sqrt(res_sq))
}

///|
/// Solve the homogeneous 1D spectral eigenvalue BVP on `domain`:
///   `a2(x) u''(x) + a1(x) u'(x) + a0(x) u(x) = lambda * w(x) u(x)`
/// returning the `k` real eigenpairs sorted by increasing `|lambda|` (or
/// ascending `lambda` when `sort_by_magnitude` is false).
pub fn solve_eigen_bvp(
  a2 : (Double) -> Double,
  a1 : (Double) -> Double,
  a0 : (Double) -> Double,
  domain : @types.Domain,
  left_bc : BoundaryCond,
  right_bc : BoundaryCond,
  k? : Int = 4,
  weight? : (Double) -> Double = _ => 1.0,
  n? : Int = 41,
  shift? : Double = 0.0,
  sort_by_magnitude? : Bool = true,
) -> EigenBvpResult raise @types.ApproxError {
  if n < 6 || n > 161 {
    raise @types.ApproxError::InvalidDegree(n)
  }
  if k <= 0 || k > n - 2 {
    raise @types.ApproxError::InvalidDegree(k)
  }
  let scale = 2.0 / domain.length()
  let x = @cheb.cheb_points_on(n, domain)
  let d1 = cheb_diff_matrix(n)
  for i = 0; i < n * n; i = i + 1 {
    d1[i] = d1[i] * scale
  }
  let d2 = matmul(d1, d1, n)
  let (la, lb, _) = bc_coeffs(left_bc)
  let (ra, rb, _) = bc_coeffs(right_bc)
  // Full operator L = a2 * D2 + a1 * D1 + a0 * I on all n nodes.
  let full_l : Array[Double] = Array::make(n * n, 0.0)
  for i = 1; i < n - 1; i = i + 1 {
    let xi = x[i]
    let c2 = a2(xi)
    let c1 = a1(xi)
    let c0 = a0(xi)
    if !@types.is_finite(c2) || !@types.is_finite(c1) || !@types.is_finite(c0) {
      raise @types.ApproxError::NonFiniteValue(
        "solve_eigen_bvp: non-finite operator coefficient at x=" +
        xi.to_string(),
      )
    }
    let base = i * n
    for j = 0; j < n; j = j + 1 {
      full_l[base + j] = c2 * d2[base + j] + c1 * d1[base + j]
    }
    full_l[base + i] = full_l[base + i] + c0
  }
  // Homogeneous boundary rows: B_bb * u_b + B_bi * u_i = 0 with u_b = [u_0, u_{n-1}].
  // Row 0 = right endpoint (x_0 = domain.b); row n-1 = left endpoint (x_{n-1} = domain.a).
  let b00 = ra + rb * d1[0]
  let b01 = rb * d1[n - 1]
  let b10 = lb * d1[(n - 1) * n]
  let b11 = la + lb * d1[(n - 1) * n + (n - 1)]
  let det_b = b00 * b11 - b01 * b10
  if Double::abs(det_b) <= 1.0e-15 || !@types.is_finite(det_b) {
    raise @types.ApproxError::SingularSystem(
      "solve_eigen_bvp: degenerate boundary conditions",
    )
  }
  let m = n - 2
  // Compute boundary reconstruction map R (2 x m): u_b = R * u_i = -B_bb^{-1} B_bi u_i.
  let r0 : Array[Double] = Array::make(m, 0.0) // u_0 weights
  let r1 : Array[Double] = Array::make(m, 0.0) // u_{n-1} weights
  for j = 0; j < m; j = j + 1 {
    let col = j + 1
    let g0 = rb * d1[col]
    let g1 = lb * d1[(n - 1) * n + col]
    r0[j] = -(b11 * g0 - b01 * g1) / det_b
    r1[j] = -(-b10 * g0 + b00 * g1) / det_b
  }
  // Reduced interior operator M = W_ii^{-1} (L_ii + L_ib * R).
  let mat : Array[Double] = Array::make(m * m, 0.0)
  for i = 0; i < m; i = i + 1 {
    let row = i + 1
    let wi = weight(x[row])
    if wi == 0.0 || !@types.is_finite(wi) {
      raise @types.ApproxError::SingularSystem(
        "solve_eigen_bvp: weight vanished or non-finite at x=" +
        x[row].to_string(),
      )
    }
    let inv_w = 1.0 / wi
    let base = row * n
    let l_r = full_l[base]
    let l_l = full_l[base + (n - 1)]
    for j = 0; j < m; j = j + 1 {
      let col = j + 1
      mat[i * m + j] = (full_l[base + col] + l_r * r0[j] + l_l * r1[j]) * inv_w
    }
  }
  // Shift-and-invert (M - shift*I)^{-1} maps the physically meaningful
  // low-lying eigenvalues to the largest eigenvalues of the inverse, preventing
  // O(n^4) spurious spectral modes from polluting QR deflation accuracy.
  let mut sigma = shift
  let mut inv_opt : Array[Double]? = None
  for attempt = 0; attempt < 3; attempt = attempt + 1 {
    let shifted = mat.copy()
    for i = 0; i < m; i = i + 1 {
      shifted[i * m + i] = shifted[i * m + i] - sigma
    }
    let inv_mat : Array[Double] = Array::make(m * m, 0.0)
    let mut ok = true
    for j = 0; j < m; j = j + 1 {
      let ej : Array[Double] = Array::make(m, 0.0)
      ej[j] = 1.0
      let col = dense_solve(shifted, ej, m) catch {
        _ => {
          ok = false
          break
        }
      }
      for i = 0; i < m; i = i + 1 {
        inv_mat[i * m + j] = col[i]
      }
    }
    if ok {
      // Guard against accepting a numerically singular shift (e.g. sigma == 0
      // for a Neumann-Neumann problem whose lambda = 0 mode makes
      // M - sigma I singular). An inverse with condition estimate
      // ||M||_1 * ||inv||_1 beyond ~1e12 has lost the small inverse
      // eigenvalues (the far physical modes) to roundoff in hqr, so treat
      // this shift as unusable and retry with a perturbed sigma.
      let mut mat_norm = 0.0
      for j = 0; j < m; j = j + 1 {
        let mut col_sum = 0.0
        for i = 0; i < m; i = i + 1 {
          col_sum = col_sum + Double::abs(mat[i * m + j])
        }
        if col_sum > mat_norm {
          mat_norm = col_sum
        }
      }
      let mut inv_norm = 0.0
      for i = 0; i < m; i = i + 1 {
        let mut row_sum = 0.0
        for j = 0; j < m; j = j + 1 {
          row_sum = row_sum + Double::abs(inv_mat[i * m + j])
        }
        if row_sum > inv_norm {
          inv_norm = row_sum
        }
      }
      if mat_norm > 0.0 &&
        @types.is_finite(inv_norm) &&
        inv_norm * mat_norm <= 1.0e12 {
        inv_opt = Some(inv_mat)
        break
      }
    }
    sigma = shift + (attempt + 1).to_double() * 0.13719283741
  }
  let raw_evals = match inv_opt {
    Some(inv_mat) => {
      let ihess = inv_mat.copy()
      reduce_to_hessenberg(ihess, m)
      let mu_evals = @roots.hessenberg_real_eigenvalues(ihess, m)
      let mapped : Array[Double] = []
      for mu in mu_evals {
        if Double::abs(mu) > 1.0e-12 && @types.is_finite(mu) {
          let lam = sigma + 1.0 / mu
          if @types.is_finite(lam) {
            mapped.push(lam)
          }
        }
      }
      mapped
    }
    None => {
      let hess = mat.copy()
      reduce_to_hessenberg(hess, m)
      @roots.hessenberg_real_eigenvalues(hess, m)
    }
  }
  let candidates : Array[(Double, Array[Double], Double)] = []
  let max_check_order : Array[Double] = raw_evals.copy()
  if sort_by_magnitude {
    max_check_order.sort_by((a, b) => {
      Double::abs(a - shift).compare(Double::abs(b - shift))
    })
  } else {
    max_check_order.sort()
  }
  for lam in max_check_order {
    // Deduplicate near-identical candidates produced by rounding.
    let mut dup = false
    for existing in candidates {
      if Double::abs(existing.0 - lam) <= 1.0e-7 * (1.0 + Double::abs(lam)) {
        dup = true
        break
      }
    }
    if dup {
      continue
    }
    let (ui, res) = inverse_iteration_eigvec(mat, m, lam)
    // Filter spurious complex candidates whose real residual is large.
    if res <= 1.0e-4 * (1.0 + Double::abs(lam)) {
      candidates.push((lam, ui, res))
      if candidates.length() >= k {
        break
      }
    }
  }
  let eigenvalues : Array[Double] = []
  let eigenfunctions : Array[@cheb.Chebfun] = []
  let residuals : Array[Double] = []
  for pair in candidates {
    let (lam, ui, res) = pair
    let u_full : Array[Double] = Array::make(n, 0.0)
    let mut u0 = 0.0
    let mut un = 0.0
    for j = 0; j < m; j = j + 1 {
      u_full[j + 1] = ui[j]
      u0 = u0 + r0[j] * ui[j]
      un = un + r1[j] * ui[j]
    }
    u_full[0] = u0
    u_full[n - 1] = un
    let coeffs = @cheb.vals_to_coeffs(u_full)
    let cnorm = @types.max_abs(coeffs)
    let raw_cf = @cheb.Chebfun::from_coeffs(
      @cheb.trim_coeffs(coeffs, 1.0e-15 * cnorm),
      domain~,
    )
    // Normalize in L2([a, b]) and make the largest-magnitude sample positive.
    let l2_sq = raw_cf.mul(raw_cf).definite_integral()
    let l2 = if l2_sq > 0.0 { Double::sqrt(l2_sq) } else { 1.0 }
    let mut peak_idx = 0
    let mut peak_abs = 0.0
    for i = 0; i < n; i = i + 1 {
      let a = Double::abs(u_full[i])
      if a > peak_abs {
        peak_abs = a
        peak_idx = i
      }
    }
    let sign = if u_full[peak_idx] < 0.0 { -1.0 } else { 1.0 }
    let cf = raw_cf.scale(sign / l2)
    eigenvalues.push(lam)
    eigenfunctions.push(cf)
    residuals.push(res)
  }
  { eigenvalues, eigenfunctions, residuals, degree: n - 1, }
}
