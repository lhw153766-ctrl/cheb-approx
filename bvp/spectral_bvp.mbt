// 1D Chebyshev spectral collocation solver for linear and nonlinear BVPs.
//
// Discretizes on `n` Chebyshev-Lobatto nodes (Trefethen, "Spectral Methods in
// MATLAB", Program 6), enforces Dirichlet, Neumann, or Robin boundary
// conditions via boundary bordering, and solves the resulting dense system with
// partial-pivoting Gaussian elimination.

///|
/// Boundary condition applied at a domain endpoint:
/// - `Dirichlet(g)`: `u = g`
/// - `Neumann(g)`: `u' = g`
/// - `Robin(alpha, beta, g)`: `alpha * u + beta * u' = g`
pub(all) enum BoundaryCond {
  Dirichlet(Double)
  Neumann(Double)
  Robin(Double, Double, Double)
} derive(Debug, Eq)

///|
/// Solution returned by `solve_linear_bvp` and `solve_nonlinear_bvp`.
pub(all) struct BvpResult {
  /// Spectral interpolant of the solution on the problem domain.
  solution : @cheb.Chebfun
  /// Polynomial degree (`n - 1`) of the final collocation grid.
  degree : Int
  /// Maximum absolute collocation residual at interior nodes.
  max_residual : Double
  /// Number of adaptive grid refinements (linear) or Newton steps (nonlinear).
  iterations : Int
  /// True when residual and tail criteria satisfied `tol`.
  converged : Bool
} derive(Debug)

///|
/// Construct the `n x n` Chebyshev spectral differentiation matrix `D`
/// (row-major) on `[-1, 1]` corresponding to decreasing Lobatto nodes
/// `x_j = cos(j * pi / (n - 1))`. Uses the negative-sum diagonal identity for
/// numerical stability.
pub fn cheb_diff_matrix(n : Int) -> Array[Double] raise @types.ApproxError {
  if n < 2 || n > 513 {
    raise @types.ApproxError::InvalidDegree(n)
  }
  let x = @cheb.cheb_points(n)
  let c : Array[Double] = Array::makei(n, i => {
    let mag = if i == 0 || i == n - 1 { 2.0 } else { 1.0 }
    if i % 2 == 0 {
      mag
    } else {
      -mag
    }
  })
  let d : Array[Double] = Array::make(n * n, 0.0)
  for i = 0; i < n; i = i + 1 {
    let mut row_sum = 0.0
    for j = 0; j < n; j = j + 1 {
      if i != j {
        let val = c[i] / c[j] / (x[i] - x[j])
        d[i * n + j] = val
        row_sum = row_sum + val
      }
    }
    d[i * n + i] = -row_sum
  }
  d
}

///|
/// Dense matrix-vector product `y = A x` (`n x n` row-major).
fn matvec(a : Array[Double], x : Array[Double], n : Int) -> Array[Double] {
  let y : Array[Double] = Array::make(n, 0.0)
  for i = 0; i < n; i = i + 1 {
    let mut acc = 0.0
    let base = i * n
    for j = 0; j < n; j = j + 1 {
      acc = acc + a[base + j] * x[j]
    }
    y[i] = acc
  }
  y
}

///|
/// Dense matrix-matrix product `C = A B` (`n x n` row-major).
fn matmul(a : Array[Double], b : Array[Double], n : Int) -> Array[Double] {
  let c : Array[Double] = Array::make(n * n, 0.0)
  for i = 0; i < n; i = i + 1 {
    let ai = i * n
    for k = 0; k < n; k = k + 1 {
      let aik = a[ai + k]
      let bk = k * n
      for j = 0; j < n; j = j + 1 {
        c[ai + j] = c[ai + j] + aik * b[bk + j]
      }
    }
  }
  c
}

///|
/// Dense Gaussian elimination with partial pivoting (`n x n` row-major).
fn dense_solve(
  a_in : Array[Double],
  b_in : Array[Double],
  n : Int,
) -> Array[Double] raise @types.ApproxError {
  let a = a_in.copy()
  let x = b_in.copy()
  for col = 0; col < n; col = col + 1 {
    let mut piv_row = col
    let mut best = Double::abs(a[col * n + col])
    for r = col + 1; r < n; r = r + 1 {
      let v = Double::abs(a[r * n + col])
      if v > best {
        best = v
        piv_row = r
      }
    }
    if best == 0.0 || !@types.is_finite(best) {
      raise @types.ApproxError::SingularSystem(
        "dense_solve: singular collocation matrix at column " + col.to_string(),
      )
    }
    if piv_row != col {
      for j = col; j < n; j = j + 1 {
        let tmp = a[col * n + j]
        a[col * n + j] = a[piv_row * n + j]
        a[piv_row * n + j] = tmp
      }
      let tmp = x[col]
      x[col] = x[piv_row]
      x[piv_row] = tmp
    }
    let piv = a[col * n + col]
    for r = col + 1; r < n; r = r + 1 {
      let factor = a[r * n + col] / piv
      if factor != 0.0 {
        for j = col + 1; j < n; j = j + 1 {
          a[r * n + j] = a[r * n + j] - factor * a[col * n + j]
        }
        x[r] = x[r] - factor * x[col]
      }
    }
  }
  for i = n - 1; i >= 0; i = i - 1 {
    let mut acc = x[i]
    let base = i * n
    for j = i + 1; j < n; j = j + 1 {
      acc = acc - a[base + j] * x[j]
    }
    let sol = acc / a[base + i]
    if !@types.is_finite(sol) {
      raise @types.ApproxError::NonFiniteValue(
        "dense_solve: solution overflowed",
      )
    }
    x[i] = sol
  }
  x
}

///|
/// Convert `BoundaryCond` into `(alpha, beta, g)` representing `alpha*u + beta*u' = g`.
fn bc_coeffs(bc : BoundaryCond) -> (Double, Double, Double) {
  match bc {
    Dirichlet(g) => (1.0, 0.0, g)
    Neumann(g) => (0.0, 1.0, g)
    Robin(alpha, beta, g) => (alpha, beta, g)
  }
}

///|
/// Solve the linear 2nd-order BVP on `domain`:
///   `a2(x) u''(x) + a1(x) u'(x) + a0(x) u(x) = rhs(x)`
/// with adaptive Chebyshev-Lobatto grid doubling (`m = 16, 32, 64, 128, ...`).
pub fn solve_linear_bvp(
  a2 : (Double) -> Double,
  a1 : (Double) -> Double,
  a0 : (Double) -> Double,
  rhs : (Double) -> Double,
  domain : @types.Domain,
  left_bc : BoundaryCond,
  right_bc : BoundaryCond,
  tol? : Double = 1.0e-11,
  max_degree? : Int = 128,
) -> BvpResult raise @types.ApproxError {
  @types.check_tol(tol, "solve_linear_bvp")
  if max_degree < 4 || max_degree > 512 {
    raise @types.ApproxError::InvalidDegree(max_degree)
  }
  let scale = 2.0 / domain.length()
  let (la, lb, lg) = bc_coeffs(left_bc)
  let (ra, rb, rg) = bc_coeffs(right_bc)
  let mut m = if 16 < max_degree { 16 } else { max_degree }
  let mut last_cf = @cheb.Chebfun::constant(0.0, domain~)
  let mut last_res = 1.0e300
  let mut last_deg = m
  let mut iters = 0
  while true {
    iters = iters + 1
    let n = m + 1
    let x = @cheb.cheb_points_on(n, domain)
    let d1 = cheb_diff_matrix(n)
    for i = 0; i < n * n; i = i + 1 {
      d1[i] = d1[i] * scale
    }
    let d2 = matmul(d1, d1, n)
    let mat : Array[Double] = Array::make(n * n, 0.0)
    let bvec : Array[Double] = Array::make(n, 0.0)
    // Interior collocation rows i = 1..n-2.
    for i = 1; i < n - 1; i = i + 1 {
      let xi = x[i]
      let c2 = a2(xi)
      let c1 = a1(xi)
      let c0 = a0(xi)
      let fi = rhs(xi)
      if !@types.is_finite(c2) ||
        !@types.is_finite(c1) ||
        !@types.is_finite(c0) ||
        !@types.is_finite(fi) {
        raise @types.ApproxError::NonFiniteValue(
          "solve_linear_bvp: non-finite coefficient or rhs at x=" +
          xi.to_string(),
        )
      }
      let base = i * n
      for j = 0; j < n; j = j + 1 {
        mat[base + j] = c2 * d2[base + j] + c1 * d1[base + j]
      }
      mat[base + i] = mat[base + i] + c0
      bvec[i] = fi
    }
    // Row 0 is x_0 = domain.b (right boundary).
    for j = 0; j < n; j = j + 1 {
      mat[j] = rb * d1[j]
    }
    mat[0] = mat[0] + ra
    bvec[0] = rg
    // Row n - 1 is x_{n-1} = domain.a (left boundary).
    let left_base = (n - 1) * n
    for j = 0; j < n; j = j + 1 {
      mat[left_base + j] = lb * d1[left_base + j]
    }
    mat[left_base + (n - 1)] = mat[left_base + (n - 1)] + la
    bvec[n - 1] = lg
    let u = dense_solve(mat, bvec, n)
    // Measure interior collocation residual.
    let res_vec = matvec(mat, u, n)
    let mut max_res = 0.0
    for i = 0; i < n; i = i + 1 {
      let e = Double::abs(res_vec[i] - bvec[i])
      if e > max_res {
        max_res = e
      }
    }
    let coeffs = @cheb.vals_to_coeffs(u)
    let norm = @types.max_abs(coeffs)
    let tail_start = if n > 4 { n - 3 } else { n - 1 }
    let mut tail_max = 0.0
    for k = tail_start; k < n; k = k + 1 {
      let a = Double::abs(coeffs[k])
      if a > tail_max {
        tail_max = a
      }
    }
    let rhs_scale = @types.max_abs(bvec)
    let res_scale = if rhs_scale > 1.0 { rhs_scale } else { 1.0 }
    let cf = @cheb.Chebfun::from_coeffs(
      @cheb.trim_coeffs(coeffs, 1.0e-15 * norm),
      domain~,
    )
    last_cf = cf
    last_res = max_res
    last_deg = m
    if tail_max <= tol * (if norm > 1.0 { norm } else { 1.0 }) &&
      max_res <= 100.0 * tol * res_scale {
      return {
        solution: cf,
        degree: m,
        max_residual: max_res,
        iterations: iters,
        converged: true,
      }
    }
    if m >= max_degree {
      break
    }
    let next_m = m * 2
    m = if next_m > max_degree { max_degree } else { next_m }
  }
  {
    solution: last_cf,
    degree: last_deg,
    max_residual: last_res,
    iterations: iters,
    converged: false,
  }
}

///|
/// Solve the nonlinear 2nd-order BVP on `domain`:
///   `residual_fn(x, u, u', u'') = 0`
/// using damped Newton iteration with a finite-difference Jacobian on the
/// Chebyshev-Lobatto collocation grid.
pub fn solve_nonlinear_bvp(
  residual_fn : (Double, Double, Double, Double) -> Double,
  domain : @types.Domain,
  left_bc : BoundaryCond,
  right_bc : BoundaryCond,
  initial_guess : (Double) -> Double,
  n? : Int = 33,
  tol? : Double = 1.0e-11,
  max_iter? : Int = 40,
) -> BvpResult raise @types.ApproxError {
  if n < 5 || n > 257 {
    raise @types.ApproxError::InvalidDegree(n)
  }
  @types.check_tol(tol, "solve_nonlinear_bvp")
  if max_iter < 1 {
    raise @types.ApproxError::InvalidDegree(max_iter)
  }
  let x = @cheb.cheb_points_on(n, domain)
  let scale = 2.0 / domain.length()
  let d1 = cheb_diff_matrix(n)
  for i = 0; i < n * n; i = i + 1 {
    d1[i] = d1[i] * scale
  }
  let d2 = matmul(d1, d1, n)
  let (la, lb, lg) = bc_coeffs(left_bc)
  let (ra, rb, rg) = bc_coeffs(right_bc)
  let u : Array[Double] = Array::makei(n, i => initial_guess(x[i]))
  for v in u {
    if !@types.is_finite(v) {
      raise @types.ApproxError::NonFiniteValue(
        "solve_nonlinear_bvp: initial guess produced non-finite value",
      )
    }
  }
  let eval_res = fn(u_vec : Array[Double]) -> (Array[Double], Double) {
    let du = matvec(d1, u_vec, n)
    let d2u = matvec(d2, u_vec, n)
    let r : Array[Double] = Array::make(n, 0.0)
    let mut worst = 0.0
    for i = 1; i < n - 1; i = i + 1 {
      let val = residual_fn(x[i], u_vec[i], du[i], d2u[i])
      r[i] = val
      let a = Double::abs(val)
      if a > worst {
        worst = a
      }
    }
    // Right boundary (row 0 = domain.b).
    r[0] = ra * u_vec[0] + rb * du[0] - rg
    // Left boundary (row n - 1 = domain.a).
    r[n - 1] = la * u_vec[n - 1] + lb * du[n - 1] - lg
    if Double::abs(r[0]) > worst {
      worst = Double::abs(r[0])
    }
    if Double::abs(r[n - 1]) > worst {
      worst = Double::abs(r[n - 1])
    }
    (r, worst)
  }
  let eps_fd = 1.0e-7
  let mut cur_u = u
  let (init_r, init_norm) = eval_res(cur_u)
  let mut cur_r = init_r
  let mut cur_norm = init_norm
  let mut iters = 0
  for iter = 1; iter <= max_iter; iter = iter + 1 {
    if cur_norm <= tol {
      break
    }
    iters = iter
    let du = matvec(d1, cur_u, n)
    let d2u = matvec(d2, cur_u, n)
    // Assemble exact Jacobian via chain rule over (du/du_j, d2u/du_j).
    let jac : Array[Double] = Array::make(n * n, 0.0)
    for i = 1; i < n - 1; i = i + 1 {
      let xi = x[i]
      let ui = cur_u[i]
      let dui = du[i]
      let d2ui = d2u[i]
      let hu = eps_fd * (1.0 + Double::abs(ui))
      let hp = eps_fd * (1.0 + Double::abs(dui))
      let hpp = eps_fd * (1.0 + Double::abs(d2ui))
      let df_du = (
          residual_fn(xi, ui + hu, dui, d2ui) -
          residual_fn(xi, ui - hu, dui, d2ui)
        ) /
        (2.0 * hu)
      let df_dp = (
          residual_fn(xi, ui, dui + hp, d2ui) -
          residual_fn(xi, ui, dui - hp, d2ui)
        ) /
        (2.0 * hp)
      let df_dpp = (
          residual_fn(xi, ui, dui, d2ui + hpp) -
          residual_fn(xi, ui, dui, d2ui - hpp)
        ) /
        (2.0 * hpp)
      let base = i * n
      for j = 0; j < n; j = j + 1 {
        jac[base + j] = df_dp * d1[base + j] + df_dpp * d2[base + j]
      }
      jac[base + i] = jac[base + i] + df_du
    }
    for j = 0; j < n; j = j + 1 {
      jac[j] = rb * d1[j]
    }
    jac[0] = jac[0] + ra
    let lbase = (n - 1) * n
    for j = 0; j < n; j = j + 1 {
      jac[lbase + j] = lb * d1[lbase + j]
    }
    jac[lbase + (n - 1)] = jac[lbase + (n - 1)] + la
    let neg_r : Array[Double] = Array::makei(n, i => -cur_r[i])
    let step = dense_solve(jac, neg_r, n)
    // Backtracking line search.
    let mut alpha = 1.0
    let mut accepted = false
    for _ls = 0; _ls < 12; _ls = _ls + 1 {
      let cand : Array[Double] = Array::makei(n, i => cur_u[i] + alpha * step[i])
      let (cand_r, cand_norm) = eval_res(cand)
      if @types.is_finite(cand_norm) && cand_norm < cur_norm {
        cur_u = cand
        cur_r = cand_r
        cur_norm = cand_norm
        accepted = true
        break
      }
      alpha = 0.5 * alpha
    }
    if !accepted {
      break
    }
  }
  let coeffs = @cheb.vals_to_coeffs(cur_u)
  let cnorm = @types.max_abs(coeffs)
  let cf = @cheb.Chebfun::from_coeffs(
    @cheb.trim_coeffs(coeffs, 1.0e-15 * cnorm),
    domain~,
  )
  {
    solution: cf,
    degree: n - 1,
    max_residual: cur_norm,
    iterations: iters,
    converged: cur_norm <= tol,
  }
}
