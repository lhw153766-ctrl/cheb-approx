// Shared quadrature result type and Golub-Welsch Gauss-Legendre quadrature.

///|
/// Result returned by adaptive quadrature routines.
pub(all) struct QuadResult {
  /// Estimated value of the definite integral.
  value : Double
  /// Estimated upper bound on the absolute error.
  error_estimate : Double
  /// Number of integrand evaluations performed.
  evaluations : Int
  /// Number of interval subdivisions or refinement levels completed.
  subdivisions : Int
  /// True when `error_estimate <= max(abs_tol, rel_tol * |value|)`.
  converged : Bool
} derive(Debug)

///|
/// Symmetric tridiagonal implicit Wilkinson-shift QR (`tql2`) used by
/// Golub-Welsch to compute exact Gauss-Legendre nodes and weights.
fn tridiag_sym_eigen(
  diag : Array[Double],
  off : Array[Double],
) -> (Array[Double], Array[Double]) raise @types.ApproxError {
  let m = diag.length()
  if m == 0 {
    return ([], [])
  }
  let d = diag.copy()
  let e : Array[Double] = Array::make(m, 0.0)
  for i = 0; i < m - 1; i = i + 1 {
    e[i] = off[i]
  }
  let z : Array[Double] = Array::make(m * m, 0.0)
  for i = 0; i < m; i = i + 1 {
    z[i * m + i] = 1.0
  }
  let eps = 2.220446049250313e-16
  let max_iter = 60 * m + 60
  for l = 0; l < m; l = l + 1 {
    let mut iter = 0
    while true {
      let mut mm = l
      while mm < m - 1 {
        let dd = Double::abs(d[mm]) + Double::abs(d[mm + 1])
        if Double::abs(e[mm]) <= eps * dd {
          break
        }
        mm = mm + 1
      }
      if mm == l {
        break
      }
      if iter >= max_iter {
        raise @types.ApproxError::NotConverged(
          "gauss_legendre_rule: tridiagonal QR did not converge",
        )
      }
      iter = iter + 1
      let mut g = (d[l + 1] - d[l]) / (2.0 * e[l])
      let r0 = @types.hypot(g, 1.0)
      let signed_r = if g >= 0.0 { r0 } else { -r0 }
      g = d[mm] - d[l] + e[l] / (g + signed_r)
      let mut s = 1.0
      let mut c = 1.0
      let mut p = 0.0
      let mut deflated = false
      for i = mm - 1; i >= l; i = i - 1 {
        let f = s * e[i]
        let b = c * e[i]
        let r = @types.hypot(f, g)
        e[i + 1] = r
        if r == 0.0 {
          d[i + 1] = d[i + 1] - p
          e[mm] = 0.0
          deflated = true
          break
        }
        s = f / r
        c = g / r
        g = d[i + 1] - p
        let r2 = (d[i] - g) * s + 2.0 * c * b
        p = s * r2
        d[i + 1] = g + p
        g = c * r2 - b
        for row = 0; row < m; row = row + 1 {
          let base = row * m
          let fz = z[base + i + 1]
          z[base + i + 1] = s * z[base + i] + c * fz
          z[base + i] = c * z[base + i] - s * fz
        }
      }
      if deflated {
        continue
      }
      d[l] = d[l] - p
      e[l] = g
      e[mm] = 0.0
    }
  }
  (d, z)
}

///|
/// Compute the `n`-point Gauss-Legendre nodes and weights on `[-1, 1]`, sorted
/// ascending by node, via the Golub-Welsch tridiagonal eigenvalue method.
pub fn gauss_legendre_rule(
  n : Int,
) -> (Array[Double], Array[Double]) raise @types.ApproxError {
  if n < 1 || n > 1024 {
    raise @types.ApproxError::InvalidDegree(n)
  }
  if n == 1 {
    return ([0.0], [2.0])
  }
  let diag : Array[Double] = Array::make(n, 0.0)
  let off : Array[Double] = Array::make(n - 1, 0.0)
  for i = 1; i < n; i = i + 1 {
    let id = i.to_double()
    off[i - 1] = id / Double::sqrt(4.0 * id * id - 1.0)
  }
  let (eigs, z) = tridiag_sym_eigen(diag, off)
  let idx : Array[Int] = Array::makei(n, i => i)
  idx.sort_by((a, b) => eigs[a].compare(eigs[b]))
  let nodes : Array[Double] = Array::make(n, 0.0)
  let weights : Array[Double] = Array::make(n, 0.0)
  for k = 0; k < n; k = k + 1 {
    let col = idx[k]
    nodes[k] = eigs[col]
    let z0 = z[col]
    weights[k] = 2.0 * z0 * z0
  }
  (nodes, weights)
}

///|
/// Fixed `n`-point Gauss-Legendre quadrature on `domain`.
/// Exact for all polynomials up to degree `2n - 1`.
pub fn quad_gl(
  f : (Double) -> Double,
  domain : @types.Domain,
  n : Int,
) -> Double raise @types.ApproxError {
  let (nodes, weights) = gauss_legendre_rule(n)
  let mid = domain.midpoint()
  let half = 0.5 * domain.length()
  let mut acc = 0.0
  for i = 0; i < n; i = i + 1 {
    let x = mid + half * nodes[i]
    let v = f(x)
    if !@types.is_finite(v) {
      raise @types.ApproxError::NonFiniteValue(
        "quad_gl: integrand produced non-finite value",
      )
    }
    acc = acc + weights[i] * v
  }
  half * acc
}
