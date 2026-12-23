// Classical weighted Gauss quadrature rules via the Golub-Welsch
// tridiagonal eigenvalue method:
//   - Gauss-Jacobi on [-1, 1] with weight (1 - x)^alpha (1 + x)^beta
//   - Gauss-Laguerre on [0, +infinity) with weight exp(-x)
//   - Gauss-Hermite on (-infinity, +infinity) with weight exp(-x^2)

///|
/// Natural logarithm of the Gamma function via the Lanczos approximation
/// (g = 7, nine coefficients) with reflection for `x < 0.5`.
///
/// The core `moonbitlang/core/math` package does not expose `lgamma`, and the
/// weighted Gauss rules need `Gamma(alpha + 1)`, `Gamma(beta + 1)`, and
/// `Gamma(alpha + beta + 2)` to normalise weights by the total mass `mu_0`.
fn gammaln_lanczos(x : Double) -> Double {
  let p : Array[Double] = [
    0.99999999999980993, 676.5203681218851, -1259.1392167224028, 771.32342877765313,
    -176.61502916214059, 12.507343278686905, -0.13857109526572012, 9.9843695780195716e-6,
    1.5056327351493116e-7,
  ]
  if x < 0.5 {
    let s = Double::abs(@math.sin(@math.PI * x))
    return @math.ln(@math.PI) - @math.ln(s) - gammaln_lanczos(1.0 - x)
  }
  let z = x - 1.0
  let mut a = p[0]
  for i = 1; i < 9; i = i + 1 {
    a = a + p[i] / (z + i.to_double())
  }
  let t = z + 7.5
  0.5 * @math.ln(2.0 * @math.PI) + (z + 0.5) * @math.ln(t) - t + @math.ln(a)
}

///|
/// Convert a symmetric tridiagonal Jacobi matrix `(diag, off)` and total
/// weight `mu0 = integral w(x) dx` into sorted nodes and weights using
/// `tridiag_sym_eigen` (Golub-Welsch).
fn gauss_rule_from_tridiag(
  diag : Array[Double],
  off : Array[Double],
  mu0 : Double,
) -> (Array[Double], Array[Double]) raise @types.ApproxError {
  let n = diag.length()
  if n < 1 {
    raise @types.ApproxError::InvalidDegree(n)
  }
  if n == 1 {
    return ([diag[0]], [mu0])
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
    weights[k] = mu0 * z0 * z0
  }
  (nodes, weights)
}

///|
/// Compute the `n`-point Gauss-Jacobi nodes and weights on `[-1, 1]` for the
/// weight `(1 - x)^alpha (1 + x)^beta`, sorted ascending by node.
///
/// Requires `alpha > -1`, `beta > -1`, and `1 <= n <= 1024`. The weights sum
/// to the total mass `2^{alpha + beta + 1} B(alpha + 1, beta + 1)`. Setting
/// `alpha = beta = 0` reproduces Gauss-Legendre; `alpha = beta = -0.5`
/// reproduces Gauss-Chebyshev of the first kind.
///
/// Raises `InvalidDegree` for an out-of-range `n`, `InvalidDomain` when
/// `alpha <= -1` or `beta <= -1`, and `NonFiniteValue` for non-finite
/// parameters or an overflowed normalisation.
pub fn gauss_jacobi_rule(
  n : Int,
  alpha : Double,
  beta : Double,
) -> (Array[Double], Array[Double]) raise @types.ApproxError {
  if n < 1 || n > 1024 {
    raise @types.ApproxError::InvalidDegree(n)
  }
  if !@types.is_finite(alpha) || !@types.is_finite(beta) {
    raise @types.ApproxError::NonFiniteValue(
      "gauss_jacobi_rule: alpha and beta must be finite",
    )
  }
  if !(alpha > -1.0) || !(beta > -1.0) {
    raise @types.ApproxError::InvalidDomain(alpha, beta)
  }
  let log_mu = (alpha + beta + 1.0) * @math.ln(2.0) +
    gammaln_lanczos(alpha + 1.0) +
    gammaln_lanczos(beta + 1.0) -
    gammaln_lanczos(alpha + beta + 2.0)
  let mu0 = @math.exp(log_mu)
  if !@types.is_finite(mu0) || !(mu0 > 0.0) {
    raise @types.ApproxError::NonFiniteValue(
      "gauss_jacobi_rule: total weight normalization overflowed",
    )
  }
  let sab = alpha + beta
  let diag : Array[Double] = Array::make(n, 0.0)
  let off : Array[Double] = Array::make(n - 1, 0.0)
  let a_num = beta * beta - alpha * alpha
  diag[0] = if sab == 0.0 {
    (beta - alpha) / (sab + 2.0)
  } else {
    a_num / (sab * (sab + 2.0))
  }
  for k = 1; k < n; k = k + 1 {
    let kd = k.to_double()
    let c = 2.0 * kd + sab
    diag[k] = a_num / (c * (c + 2.0))
  }
  for k = 1; k < n; k = k + 1 {
    let kd = k.to_double()
    let b2 = if k == 1 {
      // Cancellation-free form of b_1^2 (the generic expression has 0/0 at
      // alpha + beta = -1, e.g. Gauss-Chebyshev alpha = beta = -0.5).
      4.0 *
      (1.0 + alpha) *
      (1.0 + beta) /
      ((2.0 + sab) * (2.0 + sab) * (3.0 + sab))
    } else {
      let c = 2.0 * kd + sab
      4.0 *
      kd *
      (kd + alpha) *
      (kd + beta) *
      (kd + sab) /
      (c * c * (c - 1.0) * (c + 1.0))
    }
    if !(b2 > 0.0) || !@types.is_finite(b2) {
      raise @types.ApproxError::NonFiniteValue(
        "gauss_jacobi_rule: invalid recurrence coefficient",
      )
    }
    off[k - 1] = Double::sqrt(b2)
  }
  gauss_rule_from_tridiag(diag, off, mu0)
}

///|
/// Fixed `n`-point Gauss-Jacobi quadrature of
/// `integral_{-1}^{1} (1 - x)^alpha (1 + x)^beta f(x) dx`.
///
/// Raises the same errors as `gauss_jacobi_rule` plus `NonFiniteValue` if `f`
/// produces a non-finite value at a node.
pub fn quad_gauss_jacobi(
  f : (Double) -> Double,
  n : Int,
  alpha : Double,
  beta : Double,
) -> Double raise @types.ApproxError {
  let (nodes, weights) = gauss_jacobi_rule(n, alpha, beta)
  let mut acc = 0.0
  for i = 0; i < n; i = i + 1 {
    let v = f(nodes[i])
    if !@types.is_finite(v) {
      raise @types.ApproxError::NonFiniteValue(
        "quad_gauss_jacobi: integrand produced non-finite value at x=" +
        nodes[i].to_string(),
      )
    }
    acc = acc + weights[i] * v
  }
  acc
}

///|
/// Compute the `n`-point Gauss-Laguerre nodes and weights on `[0, +infinity)`
/// for the weight `exp(-x)`, sorted ascending by node.
///
/// Requires `1 <= n <= 1024`. Weights sum to `1`. Raises `InvalidDegree` for
/// an out-of-range `n`.
pub fn gauss_laguerre_rule(
  n : Int,
) -> (Array[Double], Array[Double]) raise @types.ApproxError {
  if n < 1 || n > 1024 {
    raise @types.ApproxError::InvalidDegree(n)
  }
  let diag : Array[Double] = Array::make(n, 0.0)
  let off : Array[Double] = Array::make(n - 1, 0.0)
  for k = 0; k < n; k = k + 1 {
    diag[k] = 2.0 * k.to_double() + 1.0
  }
  for k = 1; k < n; k = k + 1 {
    off[k - 1] = k.to_double()
  }
  gauss_rule_from_tridiag(diag, off, 1.0)
}

///|
/// Fixed `n`-point Gauss-Laguerre quadrature of
/// `integral_{0}^{+infinity} exp(-x) f(x) dx`.
///
/// Raises `InvalidDegree` for an out-of-range `n` and `NonFiniteValue` if `f`
/// produces a non-finite value at a node.
pub fn quad_gauss_laguerre(
  f : (Double) -> Double,
  n : Int,
) -> Double raise @types.ApproxError {
  let (nodes, weights) = gauss_laguerre_rule(n)
  let mut acc = 0.0
  for i = 0; i < n; i = i + 1 {
    let v = f(nodes[i])
    if !@types.is_finite(v) {
      raise @types.ApproxError::NonFiniteValue(
        "quad_gauss_laguerre: integrand produced non-finite value at x=" +
        nodes[i].to_string(),
      )
    }
    acc = acc + weights[i] * v
  }
  acc
}

///|
/// Compute the `n`-point Gauss-Hermite nodes and weights on
/// `(-infinity, +infinity)` for the weight `exp(-x^2)`, sorted ascending by
/// node.
///
/// Requires `1 <= n <= 1024`. Weights sum to `sqrt(pi)`. Raises
/// `InvalidDegree` for an out-of-range `n`.
pub fn gauss_hermite_rule(
  n : Int,
) -> (Array[Double], Array[Double]) raise @types.ApproxError {
  if n < 1 || n > 1024 {
    raise @types.ApproxError::InvalidDegree(n)
  }
  let diag : Array[Double] = Array::make(n, 0.0)
  let off : Array[Double] = Array::make(n - 1, 0.0)
  for k = 1; k < n; k = k + 1 {
    off[k - 1] = Double::sqrt(0.5 * k.to_double())
  }
  gauss_rule_from_tridiag(diag, off, Double::sqrt(@math.PI))
}

///|
/// Fixed `n`-point Gauss-Hermite quadrature of
/// `integral_{-infinity}^{+infinity} exp(-x^2) f(x) dx`.
///
/// Raises `InvalidDegree` for an out-of-range `n` and `NonFiniteValue` if `f`
/// produces a non-finite value at a node.
pub fn quad_gauss_hermite(
  f : (Double) -> Double,
  n : Int,
) -> Double raise @types.ApproxError {
  let (nodes, weights) = gauss_hermite_rule(n)
  let mut acc = 0.0
  for i = 0; i < n; i = i + 1 {
    let v = f(nodes[i])
    if !@types.is_finite(v) {
      raise @types.ApproxError::NonFiniteValue(
        "quad_gauss_hermite: integrand produced non-finite value at x=" +
        nodes[i].to_string(),
      )
    }
    acc = acc + weights[i] * v
  }
  acc
}
