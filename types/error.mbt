// Shared error types, numeric limits, and finiteness guards.

///|
/// Maximum Chebyshev polynomial degree permitted by adaptive constructors.
pub const MAX_DEGREE : Int = 65536

///|
/// Maximum number of adaptive quadrature subintervals.
pub const MAX_SUBINTERVALS : Int = 4096

///|
/// Errors raised during approximation, quadrature, rootfinding, or BVP solves.
pub(all) suberror ApproxError {
  /// Domain endpoints were non-finite or not strictly ordered (`a >= b`).
  InvalidDomain(Double, Double)
  /// A sampled function value, coefficient, or input was NaN or infinite.
  NonFiniteValue(String)
  /// Requested polynomial degree or node count was out of valid bounds.
  InvalidDegree(Int)
  /// Requested tolerance was non-positive or non-finite.
  InvalidTolerance(Double)
  /// Adaptive routine hit its evaluation or subdivision limit.
  MaxEvaluationsExceeded(Int, Double)
  /// Iterative algorithm failed to converge within its budget.
  NotConverged(String)
  /// A linear system or operator was singular.
  SingularSystem(String)
  /// Input arrays or arguments had incompatible lengths.
  DimensionMismatch(String)
  /// Division encountered a zero or near-zero denominator on the domain.
  DivisionByZero(String)
} derive(Debug, Eq)

///|
/// True when `x` is neither NaN nor infinite.
pub fn is_finite(x : Double) -> Bool {
  !x.is_nan() && !x.is_inf()
}

///|
/// Return the infinity norm (maximum absolute value) of a slice.
pub fn max_abs(xs : Array[Double]) -> Double {
  let mut best = 0.0
  for x in xs {
    let a = Double::abs(x)
    if a > best {
      best = a
    }
  }
  best
}

///|
/// Stable Euclidean length of `(a, b)`.
pub fn hypot(a : Double, b : Double) -> Double {
  let aa = Double::abs(a)
  let bb = Double::abs(b)
  if aa.is_nan() || bb.is_nan() {
    return 0.0 / 0.0
  }
  if aa.is_inf() || bb.is_inf() {
    return @double.infinity
  }
  if aa == 0.0 {
    return bb
  }
  if bb == 0.0 {
    return aa
  }
  let (hi, lo) = if aa > bb { (aa, bb) } else { (bb, aa) }
  let t = lo / hi
  hi * Double::sqrt(1.0 + t * t)
}

///|
/// Validate a positive finite tolerance.
pub fn check_tol(tol : Double, ctx : String) -> Unit raise ApproxError {
  if !(tol > 0.0) || !is_finite(tol) {
    raise ApproxError::InvalidTolerance(tol)
  }
  let _ = ctx
}

///|
/// Validate a non-negative finite tolerance (allows zero when the companion
/// relative or absolute tolerance is positive).
pub fn check_quad_tols(
  abs_tol : Double,
  rel_tol : Double,
) -> Unit raise ApproxError {
  if !(abs_tol >= 0.0) || !is_finite(abs_tol) {
    raise ApproxError::InvalidTolerance(abs_tol)
  }
  if !(rel_tol >= 0.0) || !is_finite(rel_tol) {
    raise ApproxError::InvalidTolerance(rel_tol)
  }
  if abs_tol == 0.0 && rel_tol == 0.0 {
    raise ApproxError::InvalidTolerance(0.0)
  }
}
