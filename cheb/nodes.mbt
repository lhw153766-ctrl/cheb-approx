// Second-kind Chebyshev-Lobatto nodes and barycentric interpolation weights.
//
// Convention (Trefethen, "Approximation Theory and Approximation Practice"):
//   x_j = cos(j * pi / (n - 1)),  j = 0..n-1
// ordered monotonically decreasing from +1 to -1, with exact symmetry
// x_{n-1-j} = -x_j and x_{(n-1)/2} = 0.0 for odd n.

///|
/// Generate `n` Chebyshev-Lobatto nodes on `[-1, 1]` in decreasing order.
pub fn cheb_points(n : Int) -> Array[Double] raise @types.ApproxError {
  if n < 1 || n > @types.MAX_DEGREE + 1 {
    raise @types.ApproxError::InvalidDegree(n)
  }
  if n == 1 {
    return [0.0]
  }
  let m = n - 1
  let pts : Array[Double] = Array::make(n, 0.0)
  // Compute symmetric half using sin for superior accuracy near endpoints.
  let pi = @math.PI
  let md = m.to_double()
  for j = 0; j < n; j = j + 1 {
    pts[j] = @math.sin(pi * (m - 2 * j).to_double() / (2.0 * md))
  }
  pts[0] = 1.0
  pts[m] = -1.0
  if m % 2 == 0 {
    pts[m / 2] = 0.0
  }
  pts
}

///|
/// Generate `n` Chebyshev-Lobatto nodes mapped affinely onto `domain`.
pub fn cheb_points_on(
  n : Int,
  domain : @types.Domain,
) -> Array[Double] raise @types.ApproxError {
  if n < 1 || n > @types.MAX_DEGREE + 1 {
    raise @types.ApproxError::InvalidDegree(n)
  }
  if n == 1 {
    return [domain.from_unit(0.0)]
  }
  let m = n - 1
  let out : Array[Double] = Array::make(n, 0.0)
  let pi = @math.PI
  let md = m.to_double()
  for j = 0; j < n; j = j + 1 {
    let t = @math.sin(pi * (m - 2 * j).to_double() / (2.0 * md))
    out[j] = domain.from_unit(t)
  }
  out[0] = domain.from_unit(1.0)
  out[m] = domain.from_unit(-1.0)
  if m % 2 == 0 {
    out[m / 2] = domain.from_unit(0.0)
  }
  out
}

///|
/// Barycentric interpolation weights for `n` Chebyshev-Lobatto nodes:
/// `w_j = (-1)^j * delta_j` where `delta_0 = delta_{n-1} = 1/2`, else `1`.
pub fn cheb_barycentric_weights(
  n : Int,
) -> Array[Double] raise @types.ApproxError {
  if n < 1 || n > @types.MAX_DEGREE + 1 {
    raise @types.ApproxError::InvalidDegree(n)
  }
  if n == 1 {
    return [1.0]
  }
  let w : Array[Double] = Array::make(n, 0.0)
  for j = 0; j < n; j = j + 1 {
    w[j] = if j % 2 == 0 { 1.0 } else { -1.0 }
  }
  w[0] = 0.5 * w[0]
  w[n - 1] = 0.5 * w[n - 1]
  w
}

///|
/// Evaluate a barycentric interpolant at `x`, handling exact node hits without
/// division by zero.
pub fn barycentric_eval(
  nodes : Array[Double],
  values : Array[Double],
  weights : Array[Double],
  x : Double,
) -> Double raise @types.ApproxError {
  let n = nodes.length()
  if n == 0 || values.length() != n || weights.length() != n {
    raise @types.ApproxError::DimensionMismatch(
      "barycentric_eval: nodes, values, and weights must share a non-zero length",
    )
  }
  if !@types.is_finite(x) {
    raise @types.ApproxError::NonFiniteValue(
      "barycentric_eval: x is not finite",
    )
  }
  let mut num = 0.0
  let mut den = 0.0
  for j = 0; j < n; j = j + 1 {
    let diff = x - nodes[j]
    if diff == 0.0 {
      return values[j]
    }
    let term = weights[j] / diff
    num = num + term * values[j]
    den = den + term
  }
  let res = num / den
  if !@types.is_finite(res) {
    raise @types.ApproxError::NonFiniteValue(
      "barycentric_eval: evaluation overflowed",
    )
  }
  res
}
