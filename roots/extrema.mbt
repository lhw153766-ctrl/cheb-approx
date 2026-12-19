// Global minimum, maximum, and critical points of a `Chebfun`.

///|
/// Global extrema and interior critical points on the function's domain.
pub(all) struct ExtremaResult {
  /// Location of global minimum.
  min_x : Double
  /// Value at global minimum.
  min_val : Double
  /// Location of global maximum.
  max_x : Double
  /// Value at global maximum.
  max_val : Double
  /// Sorted interior critical points (`f'(x) = 0`).
  critical_points : Array[Double]
} derive(Debug)

///|
/// Find global minimum, maximum, and interior critical points of `cf` by
/// finding all real roots of `cf.diff()` and evaluating endpoints.
pub fn find_extrema(
  cf : @cheb.Chebfun,
  tol? : Double = 1.0e-11,
) -> ExtremaResult raise @types.ApproxError {
  let dom = cf.domain()
  let crit = find_roots(cf.diff(), tol~)
  let mut min_x = dom.a
  let mut min_val = cf.eval(dom.a)
  let mut max_x = dom.a
  let mut max_val = min_val
  let vb = cf.eval(dom.b)
  if vb < min_val {
    min_val = vb
    min_x = dom.b
  }
  if vb > max_val {
    max_val = vb
    max_x = dom.b
  }
  for x in crit {
    let v = cf.eval(x)
    if v < min_val {
      min_val = v
      min_x = x
    }
    if v > max_val {
      max_val = v
      max_x = x
    }
  }
  { min_x, min_val, max_x, max_val, critical_points: crit, }
}
