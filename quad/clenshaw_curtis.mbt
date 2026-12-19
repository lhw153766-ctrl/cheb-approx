// Nested adaptive Clenshaw-Curtis quadrature on Chebyshev-Lobatto nodes.

///|
/// Compute the `n`-point Clenshaw-Curtis nodes and weights on `[-1, 1]`
/// (Waldvogel 2006 / Trefethen 2008). Nodes are returned in decreasing order
/// `x_j = cos(j * pi / (n - 1))`.
pub fn clenshaw_curtis_rule(
  n : Int,
) -> (Array[Double], Array[Double]) raise @types.ApproxError {
  if n < 2 || n > 4097 {
    raise @types.ApproxError::InvalidDegree(n)
  }
  let m = n - 1
  let md = m.to_double()
  let pi = @math.PI
  let nodes : Array[Double] = Array::make(n, 0.0)
  for j = 0; j < n; j = j + 1 {
    nodes[j] = @math.sin(pi * (m - 2 * j).to_double() / (2.0 * md))
  }
  nodes[0] = 1.0
  nodes[m] = -1.0
  if m % 2 == 0 {
    nodes[m / 2] = 0.0
  }
  let weights : Array[Double] = Array::make(n, 0.0)
  let half_m = m / 2
  for j = 0; j < n; j = j + 1 {
    let theta = pi * j.to_double() / md
    let mut sum = 1.0
    for k = 1; k <= half_m; k = k + 1 {
      let denom = (4 * k * k - 1).to_double()
      let b = if 2 * k == m { 1.0 } else { 2.0 }
      sum = sum - b * @math.cos(2.0 * k.to_double() * theta) / denom
    }
    let scale = if j == 0 || j == m { 1.0 / md } else { 2.0 / md }
    weights[j] = scale * sum
  }
  (nodes, weights)
}

///|
/// Apply Clenshaw-Curtis weights to pre-sampled function values on `[-1, 1]`,
/// scaled by half interval length `half`.
fn cc_dot_weights(vals : Array[Double], half : Double) -> Double {
  let n = vals.length()
  let m = n - 1
  let md = m.to_double()
  let pi = @math.PI
  let half_m = m / 2
  let mut total = 0.0
  for j = 0; j < n; j = j + 1 {
    let theta = pi * j.to_double() / md
    let mut sum = 1.0
    for k = 1; k <= half_m; k = k + 1 {
      let denom = (4 * k * k - 1).to_double()
      let b = if 2 * k == m { 1.0 } else { 2.0 }
      sum = sum - b * @math.cos(2.0 * k.to_double() * theta) / denom
    }
    let w = (if j == 0 || j == m { 1.0 / md } else { 2.0 / md }) * sum
    total = total + w * vals[j]
  }
  half * total
}

///|
/// Nested adaptive Clenshaw-Curtis quadrature doubling the Chebyshev-Lobatto
/// grid `m = 8, 16, 32, 64, ...` while reusing all prior function evaluations.
pub fn quad_cc(
  f : (Double) -> Double,
  domain : @types.Domain,
  abs_tol? : Double = 1.0e-11,
  rel_tol? : Double = 1.0e-11,
  max_level? : Int = 8,
) -> QuadResult raise @types.ApproxError {
  @types.check_quad_tols(abs_tol, rel_tol)
  let levels = if max_level < 1 {
    1
  } else if max_level > 10 {
    10
  } else {
    max_level
  }
  let mid = domain.midpoint()
  let half = 0.5 * domain.length()
  let pi = @math.PI
  // Start at m = 8 (9 points).
  let mut m = 8
  let mut vals : Array[Double] = Array::make(m + 1, 0.0)
  for j = 0; j <= m; j = j + 1 {
    let t = @math.sin(pi * (m - 2 * j).to_double() / (2.0 * m.to_double()))
    let x = if j == 0 {
      domain.b
    } else if j == m {
      domain.a
    } else {
      mid + half * t
    }
    let v = f(x)
    if !@types.is_finite(v) {
      raise @types.ApproxError::NonFiniteValue(
        "quad_cc: integrand produced non-finite value at x=" + x.to_string(),
      )
    }
    vals[j] = v
  }
  let mut evals = m + 1
  let mut prev = cc_dot_weights(vals, half)
  let mut last_err = 1.0e300
  for level = 1; level <= levels; level = level + 1 {
    let new_m = m * 2
    let new_vals : Array[Double] = Array::make(new_m + 1, 0.0)
    // Reuse all existing evaluations at even indices.
    for j = 0; j <= m; j = j + 1 {
      new_vals[2 * j] = vals[j]
    }
    // Evaluate only new odd indices.
    let nmd = new_m.to_double()
    for j = 0; j < m; j = j + 1 {
      let odd = 2 * j + 1
      let t = @math.sin(pi * (new_m - 2 * odd).to_double() / (2.0 * nmd))
      let x = mid + half * t
      let v = f(x)
      if !@types.is_finite(v) {
        raise @types.ApproxError::NonFiniteValue(
          "quad_cc: integrand produced non-finite value at x=" + x.to_string(),
        )
      }
      new_vals[odd] = v
    }
    evals = evals + m
    let cur = cc_dot_weights(new_vals, half)
    let err = Double::abs(cur - prev)
    m = new_m
    vals = new_vals
    prev = cur
    last_err = err
    let target = if abs_tol > rel_tol * Double::abs(cur) {
      abs_tol
    } else {
      rel_tol * Double::abs(cur)
    }
    if err <= target {
      return {
        value: cur,
        error_estimate: err,
        evaluations: evals,
        subdivisions: level,
        converged: true,
      }
    }
  }
  let target = if abs_tol > rel_tol * Double::abs(prev) {
    abs_tol
  } else {
    rel_tol * Double::abs(prev)
  }
  {
    value: prev,
    error_estimate: last_err,
    evaluations: evals,
    subdivisions: levels,
    converged: last_err <= target,
  }
}
