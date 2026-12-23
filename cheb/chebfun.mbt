// Adaptive Chebyshev series representation (`Chebfun`) on a closed interval.

///|
/// A smooth real-valued function represented by its Chebyshev expansion
/// `sum_{k=0}^{d} coeffs[k] T_k(t)` where `t = domain.to_unit(x)` lies in `[-1, 1]`.
pub struct Chebfun {
  coeffs : Array[Double]
  domain : @types.Domain
} derive(Debug)

///|
/// Return the number of significant Chebyshev coefficients using a variant of
/// the Aurentz & Trefethen (2017) `standardChop` envelope rule.
///
/// Returns `coeffs.length()` if the tail has not settled below `tol`.
pub fn standard_chop(coeffs : Array[Double], tol : Double) -> Int {
  let n = coeffs.length()
  if n == 0 {
    return 0
  }
  // Step 1: Build monotonically non-increasing backward envelope.
  let env : Array[Double] = Array::make(n, 0.0)
  let mut best = 0.0
  for j = n - 1; j >= 0; j = j - 1 {
    let a = Double::abs(coeffs[j])
    if a > best {
      best = a
    }
    env[j] = best
  }
  if best == 0.0 {
    return 1
  }
  for j = 0; j < n; j = j + 1 {
    env[j] = env[j] / best
  }
  if n < 17 {
    // For short series, simply strip trailing coefficients <= tol.
    let mut last = n - 1
    while last > 0 && env[last] <= tol {
      last = last - 1
    }
    return last + 1
  }
  // Step 2: Check for a plateau at or below `tol`.
  let ln_tol = @math.ln(tol)
  let mut plateau_point = -1
  for j = 1; j < n; j = j + 1 {
    let j2 = (1.25 * j.to_double() + 5.0).to_int()
    if j2 >= n {
      break
    }
    let e1 = env[j]
    if e1 == 0.0 {
      plateau_point = j
      break
    }
    let e2 = env[j2]
    let r = 3.0 * (1.0 - @math.ln(e1) / ln_tol)
    if e2 > r * e1 {
      plateau_point = j
      break
    }
  }
  if plateau_point < 0 {
    return n
  }
  // Step 3: Only accept the chop if the envelope actually reached `tol`.
  let level = env[plateau_point]
  if level > 2.0 * tol {
    return n
  }
  let mut cutoff = plateau_point
  while cutoff > 0 && env[cutoff - 1] <= tol {
    cutoff = cutoff - 1
  }
  if cutoff < 1 {
    1
  } else {
    cutoff + 1
  }
}

///|
/// Trim trailing coefficients with magnitude `<= abs_tol`, keeping at least 1.
pub fn trim_coeffs(coeffs : Array[Double], abs_tol : Double) -> Array[Double] {
  let mut last = coeffs.length() - 1
  while last > 0 && Double::abs(coeffs[last]) <= abs_tol {
    last = last - 1
  }
  let out : Array[Double] = Array::make(last + 1, 0.0)
  for i = 0; i <= last; i = i + 1 {
    out[i] = coeffs[i]
  }
  out
}

///|
/// Adaptively construct a `Chebfun` approximating `f` on `domain`.
///
/// Doubles the Chebyshev-Lobatto grid size `m = 16, 32, 64, ...` until
/// `standard_chop` confirms convergence to relative tolerance `tol` or
/// `max_degree` is reached. Raises `NonFiniteValue` if `f` produces NaN/Inf.
pub fn Chebfun::new(
  f : (Double) -> Double,
  domain? : @types.Domain = @types.Domain::unit(),
  tol? : Double = 1.0e-13,
  max_degree? : Int = 4096,
) -> Chebfun raise @types.ApproxError {
  @types.check_tol(tol, "Chebfun::new")
  if max_degree < 1 || max_degree > @types.MAX_DEGREE {
    raise @types.ApproxError::InvalidDegree(max_degree)
  }
  let mut m = 16
  if m > max_degree {
    m = max_degree
  }
  let mut last_coeffs : Array[Double] = [0.0]
  while true {
    let n = m + 1
    let pts = cheb_points_on(n, domain)
    let vals : Array[Double] = Array::make(n, 0.0)
    for j = 0; j < n; j = j + 1 {
      let v = f(pts[j])
      if !@types.is_finite(v) {
        raise @types.ApproxError::NonFiniteValue(
          "Chebfun::new: f produced non-finite value at x=" + pts[j].to_string(),
        )
      }
      vals[j] = v
    }
    let coeffs = vals_to_coeffs(vals)
    last_coeffs = coeffs
    let chop = standard_chop(coeffs, tol)
    if chop < n {
      let trimmed : Array[Double] = Array::make(chop, 0.0)
      for k = 0; k < chop; k = k + 1 {
        trimmed[k] = coeffs[k]
      }
      return { coeffs: trimmed, domain, }
    }
    if m >= max_degree {
      break
    }
    let next_m = m * 2
    m = if next_m > max_degree { max_degree } else { next_m }
  }
  let scale = @types.max_abs(last_coeffs)
  { coeffs: trim_coeffs(last_coeffs, tol * scale), domain, }
}

///|
/// Build a `Chebfun` directly from Chebyshev coefficients on `domain`.
pub fn Chebfun::from_coeffs(
  coeffs : Array[Double],
  domain? : @types.Domain = @types.Domain::unit(),
) -> Chebfun raise @types.ApproxError {
  if coeffs.length() == 0 {
    raise @types.ApproxError::InvalidDegree(0)
  }
  for c in coeffs {
    if !@types.is_finite(c) {
      raise @types.ApproxError::NonFiniteValue(
        "Chebfun::from_coeffs: non-finite coefficient",
      )
    }
  }
  { coeffs: coeffs.copy(), domain, }
}

///|
/// Constant function `f(x) = value` on `domain`.
pub fn Chebfun::constant(
  value : Double,
  domain? : @types.Domain = @types.Domain::unit(),
) -> Chebfun raise @types.ApproxError {
  if !@types.is_finite(value) {
    raise @types.ApproxError::NonFiniteValue(
      "Chebfun::constant: value is not finite",
    )
  }
  { coeffs: [value], domain, }
}

///|
/// Identity function `f(x) = x` on `domain`.
pub fn Chebfun::identity(
  domain? : @types.Domain = @types.Domain::unit(),
) -> Chebfun {
  let mid = domain.midpoint()
  let half = 0.5 * domain.length()
  { coeffs: [mid, half], domain, }
}

///|
/// Polynomial degree (`coeffs.length() - 1`).
pub fn Chebfun::degree(self : Chebfun) -> Int {
  self.coeffs.length() - 1
}

///|
/// Copy of the Chebyshev coefficient array.
pub fn Chebfun::coeffs(self : Chebfun) -> Array[Double] {
  self.coeffs.copy()
}

///|
/// Approximation domain.
pub fn Chebfun::domain(self : Chebfun) -> @types.Domain {
  self.domain
}

///|
/// Evaluate the `Chebfun` at `x` using Clenshaw recurrence.
pub fn Chebfun::eval(self : Chebfun, x : Double) -> Double {
  clenshaw_eval(self.coeffs, self.domain.to_unit(x))
}

///|
/// Evaluate the `Chebfun` at every point in `xs`.
pub fn Chebfun::eval_batch(self : Chebfun, xs : Array[Double]) -> Array[Double] {
  let out : Array[Double] = Array::make(xs.length(), 0.0)
  for i = 0; i < xs.length(); i = i + 1 {
    out[i] = self.eval(xs[i])
  }
  out
}

///|
/// Estimate the infinity norm `max_{x in domain} |f(x)|` by sampling on a
/// dense Chebyshev grid.
pub fn Chebfun::norm_inf(self : Chebfun) -> Double raise @types.ApproxError {
  let n = if self.coeffs.length() * 2 + 17 < 65 {
    65
  } else {
    self.coeffs.length() * 2 + 17
  }
  let n_clamped = if n > @types.MAX_DEGREE + 1 {
    @types.MAX_DEGREE + 1
  } else {
    n
  }
  // Avoid O(deg^2) work on very high-degree coefficient arrays whose tail is
  // exact zeros; trimming trailing zeros does not change Clenshaw values.
  let eval_coeffs = if self.coeffs.length() > 4096 {
    trim_coeffs(self.coeffs, 0.0)
  } else {
    self.coeffs
  }
  let pts = cheb_points(n_clamped)
  let mut best = 0.0
  for t in pts {
    let v = Double::abs(clenshaw_eval(eval_coeffs, t))
    if v > best {
      best = v
    }
  }
  best
}

///|
/// Exact L2 inner product `integral_a^b f(x) g(x) dx`.
pub fn Chebfun::inner_product(
  self : Chebfun,
  other : Chebfun,
) -> Double raise @types.ApproxError {
  self.mul(other).definite_integral()
}

///|
/// Exact L2 norm `sqrt(integral_a^b f(x)^2 dx)`.
pub fn Chebfun::norm2(self : Chebfun) -> Double raise @types.ApproxError {
  let sq = self.inner_product(self)
  if sq <= 0.0 {
    0.0
  } else {
    Double::sqrt(sq)
  }
}
