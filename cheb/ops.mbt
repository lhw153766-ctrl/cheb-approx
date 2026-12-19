// Function algebra on `Chebfun` representations.

///|
fn check_same_domain(
  a : Chebfun,
  b : Chebfun,
  op : String,
) -> Unit raise @types.ApproxError {
  if !a.domain.approx_eq(b.domain) {
    raise @types.ApproxError::DimensionMismatch(op + ": domains do not match")
  }
}

///|
/// Pointwise sum `f + g` on matching domains.
pub fn Chebfun::add(
  self : Chebfun,
  other : Chebfun,
) -> Chebfun raise @types.ApproxError {
  check_same_domain(self, other, "Chebfun::add")
  let n1 = self.coeffs.length()
  let n2 = other.coeffs.length()
  let n = if n1 > n2 { n1 } else { n2 }
  let out : Array[Double] = Array::make(n, 0.0)
  for i = 0; i < n1; i = i + 1 {
    out[i] = out[i] + self.coeffs[i]
  }
  for i = 0; i < n2; i = i + 1 {
    out[i] = out[i] + other.coeffs[i]
  }
  let scale = @types.max_abs(out)
  { coeffs: trim_coeffs(out, 1.0e-15 * scale), domain: self.domain, }
}

///|
/// Pointwise difference `f - g` on matching domains.
pub fn Chebfun::sub(
  self : Chebfun,
  other : Chebfun,
) -> Chebfun raise @types.ApproxError {
  check_same_domain(self, other, "Chebfun::sub")
  let n1 = self.coeffs.length()
  let n2 = other.coeffs.length()
  let n = if n1 > n2 { n1 } else { n2 }
  let out : Array[Double] = Array::make(n, 0.0)
  for i = 0; i < n1; i = i + 1 {
    out[i] = out[i] + self.coeffs[i]
  }
  for i = 0; i < n2; i = i + 1 {
    out[i] = out[i] - other.coeffs[i]
  }
  let scale = @types.max_abs(out)
  { coeffs: trim_coeffs(out, 1.0e-15 * scale), domain: self.domain, }
}

///|
/// Scalar multiplication `alpha * f`.
pub fn Chebfun::scale(
  self : Chebfun,
  alpha : Double,
) -> Chebfun raise @types.ApproxError {
  if !@types.is_finite(alpha) {
    raise @types.ApproxError::NonFiniteValue(
      "Chebfun::scale: scalar is not finite",
    )
  }
  if alpha == 0.0 {
    return { coeffs: [0.0], domain: self.domain, }
  }
  let out : Array[Double] = Array::makei(self.coeffs.length(), i => {
    self.coeffs[i] * alpha
  })
  { coeffs: out, domain: self.domain, }
}

///|
/// Negation `-f`.
pub fn Chebfun::neg(self : Chebfun) -> Chebfun {
  let out : Array[Double] = Array::makei(self.coeffs.length(), i => {
    -self.coeffs[i]
  })
  { coeffs: out, domain: self.domain, }
}

///|
/// Exact product `f * g` using the Chebyshev identity
/// `T_j(t) T_k(t) = 0.5 * (T_{j+k}(t) + T_{|j-k|}(t))`.
pub fn Chebfun::mul(
  self : Chebfun,
  other : Chebfun,
) -> Chebfun raise @types.ApproxError {
  check_same_domain(self, other, "Chebfun::mul")
  let a = self.coeffs
  let b = other.coeffs
  let out_len = a.length() + b.length() - 1
  if out_len > @types.MAX_DEGREE + 1 {
    raise @types.ApproxError::InvalidDegree(out_len)
  }
  let out : Array[Double] = Array::make(out_len, 0.0)
  for j = 0; j < a.length(); j = j + 1 {
    let aj = a[j]
    if aj == 0.0 {
      continue
    }
    for k = 0; k < b.length(); k = k + 1 {
      let bk = b[k]
      if bk == 0.0 {
        continue
      }
      let prod = 0.5 * aj * bk
      out[j + k] = out[j + k] + prod
      let diff = if j >= k { j - k } else { k - j }
      out[diff] = out[diff] + prod
    }
  }
  let scale = @types.max_abs(out)
  { coeffs: trim_coeffs(out, 1.0e-15 * scale), domain: self.domain, }
}

///|
/// Pointwise quotient `f / g`, raising `DivisionByZero` if `g` crosses zero
/// or falls below `zero_tol` on the domain.
pub fn Chebfun::div(
  self : Chebfun,
  other : Chebfun,
  tol? : Double = 1.0e-13,
  zero_tol? : Double = 1.0e-12,
  max_degree? : Int = 4096,
) -> Chebfun raise @types.ApproxError {
  check_same_domain(self, other, "Chebfun::div")
  let g_norm = other.norm_inf()
  if g_norm <= zero_tol {
    raise @types.ApproxError::DivisionByZero(
      "Chebfun::div: denominator is identically zero within tolerance",
    )
  }
  // Check for exact near-zeros and sign changes across a dense Chebyshev grid.
  let probe_n = if other.coeffs.length() * 2 + 17 < 129 {
    129
  } else {
    other.coeffs.length() * 2 + 17
  }
  let probe_clamped = if probe_n > @types.MAX_DEGREE + 1 {
    @types.MAX_DEGREE + 1
  } else {
    probe_n
  }
  let probe_pts = cheb_points_on(probe_clamped, self.domain)
  let mut prev_val = other.eval(probe_pts[0])
  if Double::abs(prev_val) <= zero_tol * g_norm {
    raise @types.ApproxError::DivisionByZero(
      "Chebfun::div: denominator vanishes on the domain",
    )
  }
  for j = 1; j < probe_pts.length(); j = j + 1 {
    let cur = other.eval(probe_pts[j])
    if Double::abs(cur) <= zero_tol * g_norm ||
      (prev_val < 0.0 && cur > 0.0) ||
      (prev_val > 0.0 && cur < 0.0) {
      raise @types.ApproxError::DivisionByZero(
        "Chebfun::div: denominator vanishes or crosses zero on the domain",
      )
    }
    prev_val = cur
  }
  Chebfun::new(
    x => {
      let den = other.eval(x)
      if Double::abs(den) <= zero_tol * g_norm {
        // Signal non-finite to abort sampling cleanly; checked below.
        0.0 / 0.0
      } else {
        self.eval(x) / den
      }
    },
    domain=self.domain,
    tol~,
    max_degree~,
  ) catch {
    @types.ApproxError::NonFiniteValue(_) =>
      raise @types.ApproxError::DivisionByZero(
        "Chebfun::div: denominator vanishes on the domain",
      )
    e => raise e
  }
}

///|
/// Map a scalar function `g` over a `Chebfun`: `x -> g(self(x))`.
pub fn Chebfun::map(
  self : Chebfun,
  g : (Double) -> Double,
  tol? : Double = 1.0e-13,
  max_degree? : Int = 4096,
) -> Chebfun raise @types.ApproxError {
  Chebfun::new(x => g(self.eval(x)), domain=self.domain, tol~, max_degree~)
}

///|
/// Function composition `outer(inner(x))` on `inner.domain()`.
pub fn Chebfun::compose(
  outer : Chebfun,
  inner : Chebfun,
  tol? : Double = 1.0e-13,
  max_degree? : Int = 4096,
) -> Chebfun raise @types.ApproxError {
  let dom = outer.domain
  let inner_dom = inner.domain
  // Sample inner range to verify it fits inside outer's domain.
  let pts = cheb_points_on(65, inner_dom)
  for x in pts {
    let y = inner.eval(x)
    if !dom.contains(y, tol=1.0e-12 * dom.length()) {
      raise @types.ApproxError::InvalidDomain(y, y)
    }
  }
  Chebfun::new(
    x => outer.eval(inner.eval(x)),
    domain=inner_dom,
    tol~,
    max_degree~,
  )
}
