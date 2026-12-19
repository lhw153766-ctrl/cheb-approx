// Spectral differentiation, indefinite integration, and Clenshaw-Curtis
// definite integration on Chebyshev series.

///|
/// First derivative `f'` computed directly from Chebyshev coefficients in O(n).
pub fn Chebfun::diff(self : Chebfun) -> Chebfun {
  let c = self.coeffs
  let n = c.length()
  if n <= 1 {
    return { coeffs: [0.0], domain: self.domain, }
  }
  let m = n - 1
  let d : Array[Double] = Array::make(m, 0.0)
  let scale = 2.0 / self.domain.length()
  // Recurrence on [-1, 1]: d[k-1] = d[k+1] + 2 * k * c[k], with d[0] halved.
  let mut dp1 = 0.0
  let mut dp2 = 0.0
  for k = m; k >= 1; k = k - 1 {
    let cur = dp2 + 2.0 * k.to_double() * c[k]
    d[k - 1] = cur
    dp2 = dp1
    dp1 = cur
  }
  d[0] = 0.5 * d[0]
  for k = 0; k < m; k = k + 1 {
    d[k] = d[k] * scale
  }
  { coeffs: d, domain: self.domain, }
}

///|
/// Higher-order derivative `f^{(order)}`.
pub fn Chebfun::diff_n(
  self : Chebfun,
  order : Int,
) -> Chebfun raise @types.ApproxError {
  if order < 0 {
    raise @types.ApproxError::InvalidDegree(order)
  }
  let mut cur = self
  for _i = 0; _i < order; _i = _i + 1 {
    cur = cur.diff()
  }
  cur
}

///|
/// Exact antiderivative `F(x) = integral_a^x f(s) ds` satisfying `F(a) = 0`.
pub fn Chebfun::cumsum(self : Chebfun) -> Chebfun {
  let c = self.coeffs
  let n = c.length()
  let out_len = n + 1
  let out : Array[Double] = Array::make(out_len, 0.0)
  let half_len = 0.5 * self.domain.length()
  // On [-1, 1]:
  //   C_1 = c_0 - c_2 / 2
  //   C_k = (c_{k-1} - c_{k+1}) / (2 k)   for k >= 2
  let c2 = if n > 2 { c[2] } else { 0.0 }
  out[1] = (c[0] - 0.5 * c2) * half_len
  for k = 2; k <= n; k = k + 1 {
    let cm = c[k - 1]
    let cp = if k + 1 < n { c[k + 1] } else { 0.0 }
    out[k] = (cm - cp) / (2.0 * k.to_double()) * half_len
  }
  // Choose C_0 so F(a) = F(-1) = sum_k (-1)^k C_k = 0.
  let mut sum_at_left = 0.0
  for k = 1; k < out_len; k = k + 1 {
    let sign = if k % 2 == 0 { 1.0 } else { -1.0 }
    sum_at_left = sum_at_left + sign * out[k]
  }
  out[0] = -sum_at_left
  let scale = @types.max_abs(out)
  { coeffs: trim_coeffs(out, 1.0e-15 * scale), domain: self.domain, }
}

///|
/// Exact definite integral `integral_a^b f(x) dx` via Clenshaw-Curtis weights
/// applied directly to the Chebyshev series coefficients.
pub fn Chebfun::definite_integral(self : Chebfun) -> Double {
  let c = self.coeffs
  let mut acc = 0.0
  let mut k = 0
  while k < c.length() {
    let kd = k.to_double()
    acc = acc + 2.0 * c[k] / (1.0 - kd * kd)
    k = k + 2
  }
  acc * 0.5 * self.domain.length()
}
