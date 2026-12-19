// Closed finite interval `[a, b]` and affine mapping to/from `[-1, 1]`.

///|
/// Closed bounded real interval `[a, b]` with finite `a < b`.
pub(all) struct Domain {
  a : Double
  b : Double
} derive(Debug, Eq)

///|
/// Construct a validated domain `[a, b]`.
pub fn Domain::new(a : Double, b : Double) -> Domain raise ApproxError {
  if !is_finite(a) || !is_finite(b) || !(a < b) {
    raise ApproxError::InvalidDomain(a, b)
  }
  { a, b, }
}

///|
/// Canonical Chebyshev interval `[-1, 1]`.
pub fn Domain::unit() -> Domain {
  { a: -1.0, b: 1.0, }
}

///|
/// Interval length `b - a`.
pub fn Domain::length(self : Domain) -> Double {
  self.b - self.a
}

///|
/// Interval midpoint `(a + b) / 2`.
pub fn Domain::midpoint(self : Domain) -> Double {
  0.5 * (self.a + self.b)
}

///|
/// Map a point `x` in `[a, b]` affinely to `t` in `[-1, 1]`.
pub fn Domain::to_unit(self : Domain, x : Double) -> Double {
  (2.0 * x - (self.a + self.b)) / (self.b - self.a)
}

///|
/// Map a point `t` in `[-1, 1]` affinely to `x` in `[a, b]`.
pub fn Domain::from_unit(self : Domain, t : Double) -> Double {
  0.5 * ((self.b - self.a) * t + (self.a + self.b))
}

///|
/// True if `x` lies in `[a - tol, b + tol]`.
pub fn Domain::contains(self : Domain, x : Double, tol? : Double = 0.0) -> Bool {
  x >= self.a - tol && x <= self.b + tol
}

///|
/// Split `[a, b]` at strictly interior point `mid` into `([a, mid], [mid, b])`.
pub fn Domain::split(
  self : Domain,
  mid : Double,
) -> (Domain, Domain) raise ApproxError {
  if !is_finite(mid) || !(mid > self.a && mid < self.b) {
    raise ApproxError::InvalidDomain(self.a, self.b)
  }
  ({ a: self.a, b: mid, }, { a: mid, b: self.b, })
}

///|
/// True when two domains match within `tol` on both endpoints.
pub fn Domain::approx_eq(
  self : Domain,
  other : Domain,
  tol? : Double = 1.0e-14,
) -> Bool {
  Double::abs(self.a - other.a) <= tol && Double::abs(self.b - other.b) <= tol
}
