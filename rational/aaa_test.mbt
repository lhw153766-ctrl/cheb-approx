// Tests for AAA rational approximation, Jacobi SVD, and real pole detection.

///|
test "aaa recovers exact rational function and detects poles outside sample domain" {
  // Sample f(x) = (x^2 + 1) / (x^2 - 4) strictly on [-1, 1] (away from poles +-2).
  let f = fn(x : Double) -> Double { (x * x + 1.0) / (x * x - 4.0) }
  let d_sample = @types.Domain::unit()
  let r = @rational.aaa_function(f, d_sample, n_samples=100, tol=1.0e-12)
  inspect(r.degree() <= 4, content="true")
  inspect(r.max_error() < 1.0e-12, content="true")
  // Verify exactness on held-out points.
  for i = 0; i <= 20; i = i + 1 {
    let x = -0.95 + 0.095 * i.to_double()
    inspect(Double::abs(r.eval(x) - f(x)) < 1.0e-11, content="true")
  }
  // Analytic continuation detects real poles at -2 and +2.
  let poles = r.real_poles(@types.Domain::new(-3.0, 3.0))
  inspect(poles.length(), content="2")
  inspect(Double::abs(poles[0] + 2.0) < 1.0e-8, content="true")
  inspect(Double::abs(poles[1] - 2.0) < 1.0e-8, content="true")
}

///|
test "aaa approximates sharp Runge peak with only a handful of terms" {
  let f = fn(x : Double) -> Double { 1.0 / (1.0 + 1000.0 * x * x) }
  let r = @rational.aaa_function(
    f,
    @types.Domain::unit(),
    n_samples=250,
    tol=1.0e-12,
  )
  inspect(r.degree() <= 6, content="true")
  inspect(r.max_error() < 1.0e-11, content="true")
  // Verify accurate evaluation near the narrow spike and wings.
  let test_xs = [-0.9, -0.3, -0.05, -0.01, 0.0, 0.015, 0.07, 0.4, 0.95]
  for x in test_xs {
    inspect(Double::abs(r.eval(x) - f(x)) < 1.0e-11, content="true")
  }
}

///|
test "aaa approximates non-smooth |x| accurately with low rational degree" {
  // Cluster sample points geometrically near the corner x = 0 (Newman 1964).
  let z : Array[Double] = [0.0]
  let fz : Array[Double] = [0.0]
  let mut t = 1.0
  for _i = 0; _i < 120; _i = _i + 1 {
    z.push(t)
    fz.push(t)
    z.push(-t)
    fz.push(t)
    t = t * 0.88
  }
  let r = @rational.aaa(z, fz, tol=1.0e-6, max_terms=40)
  inspect(r.max_error() < 1.0e-5, content="true")
  let xs = [-0.8, -0.25, -0.05, -0.001, 0.0, 0.001, 0.05, 0.25, 0.8]
  for x in xs {
    inspect(Double::abs(r.eval(x) - Double::abs(x)) < 1.0e-4, content="true")
  }
}

///|
test "aaa rejects invalid inputs" {
  let bad = try {
    let _ = @rational.aaa([0.0], [1.0])
    false
  } catch {
    @types.ApproxError::DimensionMismatch(_) => true
    _ => false
  }
  inspect(bad, content="true")
  let non_fin = try {
    let _ = @rational.aaa([0.0, 1.0], [1.0, 0.0 / 0.0])
    false
  } catch {
    @types.ApproxError::NonFiniteValue(_) => true
    _ => false
  }
  inspect(non_fin, content="true")
}
