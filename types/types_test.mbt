// Tests for error guards and Domain affine mapping.

///|
test "domain mapping round-trips endpoints and interior points" {
  let d = @types.Domain::new(-2.5, 7.5)
  inspect(d.length(), content="10")
  inspect(d.midpoint(), content="2.5")
  inspect(Double::abs(d.to_unit(-2.5) + 1.0) < 1.0e-15, content="true")
  inspect(Double::abs(d.to_unit(7.5) - 1.0) < 1.0e-15, content="true")
  inspect(Double::abs(d.to_unit(2.5)) < 1.0e-15, content="true")
  for k = 0; k <= 10; k = k + 1 {
    let x = -2.5 + k.to_double()
    let t = d.to_unit(x)
    let back = d.from_unit(t)
    inspect(Double::abs(back - x) < 1.0e-14, content="true")
  }
  let (left, right) = d.split(0.0)
  inspect(left.a, content="-2.5")
  inspect(left.b, content="0")
  inspect(right.a, content="0")
  inspect(right.b, content="7.5")
}

///|
test "domain and tolerance validation reject bad inputs" {
  let bad1 = try {
    let _ = @types.Domain::new(2.0, 1.0)
    false
  } catch {
    @types.ApproxError::InvalidDomain(_, _) => true
    _ => false
  }
  inspect(bad1, content="true")
  let bad2 = try {
    let _ = @types.Domain::new(0.0, 0.0)
    false
  } catch {
    @types.ApproxError::InvalidDomain(_, _) => true
    _ => false
  }
  inspect(bad2, content="true")
  let bad3 = try {
    let _ = @types.Domain::new(0.0 / 0.0, 1.0)
    false
  } catch {
    @types.ApproxError::InvalidDomain(_, _) => true
    _ => false
  }
  inspect(bad3, content="true")
  let bad_tol = try {
    @types.check_quad_tols(0.0, 0.0)
    false
  } catch {
    @types.ApproxError::InvalidTolerance(_) => true
    _ => false
  }
  inspect(bad_tol, content="true")
  inspect(@types.is_finite(1.5), content="true")
  inspect(@types.is_finite(1.0 / 0.0), content="false")
  inspect(@types.is_finite(0.0 / 0.0), content="false")
  inspect(Double::abs(@types.hypot(3.0, 4.0) - 5.0) < 1.0e-15, content="true")
}
