// Tests for piecewise Chebyshev approximation (`PiecewiseChebfun`).

///|
test "from_breaks builds validated pieces, evaluates, and copies breaks" {
  let f = fn(x : Double) -> Double {
    if x < 0.25 {
      x * x
    } else {
      @math.sin(x)
    }
  }
  let b : Array[Double] = [-1.0, 0.25, 1.0]
  let pf = @cheb.PiecewiseChebfun::from_breaks(f, b, tol=1.0e-13)
  inspect(pf.num_pieces(), content="2")
  let dom = pf.domain()
  inspect(dom.a == -1.0 && dom.b == 1.0, content="true")
  let br = pf.breaks()
  inspect(br.length(), content="3")
  inspect(br[0] == -1.0 && br[1] == 0.25 && br[2] == 1.0, content="true")
  for i = 0; i <= 20; i = i + 1 {
    let x = -1.0 + 0.1 * i.to_double()
    inspect(Double::abs(pf.eval(x) - f(x)) < 1.0e-11, content="true")
  }
  let p0 = pf.piece(0)
  inspect(p0.domain().a == -1.0 && p0.domain().b == 0.25, content="true")
  let p1 = pf.piece(1)
  inspect(p1.domain().a == 0.25 && p1.domain().b == 1.0, content="true")
  // Piece index out of range raises InvalidDegree.
  let oob = try {
    let _ = pf.piece(5)
    false
  } catch {
    @types.ApproxError::InvalidDegree(_) => true
    _ => false
  }
  inspect(oob, content="true")
  // Mutating the returned breaks copy does not affect the approximation.
  let br2 = pf.breaks()
  br2[1] = 7.0
  inspect(pf.breaks()[1] == 0.25, content="true")
}

///|
test "from_breaks rejects invalid breaks, tolerances, and degrees" {
  let f = fn(x : Double) -> Double { x }
  let e_short = try {
    let _ = @cheb.PiecewiseChebfun::from_breaks(f, [0.0])
    false
  } catch {
    @types.ApproxError::InvalidDegree(_) => true
    _ => false
  }
  inspect(e_short, content="true")
  let e_equal = try {
    let _ = @cheb.PiecewiseChebfun::from_breaks(f, [0.0, 1.0, 1.0])
    false
  } catch {
    @types.ApproxError::InvalidDomain(_, _) => true
    _ => false
  }
  inspect(e_equal, content="true")
  let e_order = try {
    let _ = @cheb.PiecewiseChebfun::from_breaks(f, [0.0, 2.0, 1.0])
    false
  } catch {
    @types.ApproxError::InvalidDomain(_, _) => true
    _ => false
  }
  inspect(e_order, content="true")
  let e_nan = try {
    let _ = @cheb.PiecewiseChebfun::from_breaks(f, [0.0, 0.0 / 0.0, 1.0])
    false
  } catch {
    @types.ApproxError::InvalidDomain(_, _) => true
    _ => false
  }
  inspect(e_nan, content="true")
  let e_tol = try {
    let _ = @cheb.PiecewiseChebfun::from_breaks(f, [0.0, 1.0], tol=0.0)
    false
  } catch {
    @types.ApproxError::InvalidTolerance(_) => true
    _ => false
  }
  inspect(e_tol, content="true")
  let e_deg = try {
    let _ = @cheb.PiecewiseChebfun::from_breaks(f, [0.0, 1.0], max_degree=0)
    false
  } catch {
    @types.ApproxError::InvalidDegree(_) => true
    _ => false
  }
  inspect(e_deg, content="true")
}

///|
test "diff, cumsum, definite_integral, and scale are consistent" {
  let f = fn(x : Double) -> Double {
    if x < 0.0 {
      x * x * x
    } else {
      @math.sin(x)
    }
  }
  let pf = @cheb.PiecewiseChebfun::from_breaks(f, [-1.0, 0.0, 1.0], tol=1.0e-13)
  let df = pf.diff()
  inspect(df.num_pieces(), content="2")
  let xd = [-0.7, -0.2, 0.4, 0.9]
  for x in xd {
    let expected = if x < 0.0 { 3.0 * x * x } else { @math.cos(x) }
    inspect(Double::abs(df.eval(x) - expected) < 1.0e-9, content="true")
  }
  let cs = pf.cumsum()
  inspect(Double::abs(cs.eval(-1.0)) < 1.0e-12, content="true")
  // integral_-1^0 x^3 dx = -0.25
  inspect(Double::abs(cs.eval(0.0) + 0.25) < 1.0e-10, content="true")
  let exact_total = -0.25 + (1.0 - @math.cos(1.0))
  inspect(
    Double::abs(pf.definite_integral() - exact_total) < 1.0e-10,
    content="true",
  )
  inspect(Double::abs(cs.eval(1.0) - exact_total) < 1.0e-10, content="true")
  let csd = cs.diff()
  for x in xd {
    inspect(Double::abs(csd.eval(x) - f(x)) < 1.0e-8, content="true")
  }
  let sc = pf.scale(2.5)
  for x in xd {
    inspect(Double::abs(sc.eval(x) - 2.5 * f(x)) < 1.0e-9, content="true")
  }
  let sc_bad = try {
    let _ = pf.scale(0.0 / 0.0)
    false
  } catch {
    @types.ApproxError::NonFiniteValue(_) => true
    _ => false
  }
  inspect(sc_bad, content="true")
}

///|
test "add and sub merge break grids and check domain compatibility" {
  let f = fn(x : Double) -> Double { @math.exp(x) }
  let g = fn(x : Double) -> Double { x * x * x }
  let pf1 = @cheb.PiecewiseChebfun::from_breaks(
    f,
    [-1.0, 0.0, 1.0],
    tol=1.0e-13,
  )
  let pf2 = @cheb.PiecewiseChebfun::from_breaks(
    g,
    [-1.0, -0.5, 1.0],
    tol=1.0e-13,
  )
  let s = pf1.add(pf2)
  inspect(s.num_pieces(), content="3")
  let br = s.breaks()
  inspect(br.length(), content="4")
  inspect(
    Double::abs(br[1] + 0.5) < 1.0e-14 && Double::abs(br[2]) < 1.0e-14,
    content="true",
  )
  let d = pf1.sub(pf2)
  inspect(d.num_pieces(), content="3")
  for i = 0; i <= 20; i = i + 1 {
    let x = -1.0 + 2.0 * i.to_double() / 20.0
    inspect(Double::abs(s.eval(x) - (f(x) + g(x))) < 1.0e-10, content="true")
    inspect(Double::abs(d.eval(x) - (f(x) - g(x))) < 1.0e-10, content="true")
  }
  let pf3 = @cheb.PiecewiseChebfun::from_breaks(f, [-1.0, 2.0])
  let mismatch_add = try {
    let _ = pf1.add(pf3)
    false
  } catch {
    @types.ApproxError::DimensionMismatch(_) => true
    _ => false
  }
  inspect(mismatch_add, content="true")
  let mismatch_sub = try {
    let _ = pf1.sub(pf3)
    false
  } catch {
    @types.ApproxError::DimensionMismatch(_) => true
    _ => false
  }
  inspect(mismatch_sub, content="true")
}

///|
test "new_splitting captures |x|, sign(x), non-dyadic steps, and kinks" {
  let unit = @types.Domain::unit()
  let absf = fn(x : Double) -> Double { Double::abs(x) }
  let pf_abs = @cheb.PiecewiseChebfun::new_splitting(absf, unit)
  inspect(pf_abs.num_pieces() >= 2, content="true")
  for i = 0; i <= 20; i = i + 1 {
    let x = -1.0 + 0.1 * i.to_double()
    inspect(
      Double::abs(pf_abs.eval(x) - Double::abs(x)) < 1.0e-11,
      content="true",
    )
  }
  inspect(
    Double::abs(pf_abs.definite_integral() - 1.0) < 1.0e-11,
    content="true",
  )
  // Derivative of |x| is -1 left of 0 and +1 right of 0.
  let dabs = pf_abs.diff()
  inspect(Double::abs(dabs.eval(-0.5) + 1.0) < 1.0e-10, content="true")
  inspect(Double::abs(dabs.eval(0.5) - 1.0) < 1.0e-10, content="true")
  // sign(x) with an explicit value at 0.
  let sgn = fn(x : Double) -> Double {
    if x < 0.0 {
      -1.0
    } else if x > 0.0 {
      1.0
    } else {
      0.0
    }
  }
  let pf_sgn = @cheb.PiecewiseChebfun::new_splitting(sgn, unit)
  inspect(pf_sgn.num_pieces() >= 2, content="true")
  let xs : Array[Double] = [-0.8, -0.2, 0.2, 0.8]
  for x in xs {
    inspect(Double::abs(pf_sgn.eval(x) - sgn(x)) < 1.0e-12, content="true")
  }
  inspect(Double::abs(pf_sgn.definite_integral()) < 1.0e-11, content="true")
  // Step at non-dyadic 0.3 on [0, 1].
  let step = fn(x : Double) -> Double { if x < 0.3 { 0.0 } else { 1.0 } }
  let d01 = @types.Domain::new(0.0, 1.0)
  let pf_step = @cheb.PiecewiseChebfun::new_splitting(step, d01)
  inspect(pf_step.num_pieces() >= 2, content="true")
  inspect(Double::abs(pf_step.eval(0.1)) < 1.0e-12, content="true")
  inspect(Double::abs(pf_step.eval(0.5) - 1.0) < 1.0e-12, content="true")
  inspect(
    Double::abs(pf_step.definite_integral() - 0.7) < 1.0e-10,
    content="true",
  )
  // Kink at non-dyadic 0.3: |x - 0.3| on [-1, 1].
  let kink = fn(x : Double) -> Double { Double::abs(x - 0.3) }
  let pf_kink = @cheb.PiecewiseChebfun::new_splitting(kink, unit)
  for i = 0; i <= 40; i = i + 1 {
    let x = -1.0 + 2.0 * i.to_double() / 40.0
    inspect(Double::abs(pf_kink.eval(x) - kink(x)) < 1.0e-10, content="true")
  }
  // A smooth polynomial stays a single piece.
  let poly = fn(x : Double) -> Double { x * x + 1.0 }
  let pf_poly = @cheb.PiecewiseChebfun::new_splitting(poly, unit)
  inspect(pf_poly.num_pieces(), content="1")
}

///|
test "new_splitting validates parameters and propagates failures" {
  let unit = @types.Domain::unit()
  let absf = fn(x : Double) -> Double { Double::abs(x) }
  let exhausted = try {
    let _ = @cheb.PiecewiseChebfun::new_splitting(absf, unit, max_splits=0)
    false
  } catch {
    @types.ApproxError::MaxEvaluationsExceeded(_, _) => true
    _ => false
  }
  inspect(exhausted, content="true")
  let nanf = fn(x : Double) -> Double { if x > 0.5 { 0.0 / 0.0 } else { x } }
  let nonfinite = try {
    let _ = @cheb.PiecewiseChebfun::new_splitting(nanf, unit)
    false
  } catch {
    @types.ApproxError::NonFiniteValue(_) => true
    _ => false
  }
  inspect(nonfinite, content="true")
  let bad_tol = try {
    let _ = @cheb.PiecewiseChebfun::new_splitting(absf, unit, tol=-1.0)
    false
  } catch {
    @types.ApproxError::InvalidTolerance(_) => true
    _ => false
  }
  inspect(bad_tol, content="true")
  let bad_deg = try {
    let _ = @cheb.PiecewiseChebfun::new_splitting(
      absf,
      unit,
      max_piece_degree=0,
    )
    false
  } catch {
    @types.ApproxError::InvalidDegree(_) => true
    _ => false
  }
  inspect(bad_deg, content="true")
  let bad_splits = try {
    let _ = @cheb.PiecewiseChebfun::new_splitting(absf, unit, max_splits=-1)
    false
  } catch {
    @types.ApproxError::InvalidDegree(_) => true
    _ => false
  }
  inspect(bad_splits, content="true")
}

///|
test "new_splitting resolves under-resolved smooth oscillation via bisection" {
  let unit = @types.Domain::unit()
  let w = fn(x : Double) -> Double { @math.sin(25.0 * x) }
  let pf = @cheb.PiecewiseChebfun::new_splitting(
    w,
    unit,
    tol=1.0e-11,
    max_piece_degree=16,
  )
  inspect(pf.num_pieces() > 1, content="true")
  for i = 0; i <= 40; i = i + 1 {
    let x = -1.0 + 2.0 * i.to_double() / 40.0
    inspect(Double::abs(pf.eval(x) - w(x)) < 1.0e-9, content="true")
  }
  // Integral of sin(25x) over [-1, 1] is exactly 0.
  inspect(Double::abs(pf.definite_integral()) < 1.0e-10, content="true")
}
