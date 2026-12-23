// Tests for piecewise rootfinding (`find_roots_piecewise`).

///|
test "find_roots_piecewise finds roots across pieces and at break points" {
  // |x - 0.5| - 0.2 on [-1, 1] with break at 0.5 has roots 0.3 and 0.7.
  let f = fn(x : Double) -> Double { Double::abs(x - 0.5) - 0.2 }
  let pf = @cheb.PiecewiseChebfun::from_breaks(f, [-1.0, 0.5, 1.0], tol=1.0e-13)
  let rs = @roots.find_roots_piecewise(pf)
  inspect(rs.length(), content="2")
  inspect(Double::abs(rs[0] - 0.3) < 1.0e-10, content="true")
  inspect(Double::abs(rs[1] - 0.7) < 1.0e-10, content="true")
  for r in rs {
    inspect(Double::abs(pf.eval(r)) < 1.0e-11, content="true")
  }
  // |x| has a double root exactly at the break point x = 0.
  let absf = fn(x : Double) -> Double { Double::abs(x) }
  let pf_abs = @cheb.PiecewiseChebfun::new_splitting(
    absf,
    @types.Domain::unit(),
  )
  let rz = @roots.find_roots_piecewise(pf_abs)
  inspect(rz.length(), content="1")
  inspect(Double::abs(rz[0]) < 1.0e-10, content="true")
  // Piecewise polynomial with one root per piece: [-0.5, 0.5].
  let g = fn(x : Double) -> Double {
    if x < 0.25 {
      x * x - 0.25
    } else {
      x - 0.5
    }
  }
  let pf_g = @cheb.PiecewiseChebfun::from_breaks(
    g,
    [-1.0, 0.25, 1.0],
    tol=1.0e-13,
  )
  let rg = @roots.find_roots_piecewise(pf_g)
  inspect(rg.length(), content="2")
  inspect(Double::abs(rg[0] + 0.5) < 1.0e-10, content="true")
  inspect(Double::abs(rg[1] - 0.5) < 1.0e-10, content="true")
}

///|
test "find_roots_piecewise filters jump-discontinuity pseudo-roots" {
  // f(x) = x on [-1, 0), 1 on [0, 1]: left piece has a root at x = 0,
  // but the right-continuous piecewise value there is 1, so it is rejected.
  let f = fn(x : Double) -> Double { if x < 0.0 { x } else { 1.0 } }
  let pf = @cheb.PiecewiseChebfun::from_breaks(f, [-1.0, 0.0, 1.0], tol=1.0e-13)
  let rs = @roots.find_roots_piecewise(pf)
  inspect(rs.length(), content="0")
  // A jump that crosses zero with no root: sign-like step.
  let jump = fn(x : Double) -> Double { if x < 0.2 { -1.0 } else { 1.0 } }
  let pf_jump = @cheb.PiecewiseChebfun::from_breaks(
    jump,
    [-1.0, 0.2, 1.0],
    tol=1.0e-13,
  )
  let rj = @roots.find_roots_piecewise(pf_jump)
  inspect(rj.length(), content="0")
  // Non-dyadic breaks with both positive and negative slopes on the left
  // branch (guards against 1-ULP libm shifts landing just left of the break).
  for b in [0.1, 0.3, 0.7] {
    let pos_left = @cheb.PiecewiseChebfun::from_breaks(
      x => if x < b { x - b } else { 2.0 },
      [-1.0, b, 1.0],
      tol=1.0e-13,
    )
    inspect(@roots.find_roots_piecewise(pos_left).length(), content="0")
    let neg_left = @cheb.PiecewiseChebfun::from_breaks(
      x => if x < b { b - x } else { 2.0 },
      [-1.0, b, 1.0],
      tol=1.0e-13,
    )
    inspect(@roots.find_roots_piecewise(neg_left).length(), content="0")
    // Right-continuous true root at a jump break must be preserved.
    let right_root = @cheb.PiecewiseChebfun::from_breaks(
      x => if x < b { 2.0 } else { x - b },
      [-1.0, b, 1.0],
      tol=1.0e-13,
    )
    let rr = @roots.find_roots_piecewise(right_root)
    inspect(rr.length(), content="1")
    inspect(Double::abs(rr[0] - b) < 1.0e-12, content="true")
  }
}

///|
test "find_roots_piecewise validates tolerance" {
  let pf = @cheb.PiecewiseChebfun::from_breaks(x => x, [-1.0, 1.0])
  let bad = try {
    let _ = @roots.find_roots_piecewise(pf, tol=0.0)
    false
  } catch {
    @types.ApproxError::InvalidTolerance(_) => true
    _ => false
  }
  inspect(bad, content="true")
}
