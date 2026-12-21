///|
test "real_poles_and_residues recovers analytic continuation residues" {
  // f(x) = (x^2 + 1) / (x^2 - 4) has poles at -2 (res = -5/4) and +2 (res = +5/4).
  let d_sample = @types.Domain::unit()
  let r = aaa_function(
    x => (x * x + 1.0) / (x * x - 4.0),
    d_sample,
    n_samples=160,
    tol=1.0e-12,
  )
  let prs = r.real_poles_and_residues(@types.Domain::new(-3.0, 3.0))
  inspect(prs.length(), content="2")
  inspect(Double::abs(prs[0].0 + 2.0) < 1.0e-10, content="true")
  inspect(Double::abs(prs[0].1 + 1.25) < 1.0e-9, content="true")
  inspect(Double::abs(prs[1].0 - 2.0) < 1.0e-10, content="true")
  inspect(Double::abs(prs[1].1 - 1.25) < 1.0e-9, content="true")
}

///|
test "real_zeros locates rational zeros accurately" {
  let d = @types.Domain::new(-2.0, 2.0)
  let r = aaa_function(
    x => (x - 0.3) * (x + 0.7) / (x * x + 1.0),
    d,
    n_samples=160,
    tol=1.0e-12,
  )
  let zs = r.real_zeros(d)
  inspect(zs.length(), content="2")
  inspect(Double::abs(zs[0] + 0.7) < 1.0e-10, content="true")
  inspect(Double::abs(zs[1] - 0.3) < 1.0e-10, content="true")
}

///|
test "cleanup preserves genuine poles and keeps approximation accurate" {
  let n = 160
  let z : Array[Double] = Array::makei(n, i => {
    -1.0 + 2.0 * i.to_double() / (n - 1).to_double()
  })
  let fz : Array[Double] = Array::makei(n, i => {
    let x = z[i]
    (x * x + 1.0) / (x * x - 4.0)
  })
  let raw = aaa(z, fz, tol=1.0e-12)
  let cleaned = raw.cleanup(z, fz)
  let poles = cleaned.real_poles(@types.Domain::new(-3.0, 3.0))
  inspect(poles.length(), content="2")
  inspect(cleaned.max_error() < 1.0e-11, content="true")
  // Also ensure cleanup tolerates over-requested smooth fits.
  let f_smooth : Array[Double] = Array::makei(n, i => @math.exp(z[i]))
  let over = aaa(z, f_smooth, tol=1.0e-15, max_terms=18)
  let over_clean = over.cleanup(z, f_smooth, cleanup_tol=1.0e-10)
  inspect(over_clean.degree() <= over.degree(), content="true")
  inspect(over_clean.max_error() < 1.0e-9, content="true")
}

///|
test "aaa_lawson improves or matches plain AAA max error at fixed degree" {
  let n = 201
  let z : Array[Double] = Array::makei(n, i => {
    -1.0 + 2.0 * i.to_double() / (n - 1).to_double()
  })
  let fz : Array[Double] = Array::makei(n, i => {
    let x = z[i]
    1.0 / (1.0 + 25.0 * x * x) + 0.05 * @math.cos(4.0 * x)
  })
  let plain = aaa(z, fz, tol=1.0e-15, max_terms=6)
  let lawson = aaa_lawson(z, fz, tol=1.0e-15, max_terms=6, lawson_steps=20)
  inspect(lawson.degree() == plain.degree(), content="true")
  inspect(lawson.max_error() <= plain.max_error(), content="true")
}
