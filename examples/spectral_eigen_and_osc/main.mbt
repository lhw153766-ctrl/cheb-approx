///|
fn main {
  run() catch {
    @types.ApproxError::InvalidDomain(a, b) =>
      println(
        "error: InvalidDomain(" + a.to_string() + ", " + b.to_string() + ")",
      )
    @types.ApproxError::NonFiniteValue(msg) =>
      println("error: NonFiniteValue(" + msg + ")")
    @types.ApproxError::InvalidDegree(d) =>
      println("error: InvalidDegree(" + d.to_string() + ")")
    @types.ApproxError::InvalidTolerance(t) =>
      println("error: InvalidTolerance(" + t.to_string() + ")")
    @types.ApproxError::MaxEvaluationsExceeded(n, err) =>
      println(
        "error: MaxEvaluationsExceeded(" +
        n.to_string() +
        ", " +
        err.to_string() +
        ")",
      )
    @types.ApproxError::NotConverged(msg) =>
      println("error: NotConverged(" + msg + ")")
    @types.ApproxError::SingularSystem(msg) =>
      println("error: SingularSystem(" + msg + ")")
    @types.ApproxError::DimensionMismatch(msg) =>
      println("error: DimensionMismatch(" + msg + ")")
    @types.ApproxError::DivisionByZero(msg) =>
      println("error: DivisionByZero(" + msg + ")")
  }
}

///|
fn run() -> Unit raise @types.ApproxError {
  // 1. Cancellation-free double-endpoint singular quadrature.
  let unit = @types.Domain::unit()
  let r_std = @quad.quad_tanh_sinh(
    x => 1.0 / Double::sqrt(1.0 - x * x),
    unit,
    abs_tol=1.0e-13,
    rel_tol=1.0e-13,
  )
  let r_off = @quad.quad_tanh_sinh_offset(
    (_, dl, dr) => 1.0 / Double::sqrt(dl * dr),
    unit,
    abs_tol=1.0e-13,
    rel_tol=1.0e-13,
  )
  println("1. Double-endpoint singularity int_{-1}^1 1/sqrt(1-x^2) dx = pi")
  println(
    "   standard Tanh-Sinh : " +
    r_std.value.to_string() +
    "  (err = " +
    Double::abs(r_std.value - @math.PI).to_string() +
    ", evals = " +
    r_std.evaluations.to_string() +
    ")",
  )
  println(
    "   offset   Tanh-Sinh : " +
    r_off.value.to_string() +
    "  (err = " +
    Double::abs(r_off.value - @math.PI).to_string() +
    ", evals = " +
    r_off.evaluations.to_string() +
    ")",
  )
  // 2. High-frequency oscillatory integral (omega = 10000).
  let d01 = @types.Domain::new(0.0, 1.0)
  let omega = 10000.0
  let (rc, rs) = @quad.quad_osc_pair(
    x => @math.exp(x),
    omega,
    d01,
    abs_tol=1.0e-12,
    rel_tol=1.0e-12,
  )
  let e = @math.exp(1.0)
  let denom = 1.0 + omega * omega
  let a = e * @math.cos(omega) - 1.0
  let b = e * @math.sin(omega)
  let exact_c = (a + omega * b) / denom
  let exact_s = (b - omega * a) / denom
  println("2. Oscillatory integral int_0^1 e^x [cos/sin](10000 x) dx")
  println(
    "   cos err = " +
    Double::abs(rc.value - exact_c).to_string() +
    ", sin err = " +
    Double::abs(rs.value - exact_s).to_string() +
    ", evals = " +
    rc.evaluations.to_string(),
  )
  // 3. AAA vs AAA-Lawson and analytic pole/residue recovery.
  let n = 201
  let z : Array[Double] = Array::makei(n, i => {
    -1.0 + 2.0 * i.to_double() / (n - 1).to_double()
  })
  let fz : Array[Double] = Array::makei(n, i => {
    let x = z[i]
    1.0 / (1.0 + 25.0 * x * x) + 0.05 * @math.cos(4.0 * x)
  })
  let plain = @rational.aaa(z, fz, tol=1.0e-15, max_terms=6)
  let lawson = @rational.aaa_lawson(
    z,
    fz,
    tol=1.0e-15,
    max_terms=6,
    lawson_steps=20,
  )
  let rat = @rational.aaa_function(
    x => (x * x + 1.0) / (x * x - 4.0),
    unit,
    n_samples=160,
    tol=1.0e-12,
  )
  let prs = rat.real_poles_and_residues(@types.Domain::new(-3.0, 3.0))
  println("3. AAA-Lawson minimax & analytic residues")
  println(
    "   deg " +
    plain.degree().to_string() +
    ": plain max_err = " +
    plain.max_error().to_string() +
    ", lawson max_err = " +
    lawson.max_error().to_string(),
  )
  println(
    "   (x^2+1)/(x^2-4) poles & residues: (" +
    prs[0].0.to_string() +
    ", " +
    prs[0].1.to_string() +
    "), (" +
    prs[1].0.to_string() +
    ", " +
    prs[1].1.to_string() +
    ")",
  )
  // 4. Quantum harmonic oscillator eigenvalue BVP: -u'' + x^2 u = lambda u.
  let qdom = @types.Domain::new(-6.0, 6.0)
  let qres = @bvp.solve_eigen_bvp(
    _ => -1.0,
    _ => 0.0,
    x => x * x,
    qdom,
    @bvp.BoundaryCond::Dirichlet(0.0),
    @bvp.BoundaryCond::Dirichlet(0.0),
    k=4,
    n=57,
  )
  println("4. Quantum harmonic oscillator -u'' + x^2 u = lambda u on [-6, 6]")
  for i = 0; i < qres.eigenvalues.length(); i = i + 1 {
    let exact = (2 * i + 1).to_double()
    println(
      "   lambda_" +
      i.to_string() +
      " = " +
      qres.eigenvalues[i].to_string() +
      "  (err = " +
      Double::abs(qres.eigenvalues[i] - exact).to_string() +
      ", res = " +
      qres.residuals[i].to_string() +
      ")",
    )
  }
}
