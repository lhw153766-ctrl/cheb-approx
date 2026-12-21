///|
test "solve_eigen_bvp matches Dirichlet square-well eigenvalues and L2 orthonormality" {
  // -u'' = lambda * u on [0, pi], u(0) = u(pi) = 0 -> lambda_k = k^2.
  let d = @types.Domain::new(0.0, @math.PI)
  let res = solve_eigen_bvp(
    _ => -1.0,
    _ => 0.0,
    _ => 0.0,
    d,
    BoundaryCond::Dirichlet(0.0),
    BoundaryCond::Dirichlet(0.0),
    k=4,
    n=37,
  )
  inspect(res.eigenvalues.length(), content="4")
  for idx = 0; idx < 4; idx = idx + 1 {
    let exact = ((idx + 1) * (idx + 1)).to_double()
    inspect(Double::abs(res.eigenvalues[idx] - exact) < 1.0e-9, content="true")
    inspect(res.residuals[idx] < 1.0e-9, content="true")
    let u = res.eigenfunctions[idx]
    let norm_sq = u.mul(u).definite_integral()
    inspect(Double::abs(norm_sq - 1.0) < 1.0e-10, content="true")
    for j = idx + 1; j < 4; j = j + 1 {
      let inner = u.mul(res.eigenfunctions[j]).definite_integral()
      inspect(Double::abs(inner) < 1.0e-9, content="true")
    }
  }
}

///|
test "solve_eigen_bvp supports Neumann-Dirichlet mixed BCs" {
  // -u'' = lambda * u on [0, 1], u'(0) = 0, u(1) = 0 -> lambda_k = ((k + 0.5) pi)^2.
  let d = @types.Domain::new(0.0, 1.0)
  let res = solve_eigen_bvp(
    _ => -1.0,
    _ => 0.0,
    _ => 0.0,
    d,
    BoundaryCond::Neumann(0.0),
    BoundaryCond::Dirichlet(0.0),
    k=3,
    n=37,
  )
  inspect(res.eigenvalues.length(), content="3")
  for idx = 0; idx < 3; idx = idx + 1 {
    let t = (idx.to_double() + 0.5) * @math.PI
    let exact = t * t
    inspect(Double::abs(res.eigenvalues[idx] - exact) < 1.0e-9, content="true")
    let u = res.eigenfunctions[idx]
    inspect(Double::abs(u.diff().eval(0.0)) < 1.0e-9, content="true")
    inspect(Double::abs(u.eval(1.0)) < 1.0e-10, content="true")
  }
}

///|
test "solve_eigen_bvp solves quantum harmonic oscillator on [-6, 6]" {
  // -u'' + x^2 u = lambda * u on [-6, 6] -> lambda_k = 2k + 1 (1, 3, 5, 7).
  let d = @types.Domain::new(-6.0, 6.0)
  let res = solve_eigen_bvp(
    _ => -1.0,
    _ => 0.0,
    x => x * x,
    d,
    BoundaryCond::Dirichlet(0.0),
    BoundaryCond::Dirichlet(0.0),
    k=4,
    n=57,
  )
  inspect(res.eigenvalues.length(), content="4")
  for idx = 0; idx < 4; idx = idx + 1 {
    let exact = (2 * idx + 1).to_double()
    inspect(Double::abs(res.eigenvalues[idx] - exact) < 1.0e-7, content="true")
  }
}
