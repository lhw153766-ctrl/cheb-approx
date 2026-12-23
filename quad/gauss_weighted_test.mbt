// Tests for weighted Gauss quadrature: Jacobi, Laguerre, and Hermite rules.

///|
test "Gauss-Jacobi reduces to Legendre and Chebyshev special cases" {
  let (nn, wn) = @quad.gauss_legendre_rule(8)
  let (nj, wj) = @quad.gauss_jacobi_rule(8, 0.0, 0.0)
  for i = 0; i < 8; i = i + 1 {
    inspect(Double::abs(nn[i] - nj[i]) < 1.0e-12, content="true")
    inspect(Double::abs(wn[i] - wj[i]) < 1.0e-12, content="true")
  }
  // alpha = beta = -0.5 gives Gauss-Chebyshev T nodes and pi/n weights.
  let n = 6
  let (nc, wc) = @quad.gauss_jacobi_rule(n, -0.5, -0.5)
  let pi = @math.PI
  for i = 0; i < n; i = i + 1 {
    let exact_node = -@math.cos(
      (2 * i + 1).to_double() * pi / (2.0 * n.to_double()),
    )
    inspect(Double::abs(nc[i] - exact_node) < 1.0e-12, content="true")
    inspect(Double::abs(wc[i] - pi / n.to_double()) < 1.0e-12, content="true")
  }
  // integral (1 - x^2) / sqrt(1 - x^2) dx = pi/2 via Chebyshev weight.
  let val = @quad.quad_gauss_jacobi(x => 1.0 - x * x, 6, -0.5, -0.5)
  inspect(Double::abs(val - 0.5 * pi) < 1.0e-12, content="true")
}

///|
test "Gauss-Jacobi integrates polynomials exactly for general parameters" {
  // alpha = 1, beta = 0: weight (1 - x), total mass 2.
  let (nodes, weights) = @quad.gauss_jacobi_rule(4, 1.0, 0.0)
  let mut wsum = 0.0
  for w in weights {
    wsum = wsum + w
  }
  inspect(Double::abs(wsum - 2.0) < 1.0e-12, content="true")
  // n = 4 is exact for degree <= 7; moments of (1-x) x^k:
  // k even -> 2/(k+1), k odd -> -2/(k+2).
  for k = 0; k <= 7; k = k + 1 {
    let mut q = 0.0
    for i = 0; i < 4; i = i + 1 {
      q = q + weights[i] * @math.pow(nodes[i], k.to_double())
    }
    let exact = if k % 2 == 0 {
      2.0 / (k + 1).to_double()
    } else {
      -2.0 / (k + 2).to_double()
    }
    inspect(Double::abs(q - exact) < 1.0e-12, content="true")
  }
  let direct = @quad.quad_gauss_jacobi(x => x * x * x, 4, 1.0, 0.0)
  inspect(Double::abs(direct + 0.4) < 1.0e-12, content="true")
  // alpha = 0.5, beta = 1.5: total mass 2^3 B(1.5, 2.5) = pi/2.
  let (_, w2) = @quad.gauss_jacobi_rule(6, 0.5, 1.5)
  let mut s2 = 0.0
  for w in w2 {
    s2 = s2 + w
  }
  inspect(Double::abs(s2 - 0.5 * @math.PI) < 1.0e-11, content="true")
  // Reflecting x -> -x swaps alpha and beta.
  let (na, wa) = @quad.gauss_jacobi_rule(6, 0.5, 1.5)
  let (nb, wb) = @quad.gauss_jacobi_rule(6, 1.5, 0.5)
  for i = 0; i < 6; i = i + 1 {
    inspect(Double::abs(na[i] + nb[5 - i]) < 1.0e-12, content="true")
    inspect(Double::abs(wa[i] - wb[5 - i]) < 1.0e-12, content="true")
  }
}

///|
test "Gauss-Laguerre integrates moments and smooth weighted integrals" {
  let n = 6
  let (nodes, weights) = @quad.gauss_laguerre_rule(n)
  let mut wsum = 0.0
  for w in weights {
    wsum = wsum + w
  }
  inspect(Double::abs(wsum - 1.0) < 1.0e-12, content="true")
  for i = 0; i < n; i = i + 1 {
    inspect(nodes[i] > 0.0, content="true")
    if i > 0 {
      inspect(nodes[i] > nodes[i - 1], content="true")
    }
  }
  // Exact for degree <= 2n-1 = 11: integral e^{-x} x^k = k!.
  let mut fact = 1.0
  for k = 0; k <= 11; k = k + 1 {
    if k > 0 {
      fact = fact * k.to_double()
    }
    let mut q = 0.0
    for i = 0; i < n; i = i + 1 {
      q = q + weights[i] * @math.pow(nodes[i], k.to_double())
    }
    inspect(Double::abs(q - fact) < 1.0e-11 * (1.0 + fact), content="true")
  }
  let direct = @quad.quad_gauss_laguerre(x => x * x * x, 5)
  inspect(Double::abs(direct - 6.0) < 1.0e-11, content="true")
  // integral_0^inf e^{-x} cos(x) dx = 1/2.
  let smooth = @quad.quad_gauss_laguerre(x => @math.cos(x), 24)
  inspect(Double::abs(smooth - 0.5) < 1.0e-10, content="true")
}

///|
test "Gauss-Hermite integrates moments and smooth weighted integrals" {
  let n = 6
  let (nodes, weights) = @quad.gauss_hermite_rule(n)
  let sqpi = Double::sqrt(@math.PI)
  let mut wsum = 0.0
  for w in weights {
    wsum = wsum + w
  }
  inspect(Double::abs(wsum - sqpi) < 1.0e-12, content="true")
  for i = 0; i < n; i = i + 1 {
    inspect(Double::abs(nodes[i] + nodes[n - 1 - i]) < 1.0e-12, content="true")
    inspect(
      Double::abs(weights[i] - weights[n - 1 - i]) < 1.0e-12,
      content="true",
    )
  }
  // Even moments: integral e^{-x^2} x^{2m} = (2m-1)!! / 2^m * sqrt(pi).
  let mut moment = sqpi
  for m = 1; m <= 5; m = m + 1 {
    moment = moment * (2 * m - 1).to_double() / 2.0
    let d = (2 * m).to_double()
    let mut q = 0.0
    for i = 0; i < n; i = i + 1 {
      q = q + weights[i] * @math.pow(nodes[i], d)
    }
    inspect(Double::abs(q - moment) < 1.0e-11 * (1.0 + moment), content="true")
  }
  // Odd moments vanish by symmetry.
  for m = 0; m <= 4; m = m + 1 {
    let d = (2 * m + 1).to_double()
    let mut q = 0.0
    for i = 0; i < n; i = i + 1 {
      q = q + weights[i] * @math.pow(nodes[i], d)
    }
    inspect(Double::abs(q) < 1.0e-12, content="true")
  }
  let direct = @quad.quad_gauss_hermite(x => x * x, 4)
  inspect(Double::abs(direct - 0.5 * sqpi) < 1.0e-12, content="true")
  // integral e^{-x^2} cos(x) dx = sqrt(pi) * exp(-1/4).
  let exact = sqpi * @math.exp(-0.25)
  let smooth = @quad.quad_gauss_hermite(x => @math.cos(x), 20)
  inspect(Double::abs(smooth - exact) < 1.0e-10, content="true")
}

///|
test "weighted Gauss rules validate parameters and integrand values" {
  let bad_n_j = try {
    let _ = @quad.gauss_jacobi_rule(0, 0.0, 0.0)
    false
  } catch {
    @types.ApproxError::InvalidDegree(_) => true
    _ => false
  }
  inspect(bad_n_j, content="true")
  let bad_n_big = try {
    let _ = @quad.gauss_jacobi_rule(2000, 0.0, 0.0)
    false
  } catch {
    @types.ApproxError::InvalidDegree(_) => true
    _ => false
  }
  inspect(bad_n_big, content="true")
  let bad_alpha = try {
    let _ = @quad.gauss_jacobi_rule(4, -1.0, 0.0)
    false
  } catch {
    @types.ApproxError::InvalidDomain(_, _) => true
    _ => false
  }
  inspect(bad_alpha, content="true")
  let bad_beta = try {
    let _ = @quad.gauss_jacobi_rule(4, 0.0, -1.5)
    false
  } catch {
    @types.ApproxError::InvalidDomain(_, _) => true
    _ => false
  }
  inspect(bad_beta, content="true")
  let bad_nan = try {
    let _ = @quad.gauss_jacobi_rule(4, 0.0 / 0.0, 0.0)
    false
  } catch {
    @types.ApproxError::NonFiniteValue(_) => true
    _ => false
  }
  inspect(bad_nan, content="true")
  let bad_lag = try {
    let _ = @quad.gauss_laguerre_rule(0)
    false
  } catch {
    @types.ApproxError::InvalidDegree(_) => true
    _ => false
  }
  inspect(bad_lag, content="true")
  let bad_herm = try {
    let _ = @quad.gauss_hermite_rule(0)
    false
  } catch {
    @types.ApproxError::InvalidDegree(_) => true
    _ => false
  }
  inspect(bad_herm, content="true")
  let nan = 0.0 / 0.0
  let bad_f_j = try {
    let _ = @quad.quad_gauss_jacobi(_ => nan, 4, 0.0, 0.0)
    false
  } catch {
    @types.ApproxError::NonFiniteValue(_) => true
    _ => false
  }
  inspect(bad_f_j, content="true")
  let bad_f_l = try {
    let _ = @quad.quad_gauss_laguerre(_ => nan, 4)
    false
  } catch {
    @types.ApproxError::NonFiniteValue(_) => true
    _ => false
  }
  inspect(bad_f_l, content="true")
  let bad_f_h = try {
    let _ = @quad.quad_gauss_hermite(_ => nan, 4)
    false
  } catch {
    @types.ApproxError::NonFiniteValue(_) => true
    _ => false
  }
  inspect(bad_f_h, content="true")
}
