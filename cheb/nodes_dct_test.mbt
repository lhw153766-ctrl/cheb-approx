// Tests for Chebyshev-Lobatto nodes, barycentric evaluation, FFT DCT-I, and Clenshaw.

///|
test "cheb_points symmetry and exact endpoints" {
  let pts = @cheb.cheb_points(9)
  inspect(pts[0], content="1")
  inspect(pts[4], content="0")
  inspect(pts[8], content="-1")
  for j = 0; j < 4; j = j + 1 {
    inspect(Double::abs(pts[j] + pts[8 - j]) < 1.0e-15, content="true")
  }
  let d = @types.Domain::new(2.0, 6.0)
  let dp = @cheb.cheb_points_on(5, d)
  inspect(dp[0], content="6")
  inspect(dp[2], content="4")
  inspect(dp[4], content="2")
}

///|
test "fast DCT-I matches direct O(n^2) DCT-I and round-trips with inverse" {
  let sizes = [5, 9, 17, 33, 65, 129, 257]
  for n in sizes {
    let pts = @cheb.cheb_points(n)
    let vals : Array[Double] = Array::makei(n, j => {
      @math.exp(0.7 * pts[j]) + @math.sin(3.1 * pts[j])
    })
    let c_fast = @cheb.vals_to_coeffs(vals)
    let c_dir = @cheb.vals_to_coeffs_direct(vals)
    for k = 0; k < n; k = k + 1 {
      inspect(Double::abs(c_fast[k] - c_dir[k]) < 1.0e-13, content="true")
    }
    let back = @cheb.coeffs_to_vals(c_fast)
    for j = 0; j < n; j = j + 1 {
      inspect(Double::abs(back[j] - vals[j]) < 1.0e-13, content="true")
    }
  }
}

///|
test "clenshaw_eval matches barycentric_eval including exact node hits" {
  let n = 33
  let pts = @cheb.cheb_points(n)
  let vals : Array[Double] = Array::makei(n, j => {
    1.0 / (1.0 + 4.0 * pts[j] * pts[j])
  })
  let w = @cheb.cheb_barycentric_weights(n)
  let c = @cheb.vals_to_coeffs(vals)
  // Exact node hit.
  inspect(
    @cheb.barycentric_eval(pts, vals, w, pts[7]) == vals[7],
    content="true",
  )
  // Interior points across [-1, 1].
  for i = 0; i <= 40; i = i + 1 {
    let t = -1.0 + 2.0 * i.to_double() / 40.0
    let vc = @cheb.clenshaw_eval(c, t)
    let vb = @cheb.barycentric_eval(pts, vals, w, t)
    inspect(Double::abs(vc - vb) < 1.0e-13, content="true")
  }
}
