// Fast radix-2 Cooley-Tukey FFT, DCT-I / inverse DCT-I, and Clenshaw evaluation.
//
// Chebyshev coefficients `c_k` satisfy:
//   p(t) = sum_{k=0}^{m} c_k T_k(t),   m = n - 1,   t in [-1, 1].
// When `m` is a power of 2 and `m >= 8`, `vals_to_coeffs` and `coeffs_to_vals`
// run in O(n log n) via a length-2m radix-2 FFT of the even symmetric extension;
// otherwise they fall back cleanly to the exact O(n^2) DCT-I formula.

///|
fn is_power_of_two(x : Int) -> Bool {
  x > 0 && (x & (x - 1)) == 0
}

///|
/// In-place iterative radix-2 Cooley-Tukey forward FFT of length `n` (power of 2).
fn fft_inplace(re : Array[Double], im : Array[Double]) -> Unit {
  let n = re.length()
  // Bit-reversal permutation.
  let mut j = 0
  for i = 1; i < n; i = i + 1 {
    let mut bit = n >> 1
    while (j & bit) != 0 {
      j = j ^ bit
      bit = bit >> 1
    }
    j = j ^ bit
    if i < j {
      let tr = re[i]
      re[i] = re[j]
      re[j] = tr
      let ti = im[i]
      im[i] = im[j]
      im[j] = ti
    }
  }
  // Butterfly stages.
  let pi = @math.PI
  let mut len = 2
  while len <= n {
    let half = len >> 1
    let ang = -2.0 * pi / len.to_double()
    let wlen_r = @math.cos(ang)
    let wlen_i = @math.sin(ang)
    let mut i = 0
    while i < n {
      let mut wr = 1.0
      let mut wi = 0.0
      for k = 0; k < half; k = k + 1 {
        let u_idx = i + k
        let v_idx = u_idx + half
        let ur = re[u_idx]
        let ui = im[u_idx]
        let vr = re[v_idx] * wr - im[v_idx] * wi
        let vi = re[v_idx] * wi + im[v_idx] * wr
        re[u_idx] = ur + vr
        im[u_idx] = ui + vi
        re[v_idx] = ur - vr
        im[v_idx] = ui - vi
        let next_wr = wr * wlen_r - wi * wlen_i
        wi = wr * wlen_i + wi * wlen_r
        wr = next_wr
      }
      i = i + len
    }
    len = len << 1
  }
}

///|
/// Reference O(n^2) forward DCT-I converting values at Chebyshev-Lobatto nodes
/// to Chebyshev series coefficients.
pub fn vals_to_coeffs_direct(
  vals : Array[Double],
) -> Array[Double] raise @types.ApproxError {
  let n = vals.length()
  if n == 0 {
    raise @types.ApproxError::InvalidDegree(0)
  }
  for v in vals {
    if !@types.is_finite(v) {
      raise @types.ApproxError::NonFiniteValue(
        "vals_to_coeffs_direct: non-finite sample value",
      )
    }
  }
  if n == 1 {
    return [vals[0]]
  }
  let m = n - 1
  let md = m.to_double()
  let pi = @math.PI
  let coeffs : Array[Double] = Array::make(n, 0.0)
  for k = 0; k < n; k = k + 1 {
    let mut acc = 0.5 * vals[0]
    let sign = if k % 2 == 0 { 1.0 } else { -1.0 }
    acc = acc + 0.5 * sign * vals[m]
    for j = 1; j < m; j = j + 1 {
      acc = acc + vals[j] * @math.cos(pi * (j * k).to_double() / md)
    }
    coeffs[k] = 2.0 * acc / md
  }
  coeffs[0] = 0.5 * coeffs[0]
  coeffs[m] = 0.5 * coeffs[m]
  coeffs
}

///|
/// Convert values at `n` Chebyshev-Lobatto nodes (decreasing order) to
/// Chebyshev coefficients using O(n log n) FFT-based DCT-I when `n - 1` is a
/// power of 2 and `>= 8`, falling back to `vals_to_coeffs_direct` otherwise.
pub fn vals_to_coeffs(
  vals : Array[Double],
) -> Array[Double] raise @types.ApproxError {
  let n = vals.length()
  if n == 0 {
    raise @types.ApproxError::InvalidDegree(0)
  }
  if n == 1 {
    if !@types.is_finite(vals[0]) {
      raise @types.ApproxError::NonFiniteValue(
        "vals_to_coeffs: non-finite sample value",
      )
    }
    return [vals[0]]
  }
  let m = n - 1
  if !is_power_of_two(m) || m < 8 {
    return vals_to_coeffs_direct(vals)
  }
  for v in vals {
    if !@types.is_finite(v) {
      raise @types.ApproxError::NonFiniteValue(
        "vals_to_coeffs: non-finite sample value",
      )
    }
  }
  let big_n = 2 * m
  let re : Array[Double] = Array::make(big_n, 0.0)
  let im : Array[Double] = Array::make(big_n, 0.0)
  for j = 0; j <= m; j = j + 1 {
    re[j] = vals[j]
  }
  for j = 1; j < m; j = j + 1 {
    re[big_n - j] = vals[j]
  }
  fft_inplace(re, im)
  let inv_m = 1.0 / m.to_double()
  let coeffs : Array[Double] = Array::make(n, 0.0)
  for k = 0; k <= m; k = k + 1 {
    coeffs[k] = re[k] * inv_m
  }
  coeffs[0] = 0.5 * coeffs[0]
  coeffs[m] = 0.5 * coeffs[m]
  coeffs
}

///|
/// Inverse DCT-I: convert Chebyshev coefficients back to values at the
/// corresponding `n` Chebyshev-Lobatto nodes (decreasing order).
pub fn coeffs_to_vals(
  coeffs : Array[Double],
) -> Array[Double] raise @types.ApproxError {
  let n = coeffs.length()
  if n == 0 {
    raise @types.ApproxError::InvalidDegree(0)
  }
  for c in coeffs {
    if !@types.is_finite(c) {
      raise @types.ApproxError::NonFiniteValue(
        "coeffs_to_vals: non-finite coefficient",
      )
    }
  }
  if n == 1 {
    return [coeffs[0]]
  }
  let m = n - 1
  if is_power_of_two(m) && m >= 8 {
    let big_n = 2 * m
    let re : Array[Double] = Array::make(big_n, 0.0)
    let im : Array[Double] = Array::make(big_n, 0.0)
    re[0] = 2.0 * coeffs[0]
    re[m] = 2.0 * coeffs[m]
    for k = 1; k < m; k = k + 1 {
      re[k] = coeffs[k]
      re[big_n - k] = coeffs[k]
    }
    fft_inplace(re, im)
    let vals : Array[Double] = Array::make(n, 0.0)
    for j = 0; j <= m; j = j + 1 {
      vals[j] = 0.5 * re[j]
    }
    return vals
  }
  let md = m.to_double()
  let pi = @math.PI
  let vals : Array[Double] = Array::make(n, 0.0)
  for j = 0; j < n; j = j + 1 {
    let mut acc = coeffs[0]
    for k = 1; k <= m; k = k + 1 {
      acc = acc + coeffs[k] * @math.cos(pi * (j * k).to_double() / md)
    }
    vals[j] = acc
  }
  vals
}

///|
/// Evaluate `sum_{k=0}^{m} coeffs[k] T_k(t)` on `[-1, 1]` via O(n) Clenshaw
/// recurrence.
pub fn clenshaw_eval(coeffs : Array[Double], t : Double) -> Double {
  let n = coeffs.length()
  if n == 0 {
    return 0.0
  }
  if n == 1 {
    return coeffs[0]
  }
  let two_t = 2.0 * t
  let mut b1 = 0.0
  let mut b2 = 0.0
  for k = n - 1; k >= 1; k = k - 1 {
    let b0 = two_t * b1 - b2 + coeffs[k]
    b2 = b1
    b1 = b0
  }
  t * b1 - b2 + coeffs[0]
}
