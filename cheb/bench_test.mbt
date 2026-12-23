// Benchmarks for Chebyshev transforms and evaluation.
//
// The radix-2 fast DCT-I path is selected when the number of points is
// `N = n + 1` with `n` a power of two (`m = N - 1` in `vals_to_coeffs`).
// The benchmark labels use that interval count `n = 16, 64, 256, 1024`
// (corresponding to 17, 65, 257, 1025 stored values), so `dct1_fast` really
// takes the FFT path instead of silently falling back to the direct sum.
//
// Run with:
//
//   moon bench --target wasm-gc --release

///|
test "bench dct1 direct versus fast" (b : @bench.T) {
  for intervals in [16, 64, 256, 1024] {
    let len = intervals + 1
    let vals : Array[Double] = Array::makei(len, i => {
      @math.sin(0.37 * i.to_double()) + 0.1 * @math.cos(1.1 * i.to_double())
    })
    b.bench(name="dct1_direct n=\{intervals}", fn() {
      b.keep(@cheb.vals_to_coeffs_direct(vals).length()) catch {
        _ => ()
      }
    })
    b.bench(name="dct1_fast n=\{intervals}", fn() {
      b.keep(@cheb.vals_to_coeffs(vals).length()) catch {
        _ => ()
      }
    })
  }
}

///|
test "bench clenshaw versus barycentric evaluation" (b : @bench.T) {
  let degree = 128
  let n = degree + 1
  let coeffs : Array[Double] = Array::makei(n, i => 1.0 / (i.to_double() + 1.0))
  let nodes = @cheb.cheb_points(n)
  let values = @cheb.coeffs_to_vals(coeffs)
  let weights = @cheb.cheb_barycentric_weights(n)
  let x = 0.3141592653589793
  b.bench(name="clenshaw_eval degree 128", fn() {
    b.keep(@cheb.clenshaw_eval(coeffs, x))
  })
  b.bench(name="barycentric_eval degree 128", fn() {
    b.keep(@cheb.barycentric_eval(nodes, values, weights, x)) catch {
      _ => ()
    }
  })
}
