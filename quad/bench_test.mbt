// Benchmarks for the quadrature routines on smooth and oscillatory examples.
//
// All setup (domain, integrand closures, sampled arrays) is hoisted outside
// the timed closures. The adaptive routines are timed end-to-end including
// their internal adaptivity, at a fixed absolute/relative tolerance.
//
// Run with:
//
//   moon bench --target wasm-gc --release

///|
test "bench quadrature methods" (b : @bench.T) {
  let d = @types.Domain::new(-1.0, 1.0)
  let f = fn(x : Double) -> Double { @math.exp(-x * x) * @math.cos(3.0 * x) }
  let f_offset = fn(x : Double, _dl : Double, _dr : Double) -> Double { f(x) }
  let d01 = @types.Domain::new(0.0, 1.0)
  let f_exp = fn(x : Double) -> Double { @math.exp(x) }
  b.bench(name="quad_gl n=32, exp(-x^2)cos(3x)", fn() {
    b.keep(@quad.quad_gl(f, d, 32)) catch {
      _ => ()
    }
  })
  b.bench(name="quad_gk, exp(-x^2)cos(3x), tol=1e-11", fn() {
    b.keep(@quad.quad_gk(f, d, abs_tol=1.0e-11, rel_tol=1.0e-11).value) catch {
      _ => ()
    }
  })
  b.bench(name="quad_cc, exp(-x^2)cos(3x), tol=1e-11", fn() {
    b.keep(@quad.quad_cc(f, d, abs_tol=1.0e-11, rel_tol=1.0e-11).value) catch {
      _ => ()
    }
  })
  b.bench(name="quad_tanh_sinh, exp(-x^2)cos(3x), tol=1e-11", fn() {
    b.keep(@quad.quad_tanh_sinh(f, d, abs_tol=1.0e-11, rel_tol=1.0e-11).value) catch {
      _ => ()
    }
  })
  b.bench(name="quad_tanh_sinh_offset, exp(-x^2)cos(3x), tol=1e-11", fn() {
    b.keep(
      @quad.quad_tanh_sinh_offset(f_offset, d, abs_tol=1.0e-11, rel_tol=1.0e-11).value,
    ) catch {
      _ => ()
    }
  })
  b.bench(name="quad_osc_pair, exp(x), omega=20, tol=1e-11", fn() {
    try {
      let (rc, _rs) = @quad.quad_osc_pair(
        f_exp,
        20.0,
        d01,
        abs_tol=1.0e-11,
        rel_tol=1.0e-11,
      )
      b.keep(rc.value)
    } catch {
      _ => ()
    }
  })
}
