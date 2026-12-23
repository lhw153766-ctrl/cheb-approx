// Benchmarks for AAA rational approximation and construction/evaluation
// against an adaptive Chebfun on the sharp Runge spike
//   f(x) = 1 / (1 + 1000 x^2),  x in [-1, 1].
//
// All sample arrays and approximants used for evaluation timings are built
// outside the timed closures.
//
// Run with:
//
//   moon bench --target wasm-gc --release

///|
fn bench_runge_spike(x : Double) -> Double {
  1.0 / (1.0 + 1000.0 * x * x)
}

///|
test "bench aaa versus aaa_lawson versus Chebfun on Runge spike" (b : @bench.T) {
  let n = 201
  let z : Array[Double] = Array::makei(n, i => {
    -1.0 + 2.0 * i.to_double() / (n - 1).to_double()
  })
  let fz : Array[Double] = Array::makei(n, i => bench_runge_spike(z[i]))
  let d = @types.Domain::unit()
  let x0 = 0.123456789
  b.bench(name="aaa construct Runge spike (201 samples)", fn() {
    b.keep(@rational.aaa(z, fz, tol=1.0e-12, max_terms=12).degree()) catch {
      _ => ()
    }
  })
  b.bench(name="aaa_lawson construct Runge spike (201 samples)", fn() {
    b.keep(
      @rational.aaa_lawson(z, fz, tol=1.0e-12, max_terms=12, lawson_steps=10).degree(),
    ) catch {
      _ => ()
    }
  })
  b.bench(name="Chebfun::new construct Runge spike", fn() {
    b.keep(
      @cheb.Chebfun::new(
        bench_runge_spike,
        domain=d,
        tol=1.0e-13,
        max_degree=512,
      ).degree(),
    ) catch {
      _ => ()
    }
  })
  let a = @rational.aaa(z, fz, tol=1.0e-12, max_terms=12)
  let law = @rational.aaa_lawson(
    z,
    fz,
    tol=1.0e-12,
    max_terms=12,
    lawson_steps=10,
  )
  let cf = @cheb.Chebfun::new(
    bench_runge_spike,
    domain=d,
    tol=1.0e-13,
    max_degree=512,
  )
  b.bench(name="aaa eval Runge spike", fn() { b.keep(a.eval(x0)) })
  b.bench(name="aaa_lawson eval Runge spike", fn() { b.keep(law.eval(x0)) })
  b.bench(name="Chebfun eval Runge spike", fn() { b.keep(cf.eval(x0)) })
}
