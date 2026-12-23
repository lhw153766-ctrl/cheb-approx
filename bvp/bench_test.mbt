// Benchmarks for the 1D spectral BVP solvers.
//
// Each benchmark times a full solve (setup collocation matrices, factor or
// Newton iterations, and reconstruct the solution Chebfun). The closure
// arguments and domains are hoisted outside the timed closures.
//
// Run with:
//
//   moon bench --target wasm-gc --release

///|
test "bench linear, nonlinear, and eigenvalue BVP solvers" (b : @bench.T) {
  let d01 = @types.Domain::new(0.0, 1.0)
  let dpi = @types.Domain::new(0.0, @math.PI)
  let a2_lin = fn(_x : Double) -> Double { 1.0 }
  let a1_lin = fn(_x : Double) -> Double { 0.0 }
  let a0_lin = fn(_x : Double) -> Double { -1.0 }
  let rhs_lin = fn(_x : Double) -> Double { 0.0 }
  let nl_fn = fn(
    _x : Double,
    u : Double,
    _up : Double,
    upp : Double,
  ) -> Double {
    upp + @math.exp(u)
  }
  let guess = fn(x : Double) -> Double { 0.5 * x * (1.0 - x) }
  let a2_eig = fn(_x : Double) -> Double { -1.0 }
  let zero_fn = fn(_x : Double) -> Double { 0.0 }
  b.bench(name="solve_linear_bvp u''-u=0 on [0,1]", fn() {
    b.keep(
      @bvp.solve_linear_bvp(
        a2_lin,
        a1_lin,
        a0_lin,
        rhs_lin,
        d01,
        @bvp.BoundaryCond::Dirichlet(0.0),
        @bvp.BoundaryCond::Dirichlet(@math.sinh(1.0)),
        tol=1.0e-11,
      ).degree,
    ) catch {
      _ => ()
    }
  })
  b.bench(name="solve_nonlinear_bvp Bratu on [0,1], n=33", fn() {
    b.keep(
      @bvp.solve_nonlinear_bvp(
        nl_fn,
        d01,
        @bvp.BoundaryCond::Dirichlet(0.0),
        @bvp.BoundaryCond::Dirichlet(0.0),
        guess,
        n=33,
        tol=1.0e-11,
      ).degree,
    ) catch {
      _ => ()
    }
  })
  b.bench(name="solve_eigen_bvp -u''=lambda u on [0,pi], k=4, n=37", fn() {
    b.keep(
      @bvp.solve_eigen_bvp(
        a2_eig,
        zero_fn,
        zero_fn,
        dpi,
        @bvp.BoundaryCond::Dirichlet(0.0),
        @bvp.BoundaryCond::Dirichlet(0.0),
        k=4,
        n=37,
      ).eigenvalues.length(),
    ) catch {
      _ => ()
    }
  })
}
