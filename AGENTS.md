# AGENTS.md — cheb-approx

This is a pure [MoonBit](https://docs.moonbitlang.com) numerical library for
Chebyshev spectral approximation, adaptive quadrature, AAA rational
approximation, and 1D spectral BVPs (`lhw153766-ctrl/cheb-approx`).

Read this entire file before editing code or running refactors.

## 1. Repository Layout & Strict Acyclic Dependencies

- Module manifest: `moon.mod` (`rr_moon_mod` syntax; do not create `moon.mod.json`).
- Package manifests: `moon.pkg` in each directory (`rr_moon_pkg` syntax).
- Strictly acyclic package graph (do not introduce import cycles):
  - `types/` — `ApproxError`, `Domain`, finiteness & tolerance guards (zero internal deps).
  - `cheb/` — Chebyshev-Lobatto nodes, barycentric eval, direct/FFT DCT-I, Clenshaw, adaptive `Chebfun`, algebra, spectral calculus (`-> types`).
  - `roots/` — colleague matrix, EISPACK `hqr`, Boyd bisection, `find_roots`, `find_extrema` (`-> types, cheb`).
  - `quad/` — Golub-Welsch GL, Gauss-Kronrod G7-K15, QAGS, infinite transforms, Clenshaw-Curtis, Tanh-Sinh & endpoint-offset Tanh-Sinh, Filon-CC oscillatory (`-> types, cheb`).
  - `rational/` — AAA (one-sided Jacobi SVD), AAA-Lawson minimax, Froissart cleanup, analytic poles/residues, real zeros (`-> types`).
  - `bvp/` — Chebyshev differentiation matrix, linear/nonlinear BVPs, shift-and-invert spectral eigenvalue BVP (`-> types, cheb, roots`).
  - `integration/` — cross-method differential verification suite (`for "test"` only).
  - `audit/` — (when added) adversarial edge-case, ill-posed input, and panic-freedom audit tests (`for "test"` only).
  - `examples/*/` — runnable demos (`pkgtype(kind: "executable")`).

## 2. Non-Negotiable Guardrails

1. **Zero external dependencies.** Depend only on `moonbitlang/core`. Never add
   third-party packages to `moon.mod`.
2. **All four targets must stay green.** Every library package and test must
   compile and pass identically on `wasm`, `wasm-gc`, `js`, and `native` with
   zero warnings (`--deny-warn`). Do not introduce filesystem or FFI calls in
   library packages.
3. **Never weaken tests or tolerances.** Do not delete existing assertions,
   skip failing cases, or loosen numerical tolerances (e.g., changing `1e-12` to
   `1e-3`) to make tests pass.
4. **No speculative rewrites of core numerical kernels.** Do not refactor
   `cheb/dct.mbt`, `roots/colleague.mbt`, `quad/gauss_kronrod.mbt`,
   `quad/tanh_sinh.mbt`, `quad/oscillatory.mbt`, `rational/aaa.mbt`,
   `rational/aaa_ext.mbt`, `bvp/spectral_bvp.mbt`, or `bvp/eigen_bvp.mbt`
   unless fixing a verified bug with a minimal failing reproduction test first.
5. **Independent verification for every new algorithm.** New numerical routines
   must be validated against both analytical closed-form solutions and an
   independent second method in `integration/differential_test.mbt`.
6. **Document every real bug caught.** If auditing or coverage testing uncovers
   a real numerical or edge-case bug, add a regression test first, fix it
   minimally, and record the symptom, root cause, and fix in
   `docs/development-log.md`.
7. **Complete public documentation.** Every `pub fn`, `pub struct`, `pub enum`,
   `pub suberror`, and `pub const` must have a `///` doc comment.
8. **Measured claims only.** Every benchmark timing, error bound, evaluation
   count, line count, and test count written into `README.md` or docs must come
   from actually running `moon test`, `moon bench --release`, or
   `moon run examples/...`.

## 3. Coding Conventions & Known Toolchain Pitfalls

- Organize MoonBit files in block style separated by `///|`.
- Explicitly import `"moonbitlang/core/math"` in `moon.pkg` (use `for "test"`
  or `for "wbtest"` when only tests use it) so `--deny-warn` stays clean.
- Avoid deprecated APIs: use `StringBuilder()` (not `StringBuilder::new()`) and
  avoid string interpolation on arrays (`"\{arr}"`).
- Executable examples use `pkgtype(kind: "executable")` in `moon.pkg`.
- Write UTF-8 **without BOM** (a UTF-8 BOM breaks the `moon.mod` lexer).
- Never commit scratch/temporary files (e.g. `uncovered.log`, `*_tmp_test.mbt`).

## 4. Toolchain & Scope Discipline

- Work in **small, single-package, atomic tasks** (one package, one feature, or
  one audit round per commit). Review `git diff --stat` and `.mbti` interface
  changes after every task.
- Check `moon version --all` before formatting. Do **not** mix toolchain-wide
  `moon fmt` migration churn (e.g. `Int` -> `Int32` on newer upstream
  toolchains) with feature or bugfix commits; if migrating the codebase to a
  newer toolchain, do it in a dedicated commit and verify all four targets.

## 5. Mandatory Verification Gate

Run and verify all of these before finishing any task:

```bash
moon info
moon fmt
moon check --target all --deny-warn
moon build --target all
moon test --target all
moon fmt --check
```

For coverage-driven test sprints:

```bash
moon test --enable-coverage -p lhw153766-ctrl/cheb-approx/<pkg>
moon coverage analyze > uncovered.log
# Inspect uncovered.log, then delete it before committing.
```

For performance benchmarks (`bench_test.mbt` using `@bench.T`, hoisting setup
outside the timed closure):

```bash
moon bench -p lhw153766-ctrl/cheb-approx/<pkg> --release
```
