// Chebyshev spectral approximation, adaptive quadrature, AAA rational
// approximation, and 1D spectral BVP solver for MoonBit.

name = "lhw153766-ctrl/cheb-approx"

version = "0.3.1"

readme = "README.md"

repository = "https://github.com/lhw153766-ctrl/cheb-approx"

license = "Apache-2.0"

keywords = [
  "chebyshev",
  "approximation",
  "piecewise",
  "quadrature",
  "gauss-kronrod",
  "tanh-sinh",
  "gauss-jacobi",
  "gauss-laguerre",
  "gauss-hermite",
  "2d-quadrature",
  "oscillatory",
  "rational",
  "aaa",
  "bvp",
  "eigenvalue-bvp",
  "spectral",
  "numerical",
]

description = "Chebyshev spectral function approximation (adaptive and piecewise auto-splitting), adaptive and weighted quadrature (Gauss-Kronrod, Clenshaw-Curtis, Tanh-Sinh, Gauss-Jacobi/Laguerre/Hermite, Filon oscillatory, 2D nested), AAA rational approximation with analytic derivatives and residues, and 1D spectral BVP/eigenvalue solvers in pure MoonBit."

preferred_target = "wasm"

supported_targets = "all"
