// Rootfinding for piecewise Chebyshev approximations.

///|
/// Find all real roots of a `PiecewiseChebfun` inside its domain, returned in
/// ascending order.
///
/// Roots are computed independently on each piece with `find_roots`, merged
/// and deduplicated across break points. Candidates are verified against the
/// piecewise evaluation `|pf.eval(r)| <= tol * scale` (where `scale` is the
/// largest coefficient magnitude over all pieces, floored at `1`), which
/// filters pseudo-roots that arise from a jump discontinuity at a break
/// where the function does not actually vanish.
///
/// Raises `InvalidTolerance` for a non-positive or non-finite `tol` and
/// propagates errors from per-piece rootfinding.
pub fn find_roots_piecewise(
  pf : @cheb.PiecewiseChebfun,
  tol? : Double = 1.0e-11,
) -> Array[Double] raise @types.ApproxError {
  @types.check_tol(tol, "find_roots_piecewise")
  let n = pf.num_pieces()
  if n == 0 {
    return []
  }
  let dom = pf.domain()
  let mut scale = 0.0
  for i = 0; i < n; i = i + 1 {
    let m = @types.max_abs(pf.piece(i).coeffs())
    if m > scale {
      scale = m
    }
  }
  let eff_scale = if scale > 1.0 { scale } else { 1.0 }
  let root_tol = tol * eff_scale
  let breaks = pf.breaks()
  let candidates : Array[Double] = []
  for i = 0; i < n; i = i + 1 {
    let left_b = breaks[i]
    let right_b = breaks[i + 1]
    let seg_len = right_b - left_b
    let rs = find_roots(pf.piece(i), tol~)
    for r in rs {
      let mut snapped = r
      // Snap roots within floating-point rounding radius of an interior break
      // to the exact break coordinate. Otherwise a 1-ULP platform difference
      // (e.g. MSVC vs GCC/WASM libm rounding) can push a break root slightly
      // to the left of `breaks[k]`, routing `pf.eval(r)` to the wrong piece.
      if i > 0 {
        let eps_l = 1.0e-12 * (1.0 + Double::abs(left_b))
        let rel_l = 1.0e-11 * seg_len
        let mut snap = if eps_l > rel_l { eps_l } else { rel_l }
        if snap > 1.0e-2 * seg_len {
          snap = 1.0e-2 * seg_len
        }
        if Double::abs(snapped - left_b) <= snap {
          snapped = left_b
        }
      }
      if i + 1 < n {
        let eps_r = 1.0e-12 * (1.0 + Double::abs(right_b))
        let rel_r = 1.0e-11 * seg_len
        let mut snap = if eps_r > rel_r { eps_r } else { rel_r }
        if snap > 1.0e-2 * seg_len {
          snap = 1.0e-2 * seg_len
        }
        if Double::abs(snapped - right_b) <= snap {
          snapped = right_b
        }
      }
      candidates.push(snapped)
    }
  }
  if candidates.length() == 0 {
    return []
  }
  candidates.sort()
  let out : Array[Double] = []
  let dedup_tol = 1.0e-8 * dom.length()
  for r in candidates {
    if !dom.contains(r, tol=1.0e-10 * dom.length()) {
      continue
    }
    let value = Double::abs(pf.eval(r))
    if value > root_tol {
      continue
    }
    if out.length() == 0 || r - out[out.length() - 1] > dedup_tol {
      out.push(r)
    } else {
      let last_idx = out.length() - 1
      if value < Double::abs(pf.eval(out[last_idx])) {
        out[last_idx] = r
      }
    }
  }
  out
}
