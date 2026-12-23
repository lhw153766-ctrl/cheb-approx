// Piecewise Chebyshev approximation on a partition of a closed interval.
//
// A `PiecewiseChebfun` stores one smooth `Chebfun` per segment between
// strictly increasing break points. It supports construction from explicit
// breaks (`from_breaks`) or automatic recursive splitting for functions with
// kinks, jumps, and other localized non-smoothness (`new_splitting`).

///|
/// Piecewise Chebyshev approximation over a partition
/// `breaks[0] < breaks[1] < ... < breaks[n]` of a closed interval.
///
/// Piece `i` approximates the function on `[breaks[i], breaks[i+1]]`.
/// Evaluation at an interior break uses the piece to its right; evaluation
/// outside the domain extrapolates the first or last piece.
pub struct PiecewiseChebfun {
  domain : @types.Domain
  breaks : Array[Double]
  pieces : Array[Chebfun]
}

///|
/// Validate that `breaks` contains at least two finite, strictly increasing
/// break points.
fn validate_breaks(breaks : Array[Double]) -> Unit raise @types.ApproxError {
  if breaks.length() < 2 {
    raise @types.ApproxError::InvalidDegree(breaks.length())
  }
  for x in breaks {
    if !@types.is_finite(x) {
      raise @types.ApproxError::InvalidDomain(x, x)
    }
  }
  for i = 1; i < breaks.length(); i = i + 1 {
    if !(breaks[i] > breaks[i - 1]) {
      raise @types.ApproxError::InvalidDomain(breaks[i - 1], breaks[i])
    }
  }
}

///|
/// Estimate an absolute machine-noise floor from the global function and
/// coordinate scales: coordinate rounding can be ~eps * max(|a|, |b|), so
/// pieces whose values are much smaller than the global scale cannot meet a
/// purely relative tolerance and should chop at this absolute floor instead.
fn estimate_floor_abs(
  f : (Double) -> Double,
  domain : @types.Domain,
) -> Double raise @types.ApproxError {
  let pts = cheb_points_on(65, domain)
  let mut scale = 0.0
  for x in pts {
    let v = f(x)
    if !@types.is_finite(v) {
      raise @types.ApproxError::NonFiniteValue(
        "PiecewiseChebfun: f produced non-finite value at x=" + x.to_string(),
      )
    }
    let a = Double::abs(v)
    if a > scale {
      scale = a
    }
  }
  let mut coord = Double::abs(domain.a)
  let cb = Double::abs(domain.b)
  if cb > coord {
    coord = cb
  }
  if coord < 1.0 {
    coord = 1.0
  }
  1.0e-15 * (1.0 + scale + coord)
}

///|
/// Construct a `PiecewiseChebfun` from explicit break points by adaptively
/// building one `Chebfun` per segment `[breaks[i], breaks[i+1]]`.
///
/// Within each segment the grid doubles from 16 Lobatto nodes up to
/// `max_degree`; endpoint anomalies from jumps at segment boundaries are
/// replaced by one-sided polynomial limits.
///
/// Raises `InvalidDegree` for fewer than two breaks or an out-of-range degree,
/// `InvalidDomain` for non-finite or non-increasing breaks, and
/// `NonFiniteValue` if `f` produces non-finite values while sampling.
pub fn PiecewiseChebfun::from_breaks(
  f : (Double) -> Double,
  breaks : Array[Double],
  tol? : Double = 1.0e-13,
  max_degree? : Int = 4096,
) -> PiecewiseChebfun raise @types.ApproxError {
  @types.check_tol(tol, "PiecewiseChebfun::from_breaks")
  if max_degree < 1 || max_degree > @types.MAX_DEGREE {
    raise @types.ApproxError::InvalidDegree(max_degree)
  }
  validate_breaks(breaks)
  let b = breaks.copy()
  let overall = @types.Domain::new(b[0], b[b.length() - 1])
  let floor_abs = estimate_floor_abs(f, overall)
  let pieces : Array[Chebfun] = []
  for i = 0; i < b.length() - 1; i = i + 1 {
    let seg = @types.Domain::new(b[i], b[i + 1])
    pieces.push(build_piece_adaptive(f, seg, tol, max_degree, floor_abs))
  }
  { domain: overall, breaks: b, pieces, }
}

///|
/// Extrapolate the Chebyshev-Lobatto interpolant to the endpoint at index
/// `skip` (0 or `vals.length() - 1`) using all other nodes.
///
/// Uses the exact barycentric weights `(-1)^j * delta_j` of the Lobatto grid;
/// removing one node leaves weights proportional to the original weights, so
/// the extrapolated value is simply the weighted average
/// `sum_{j != skip} w_j f_j / sum_{j != skip} w_j` without any division by
/// small node differences.
fn extrapolate_endpoint(vals : Array[Double], skip : Int) -> Double {
  let n = vals.length()
  let mut num = 0.0
  let mut den = 0.0
  for j = 0; j < n; j = j + 1 {
    if j == skip {
      continue
    }
    let mut w = if j % 2 == 0 { 1.0 } else { -1.0 }
    if j == 0 || j == n - 1 {
      w = 0.5 * w
    }
    num = num + w * vals[j]
    den = den + w
  }
  if den == 0.0 {
    vals[skip]
  } else {
    num / den
  }
}

///|
/// Try to chop a sampled Chebyshev-Lobatto value array into a converged
/// `Chebfun` on `seg`; returns `None` when the tail has not settled to `tol`
/// (or to the absolute noise floor `floor_abs` when the local function scale
/// is tiny relative to coordinate rounding).
fn build_from_vals(
  vals : Array[Double],
  tol : Double,
  seg : @types.Domain,
  floor_abs : Double,
) -> Chebfun? raise @types.ApproxError {
  let n = vals.length()
  let coeffs = vals_to_coeffs(vals)
  let coeff_scale = @types.max_abs(coeffs)
  if coeff_scale <= floor_abs {
    return Some(Chebfun::from_coeffs([coeffs[0]], domain=seg))
  }
  let noise_tol = floor_abs / coeff_scale
  let capped = if noise_tol < 0.25 { noise_tol } else { 0.25 }
  let tol_eff = if capped > tol { capped } else { tol }
  let chop = standard_chop(coeffs, tol_eff)
  if chop < n {
    let trimmed : Array[Double] = Array::make(chop, 0.0)
    for k = 0; k < chop; k = k + 1 {
      trimmed[k] = coeffs[k]
    }
    return Some(Chebfun::from_coeffs(trimmed, domain=seg))
  }
  None
}

///|
/// Try to build a converged `Chebfun` from sampled Lobatto values, first
/// directly and then with endpoint values replaced by one-sided polynomial
/// limits (which recovers one-sided limits of jump discontinuities at segment
/// endpoints).
fn try_build_with_repairs(
  vals : Array[Double],
  tol : Double,
  seg : @types.Domain,
  floor_abs : Double,
) -> Chebfun? raise @types.ApproxError {
  let n = vals.length()
  match build_from_vals(vals, tol, seg, floor_abs) {
    Some(cf) => return Some(cf)
    None => ()
  }
  if n < 3 {
    return None
  }
  // Endpoint j=0 is the right endpoint (t=+1); j=n-1 is the left endpoint.
  let lv = extrapolate_endpoint(vals, 0)
  let rv = extrapolate_endpoint(vals, n - 1)
  if @types.is_finite(lv) && lv != vals[0] {
    let v = vals.copy()
    v[0] = lv
    match build_from_vals(v, tol, seg, floor_abs) {
      Some(cf) => return Some(cf)
      None => ()
    }
  }
  if @types.is_finite(rv) && rv != vals[n - 1] {
    let v = vals.copy()
    v[n - 1] = rv
    match build_from_vals(v, tol, seg, floor_abs) {
      Some(cf) => return Some(cf)
      None => ()
    }
  }
  // Sequential repairs for pieces with anomalies at both endpoints.
  if @types.is_finite(lv) {
    let v = vals.copy()
    v[0] = lv
    let rv2 = extrapolate_endpoint(v, n - 1)
    if @types.is_finite(rv2) {
      v[n - 1] = rv2
      match build_from_vals(v, tol, seg, floor_abs) {
        Some(cf) => return Some(cf)
        None => ()
      }
    }
  }
  if @types.is_finite(rv) {
    let v = vals.copy()
    v[n - 1] = rv
    let lv2 = extrapolate_endpoint(v, 0)
    if @types.is_finite(lv2) {
      v[0] = lv2
      match build_from_vals(v, tol, seg, floor_abs) {
        Some(cf) => return Some(cf)
        None => ()
      }
    }
  }
  None
}

///|
/// Sample `f` on `n` Chebyshev-Lobatto points.
fn sample_lobatto(
  f : (Double) -> Double,
  seg : @types.Domain,
  n : Int,
) -> Array[Double] raise @types.ApproxError {
  let pts = cheb_points_on(n, seg)
  let vals : Array[Double] = Array::make(n, 0.0)
  for j = 0; j < n; j = j + 1 {
    let v = f(pts[j])
    if !@types.is_finite(v) {
      raise @types.ApproxError::NonFiniteValue(
        "PiecewiseChebfun: f produced non-finite value at x=" +
        pts[j].to_string(),
      )
    }
    vals[j] = v
  }
  vals
}

///|
/// Attempt to approximate `f` on `seg` with a single Chebfun of degree at
/// most `max_degree`, allowing one-sided endpoint limits.
fn build_piece_attempt(
  f : (Double) -> Double,
  seg : @types.Domain,
  tol : Double,
  max_degree : Int,
  floor_abs : Double,
) -> Chebfun? raise @types.ApproxError {
  let vals = sample_lobatto(f, seg, max_degree + 1)
  try_build_with_repairs(vals, tol, seg, floor_abs)
}

///|
/// Adaptively build one piece by doubling the Lobatto grid size from 16 up to
/// `max_degree`, accepting the first converged (possibly repaired) sample.
/// If `max_degree` is exhausted, returns the trimmed coefficients of the
/// final sample, matching `Chebfun::new`'s fallback behavior.
fn build_piece_adaptive(
  f : (Double) -> Double,
  seg : @types.Domain,
  tol : Double,
  max_degree : Int,
  floor_abs : Double,
) -> Chebfun raise @types.ApproxError {
  let mut m = 16
  if m > max_degree {
    m = max_degree
  }
  let mut last_vals : Array[Double] = [0.0]
  while true {
    let vals = sample_lobatto(f, seg, m + 1)
    last_vals = vals
    match try_build_with_repairs(vals, tol, seg, floor_abs) {
      Some(cf) => return cf
      None => ()
    }
    if m >= max_degree {
      break
    }
    let next_m = m * 2
    m = if next_m > max_degree { max_degree } else { next_m }
  }
  let coeffs = vals_to_coeffs(last_vals)
  let scale = @types.max_abs(coeffs)
  let mut abs_cut = tol * scale
  if floor_abs > abs_cut {
    abs_cut = floor_abs
  }
  let trimmed = trim_coeffs(coeffs, abs_cut)
  Chebfun::from_coeffs(trimmed, domain=seg)
}

///|
/// Choose a split point for a segment whose single-piece approximation failed.
///
/// Probes a uniform grid to find the cell with the largest value variation,
/// then bisects inside that cell toward the transition. This lands near a
/// kink (accelerating convergence) or exactly on a jump threshold (so that
/// endpoint limits recover the one-sided branches).
fn choose_split_point(
  f : (Double) -> Double,
  seg : @types.Domain,
) -> Double raise @types.ApproxError {
  let mid = seg.midpoint()
  let len = seg.length()
  let probes = 33
  let denom = (probes - 1).to_double()
  let vals : Array[Double] = Array::make(probes, 0.0)
  for i = 0; i < probes; i = i + 1 {
    let x = seg.a + len * i.to_double() / denom
    let v = f(x)
    if !@types.is_finite(v) {
      raise @types.ApproxError::NonFiniteValue(
        "PiecewiseChebfun: f produced non-finite value at x=" + x.to_string(),
      )
    }
    vals[i] = v
  }
  // Detect a localized jump / steep transition from first differences.
  let mut max_d1 = 0.0
  let mut max_d1_i = -1
  let mut sum_d1 = 0.0
  for i = 0; i < probes - 1; i = i + 1 {
    let d = Double::abs(vals[i + 1] - vals[i])
    sum_d1 = sum_d1 + d
    if d > max_d1 {
      max_d1 = d
      max_d1_i = i
    }
  }
  if max_d1 == 0.0 {
    return mid
  }
  let avg_d1 = sum_d1 / (probes - 1).to_double()
  let val_scale = 1.0 + @types.max_abs(vals)
  if max_d1 > 8.0 * avg_d1 && max_d1 > 1.0e-14 * val_scale {
    let lo = seg.a + len * max_d1_i.to_double() / denom
    let hi = seg.a + len * (max_d1_i + 1).to_double() / denom
    let vlo = vals[max_d1_i]
    let vhi = vals[max_d1_i + 1]
    if vlo != vhi {
      let mut l = lo
      let mut h = hi
      for _it = 0; _it < 60; _it = _it + 1 {
        let m = 0.5 * (l + h)
        if m <= l || m >= h {
          break
        }
        let vm = f(m)
        if !@types.is_finite(vm) {
          raise @types.ApproxError::NonFiniteValue(
            "PiecewiseChebfun: f produced non-finite value at x=" +
            m.to_string(),
          )
        }
        if Double::abs(vm - vlo) <= Double::abs(vm - vhi) {
          l = m
        } else {
          h = m
        }
      }
      let s = 0.5 * (l + h)
      if s > seg.a && s < seg.b {
        return s
      }
    }
  }
  // Detect a localized kink (slope jump) from second differences.
  let mut max_d2 = 0.0
  let mut max_d2_i = 1
  let mut sum_d2 = 0.0
  for i = 1; i < probes - 1; i = i + 1 {
    let d = Double::abs(vals[i - 1] - 2.0 * vals[i] + vals[i + 1])
    sum_d2 = sum_d2 + d
    if d > max_d2 {
      max_d2 = d
      max_d2_i = i
    }
  }
  let avg_d2 = sum_d2 / (probes - 2).to_double()
  if max_d2 > 0.0 && max_d2 > 8.0 * avg_d2 {
    let x = seg.a + len * max_d2_i.to_double() / denom
    if x > seg.a && x < seg.b {
      return x
    }
  }
  mid
}

///|
/// Adaptively approximate `f` on `domain`, recursively splitting segments
/// whose Chebyshev tail fails to converge to `tol` within `max_piece_degree`.
///
/// Each candidate segment is sampled on `max_piece_degree + 1`
/// Chebyshev-Lobatto points and accepted when `standard_chop` confirms
/// convergence; otherwise it is split and the two children are processed in
/// order. Endpoint anomalies from jump discontinuities are repaired using
/// one-sided polynomial limits. Common break points (kinks such as `|x|`,
/// jumps such as `sign(x)` or step functions) are located automatically.
///
/// Raises `MaxEvaluationsExceeded` if more than `max_splits` bisections would
/// be required, `InvalidDegree` for invalid degree/split limits, and
/// `NonFiniteValue` if `f` produces a non-finite value.
pub fn PiecewiseChebfun::new_splitting(
  f : (Double) -> Double,
  domain : @types.Domain,
  tol? : Double = 1.0e-13,
  max_splits? : Int = 128,
  max_piece_degree? : Int = 256,
) -> PiecewiseChebfun raise @types.ApproxError {
  @types.check_tol(tol, "PiecewiseChebfun::new_splitting")
  if max_piece_degree < 1 || max_piece_degree > @types.MAX_DEGREE {
    raise @types.ApproxError::InvalidDegree(max_piece_degree)
  }
  if max_splits < 0 {
    raise @types.ApproxError::InvalidDegree(max_splits)
  }
  let floor_abs = estimate_floor_abs(f, domain)
  let stack : Array[@types.Domain] = [domain]
  let leaves : Array[Chebfun] = []
  let mut splits_used = 0
  while stack.length() > 0 {
    let seg = match stack.pop() {
      Some(s) => s
      None => break
    }
    match build_piece_attempt(f, seg, tol, max_piece_degree, floor_abs) {
      Some(cf) => leaves.push(cf)
      None => {
        if splits_used >= max_splits {
          raise @types.ApproxError::MaxEvaluationsExceeded(
            max_splits,
            seg.length(),
          )
        }
        let s = choose_split_point(f, seg)
        if !(s > seg.a && s < seg.b) {
          raise @types.ApproxError::NotConverged(
            "PiecewiseChebfun::new_splitting: unable to split segment",
          )
        }
        let (left, right) = seg.split(s)
        splits_used = splits_used + 1
        // Push right first so left is popped and processed first.
        stack.push(right)
        stack.push(left)
      }
    }
  }
  let b : Array[Double] = []
  for cf in leaves {
    let d = cf.domain()
    if b.length() == 0 {
      b.push(d.a)
    }
    b.push(d.b)
  }
  let overall = @types.Domain::new(b[0], b[b.length() - 1])
  { domain: overall, breaks: b, pieces: leaves, }
}

///|
/// Overall domain `[breaks[0], breaks[last]]`.
pub fn PiecewiseChebfun::domain(self : PiecewiseChebfun) -> @types.Domain {
  self.domain
}

///|
/// Number of Chebyshev pieces (`breaks.length() - 1`).
pub fn PiecewiseChebfun::num_pieces(self : PiecewiseChebfun) -> Int {
  self.pieces.length()
}

///|
/// Copy of the break-point array.
pub fn PiecewiseChebfun::breaks(self : PiecewiseChebfun) -> Array[Double] {
  self.breaks.copy()
}

///|
/// Return the `index`-th piece (`0 <= index < num_pieces()`).
///
/// Raises `InvalidDegree` when `index` is out of range.
pub fn PiecewiseChebfun::piece(
  self : PiecewiseChebfun,
  index : Int,
) -> Chebfun raise @types.ApproxError {
  if index < 0 || index >= self.pieces.length() {
    raise @types.ApproxError::InvalidDegree(index)
  }
  self.pieces[index]
}

///|
/// Locate the index of the piece used for evaluation at `x`.
///
/// Interior breaks belong to the piece on their right; points at or beyond
/// the outer endpoints use the first or last piece.
fn PiecewiseChebfun::locate(self : PiecewiseChebfun, x : Double) -> Int {
  let last = self.pieces.length() - 1
  if x <= self.breaks[0] {
    return 0
  }
  if x >= self.breaks[self.breaks.length() - 1] {
    return last
  }
  let mut lo = 0
  let mut hi = last
  while lo < hi {
    let mid = (lo + hi + 1) / 2
    if self.breaks[mid] <= x {
      lo = mid
    } else {
      hi = mid - 1
    }
  }
  lo
}

///|
/// Evaluate the piecewise approximation at `x` using the piece containing `x`.
///
/// Values at interior break points come from the piece on the right (i.e.
/// the right-hand limit for jump discontinuities). Points outside the domain
/// extrapolate the nearest end piece.
pub fn PiecewiseChebfun::eval(self : PiecewiseChebfun, x : Double) -> Double {
  let idx = self.locate(x)
  self.pieces[idx].eval(x)
}

///|
/// Piecewise derivative: differentiate each piece independently.
pub fn PiecewiseChebfun::diff(self : PiecewiseChebfun) -> PiecewiseChebfun {
  let out : Array[Chebfun] = []
  for p in self.pieces {
    out.push(p.diff())
  }
  { domain: self.domain, breaks: self.breaks.copy(), pieces: out, }
}

///|
/// Piecewise antiderivative `F(x) = integral_{breaks[0]}^x f(s) ds` that is
/// continuous across break points.
///
/// Each piece is the exact `Chebfun::cumsum` of the corresponding piece,
/// shifted by the accumulated integral over all preceding pieces.
pub fn PiecewiseChebfun::cumsum(self : PiecewiseChebfun) -> PiecewiseChebfun {
  let out : Array[Chebfun] = []
  let mut offset = 0.0
  for p in self.pieces {
    let cs = p.cumsum()
    let coeffs = cs.coeffs.copy()
    coeffs[0] = coeffs[0] + offset
    out.push({ coeffs, domain: cs.domain, })
    offset = offset + p.definite_integral()
  }
  { domain: self.domain, breaks: self.breaks.copy(), pieces: out, }
}

///|
/// Definite integral over the whole domain, summing the pieces' exact
/// Clenshaw-Curtis integrals.
pub fn PiecewiseChebfun::definite_integral(self : PiecewiseChebfun) -> Double {
  let mut acc = 0.0
  for p in self.pieces {
    acc = acc + p.definite_integral()
  }
  acc
}

///|
/// Scalar multiplication `alpha * f` applied piecewise.
///
/// Raises `NonFiniteValue` if `alpha` is not finite.
pub fn PiecewiseChebfun::scale(
  self : PiecewiseChebfun,
  alpha : Double,
) -> PiecewiseChebfun raise @types.ApproxError {
  if !@types.is_finite(alpha) {
    raise @types.ApproxError::NonFiniteValue(
      "PiecewiseChebfun::scale: scalar is not finite",
    )
  }
  let out : Array[Chebfun] = []
  for p in self.pieces {
    out.push(p.scale(alpha))
  }
  { domain: self.domain, breaks: self.breaks.copy(), pieces: out, }
}

///|
/// Merge the break grids of two `PiecewiseChebfun`s on matching domains.
///
/// Raises `DimensionMismatch` when the overall domains do not match.
fn merge_breaks(
  a : PiecewiseChebfun,
  b : PiecewiseChebfun,
  op : String,
) -> Array[Double] raise @types.ApproxError {
  if !a.domain.approx_eq(b.domain) {
    raise @types.ApproxError::DimensionMismatch(op + ": domains do not match")
  }
  let dom = a.domain
  let tol_b = 1.0e-12 * dom.length()
  let all : Array[Double] = []
  for x in a.breaks {
    all.push(x)
  }
  for x in b.breaks {
    all.push(x)
  }
  all.sort()
  let merged : Array[Double] = [dom.a]
  for x in all {
    if x <= dom.a + tol_b || x >= dom.b - tol_b {
      continue
    }
    if x - merged[merged.length() - 1] > tol_b {
      merged.push(x)
    }
  }
  merged.push(dom.b)
  merged
}

///|
/// Piecewise sum `f + g`, refining the break grid to the union of both
/// operands' breaks and rebuilding one `Chebfun` per merged segment.
///
/// Raises `DimensionMismatch` if the domains differ and propagates errors
/// from building the merged pieces.
pub fn PiecewiseChebfun::add(
  self : PiecewiseChebfun,
  other : PiecewiseChebfun,
  tol? : Double = 1.0e-13,
  max_degree? : Int = 4096,
) -> PiecewiseChebfun raise @types.ApproxError {
  @types.check_tol(tol, "PiecewiseChebfun::add")
  let merged = merge_breaks(self, other, "PiecewiseChebfun::add")
  let out : Array[Chebfun] = []
  for i = 0; i < merged.length() - 1; i = i + 1 {
    let seg = @types.Domain::new(merged[i], merged[i + 1])
    let probe = seg.midpoint()
    let p1 = self.pieces[self.locate(probe)]
    let p2 = other.pieces[other.locate(probe)]
    let cf = Chebfun::new(
      x => p1.eval(x) + p2.eval(x),
      domain=seg,
      tol~,
      max_degree~,
    )
    out.push(cf)
  }
  { domain: self.domain, breaks: merged, pieces: out, }
}

///|
/// Piecewise difference `f - g`, refining the break grid to the union of both
/// operands' breaks and rebuilding one `Chebfun` per merged segment.
///
/// Raises `DimensionMismatch` if the domains differ and propagates errors
/// from building the merged pieces.
pub fn PiecewiseChebfun::sub(
  self : PiecewiseChebfun,
  other : PiecewiseChebfun,
  tol? : Double = 1.0e-13,
  max_degree? : Int = 4096,
) -> PiecewiseChebfun raise @types.ApproxError {
  @types.check_tol(tol, "PiecewiseChebfun::sub")
  let merged = merge_breaks(self, other, "PiecewiseChebfun::sub")
  let out : Array[Chebfun] = []
  for i = 0; i < merged.length() - 1; i = i + 1 {
    let seg = @types.Domain::new(merged[i], merged[i + 1])
    let probe = seg.midpoint()
    let p1 = self.pieces[self.locate(probe)]
    let p2 = other.pieces[other.locate(probe)]
    let cf = Chebfun::new(
      x => p1.eval(x) - p2.eval(x),
      domain=seg,
      tol~,
      max_degree~,
    )
    out.push(cf)
  }
  { domain: self.domain, breaks: merged, pieces: out, }
}
