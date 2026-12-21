// =============================================================================
//  gauss-steps · Gaussian elimination, step by step, for Typst
//
//  Public functions:
//    · row-ops(..ops, ...)        — an arrow (or `~`) carrying any number of row
//        operations, above and below, for chains of matrices written by hand.
//    · inverse(rows, ...)         — the inverse by Gauss–Jordan on (A | I).
//    · gauss(rows, ...)           — row-reduces a matrix (optionally augmented)
//        to echelon form and draws the whole chain of matrices joined by `~`,
//        with the row operations written over each step. For a linear system it
//        appends the discussion (Rouché–Frobenius) and the solution.
//    · linear-system(rows, ...)   — writes an augmented matrix as a system of
//        equations with aligned columns (handy for exam statements).
//
//  It COMPUTES: you pass the matrix, it chooses the pivots, does the arithmetic
//  and annotates every operation. All arithmetic is EXACT (rational), within
//  Typst's integer limits.
//
//  "Teacher style" (`style: "integer"`, the default) works the way it is done on
//  the blackboard: integer combinations (F₂ → 3F₂ − 2F₁ instead of
//  F₂ → F₂ − ⅔F₁), a row starting with 1 is swapped up to position (1,1) when
//  there is one, rows whose entries share a factor are simplified (F₃ → ½F₃),
//  and fractions are left for the very end (Gauss–Jordan makes the pivots 1 in
//  its last step). `style: "fraction"` uses the textbook algorithm.
//
//  No dependencies. Public API in English; rendered words are localizable via
//  `lang` ("en" default, "es").
// =============================================================================

#let _blue = rgb("#2e5fa3")

// ---- exact rational numbers: (num, den), den > 0, always reduced ------------
// (Same conventions and input rules as the author's `stair-division` package.)

#let _gcd(a, b) = {
  a = calc.abs(a); b = calc.abs(b)
  while b != 0 { let t = calc.rem(a, b); a = b; b = t }
  if a == 0 { 1 } else { a }
}

#let _lcm(a, b) = calc.quo(calc.abs(a * b), _gcd(a, b))

#let _mkfrac(n, d) = {
  assert(d != 0, message: "gauss-steps: zero denominator")
  if d < 0 { n = -n; d = -d }
  let g = _gcd(n, d)
  (calc.quo(n, g), calc.quo(d, g))
}

// Find a simple fraction whose division reproduces the received float exactly.
// Rejects instead of rounding to a nearby fraction.
#let _float-to-frac(x) = {
  let maxden = 10000
  let maxnum = 9007199254740991 // 2^53 - 1
  let a = calc.abs(x)
  assert(x == x and a != calc.inf, message: "gauss-steps: number must be finite")
  let neg = x < 0
  let h1 = 1; let h2 = 0
  let k1 = 0; let k2 = 1
  let b = a
  for _ in range(40) {
    if b > maxnum or (k1 > 0 and b > maxden) { break }
    let ai = int(calc.floor(b))
    if h1 > 0 and ai > calc.quo(maxnum - h2, h1) { break }
    let h0 = ai * h1 + h2
    let k0 = ai * k1 + k2
    if k0 > maxden { break }
    if h0 / k0 == a {
      return _mkfrac((if neg { -1 } else { 1 }) * h0, k0)
    }
    let fr = b - ai
    if fr == 0 { break }
    b = 1 / fr
    h2 = h1; h1 = h0
    k2 = k1; k1 = k0
  }
  panic("gauss-steps: cannot represent " + repr(x) + " as a simple fraction — pass it as a string, e.g. \"1/3\".")
}

// Coerce an input value to a reduced fraction: int, "a/b" / "a" string, or a
// float that round-trips to a simple fraction.
#let _tofrac(v) = {
  let t = type(v)
  if t == int { (v, 1) } else if t == float { _float-to-frac(v) } else if t == str {
    let s = v.trim()
    assert(s.contains(regex("^[+-]?[0-9]+(?:\\s*/\\s*[+-]?[0-9]+)?$")),
      message: "gauss-steps: expected an integer or a fraction with one slash, got " + repr(v))
    if "/" in s {
      let p = s.split("/")
      _mkfrac(int(p.at(0).trim()), int(p.at(1).trim()))
    } else { (int(s), 1) }
  } else { panic("gauss-steps: unsupported number " + repr(v)) }
}

#let _fadd(x, y) = _mkfrac(x.at(0) * y.at(1) + y.at(0) * x.at(1), x.at(1) * y.at(1))
#let _fmul(x, y) = _mkfrac(x.at(0) * y.at(0), x.at(1) * y.at(1))
#let _fneg(x) = (-x.at(0), x.at(1))
#let _fsub(x, y) = _fadd(x, _fneg(y))
#let _fdiv(x, y) = {
  assert(y.at(0) != 0, message: "gauss-steps: division by zero")
  _mkfrac(x.at(0) * y.at(1), x.at(1) * y.at(0))
}
#let _fzero(f) = f.at(0) == 0
#let _fone(f) = f.at(0) == 1 and f.at(1) == 1
#let _funit(f) = f.at(1) == 1 and calc.abs(f.at(0)) == 1
#let _fint(f) = f.at(1) == 1
// |x| < |y|
#let _fless-abs(x, y) = calc.abs(x.at(0)) * y.at(1) < calc.abs(y.at(0)) * x.at(1)

// A fraction's MAGNITUDE as a math string fragment: "3" or "frac(1, 2)".
#let _fabs-str(f) = {
  let n = calc.abs(f.at(0))
  if f.at(1) == 1 { str(n) } else { "frac(" + str(n) + ", " + str(f.at(1)) + ")" }
}
#let _fstr(f) = (if f.at(0) < 0 { "-" } else { "" }) + _fabs-str(f)
// A signed fraction as math content.
#let _fnum(f) = eval(_fstr(f), mode: "math")

// ---- row arithmetic ----------------------------------------------------------

// a·R + b·S, entry by entry.
#let _row-comb(a, R, b, S) = R.zip(S).map(((u, v)) => _fadd(_fmul(a, u), _fmul(b, v)))
#let _row-scale(k, R) = R.map(u => _fmul(k, u))
#let _row-zero(R) = R.all(_fzero)

// Choose the pivot row for column `c`, looking at rows r, r+1, … Deterministic.
// Returns none if the column is zero from row r down.
//
// `rule` says when to swap rows to get a better pivot:
//   "first" — only for the FIRST pivot (position 1,1): bring up a row whose entry
//             is 1 if there is one; otherwise go on with what is there. Later
//             pivots are kept as they are.
//   "unit"  — for every pivot: keep a ±1, otherwise bring up the first ±1.
//   "none"  — never swap for convenience.
// Whatever the rule, a zero in the pivot position forces a swap: with the first
// row holding a 1 if any, then a −1, then the smallest nonzero |entry|.
#let _choose-pivot(M, r, c, rule: "first") = {
  let cands = range(r, M.len()).filter(i => not _fzero(M.at(i).at(c)))
  if cands.len() == 0 { return none }
  let cur = M.at(r).at(c)
  let ones = cands.filter(i => M.at(i).at(c) == (1, 1))
  let units = cands.filter(i => _funit(M.at(i).at(c)))
  if not _fzero(cur) {
    if rule == "first" and r == 0 and cur != (1, 1) and ones.len() > 0 { return ones.at(0) }
    if rule == "unit" and not _funit(cur) and units.len() > 0 { return units.at(0) }
    return r
  }
  if ones.len() > 0 { return ones.at(0) }
  if units.len() > 0 { return units.at(0) }
  let best = cands.at(0)
  for i in cands {
    if _fless-abs(M.at(i).at(c), M.at(best).at(c)) { best = i }
  }
  best
}

// Integer-style simplification of one row: if every entry is an integer and they
// share a factor g > 1, return g; otherwise 1.
#let _row-gcd(R) = {
  if not R.all(_fint) or _row-zero(R) { return 1 }
  R.filter(f => not _fzero(f)).fold(0, (acc, f) => if acc == 0 { calc.abs(f.at(0)) } else { _gcd(acc, f.at(0)) })
}

// The factor that simplifies an integer row, or none: 1/g, with the sign chosen
// so that the row's first nonzero entry ends up positive (F₃ → −F₃/2).
#let _simplifier(R) = {
  let g = _row-gcd(R)
  if g <= 1 { return none }
  let lead = R.find(f => not _fzero(f))
  (if lead.at(0) < 0 { -1 } else { 1 }, g)
}

// Integer combination that clears `a` using the pivot `p` (both fractions):
// Fᵢ → (p/g)·Fᵢ − (a/g)·Fᵣ with g = gcd, and the coefficient of Fᵢ positive.
// Fraction style (or non-integer entries): Fᵢ → Fᵢ − (a/p)·Fᵣ.
#let _clear-coefs(p, a, style) = {
  if style == "integer" and _fint(p) and _fint(a) {
    let g = _gcd(p.at(0), a.at(0))
    let s = if p.at(0) < 0 { -1 } else { 1 }
    ((s * calc.quo(p.at(0), g), 1), (-s * calc.quo(a.at(0), g), 1))
  } else {
    ((1, 1), _fneg(_fdiv(a, p)))
  }
}

// Row reduction, step by step.
//
// - M0: matrix as an array of rows of fractions.
// - ncoef: number of coefficient columns. Gauss stops there; Gauss–Jordan
//   reduces the entire matrix, including any right-hand-side columns.
// - style: "integer" (no fractions until the very end) or "fraction".
// - simplify: divide rows by the common factor of their entries ("integer" only).
// - proportional: a row that is k times the pivot row is annotated "Fᵢ = k·Fᵣ"
//   and becomes a zero row.
// - method: "gauss" (row-echelon form) or "gauss-jordan" (reduced form: zeros
//   above the pivots too, and every pivot turned into a 1 in a LAST step — the
//   only step that may bring fractions in).
// - pivot-rule: see `_choose-pivot`.
//
// Returns a dictionary:
//   steps:  array of (ops: array of operations, matrix: matrix after them)
//   matrix: the final matrix
//   pivots: array of (row, col) pairs
// Operations:
//   (kind: "swap",  a: i, b: j)                 Fᵢ ↔ Fⱼ
//   (kind: "scale", row: i, k: frac)            Fᵢ → k·Fᵢ
//   (kind: "comb",  row: i, a: frac, src: r, b: frac)   Fᵢ → a·Fᵢ + b·Fᵣ
//   (kind: "prop",  row: i, src: r, k: frac)    Fᵢ = k·Fᵣ (row i becomes zero)
// Row indices are 0-based. Each step's operations are applied in order, and
// none of them reads a row modified earlier in the same step.
#let _eliminate(
  M0, ncoef,
  style: "integer", simplify: true, proportional: true,
  method: "gauss", pivot-rule: "first",
) = {
  assert(style in ("integer", "fraction"),
    message: "gauss-steps: `style` must be \"integer\" or \"fraction\", got " + repr(style))
  assert(method in ("gauss", "gauss-jordan"),
    message: "gauss-steps: `method` must be \"gauss\" or \"gauss-jordan\", got " + repr(method))
  assert(pivot-rule in ("first", "unit", "none"),
    message: "gauss-steps: `pivot` must be \"first\", \"unit\" or \"none\", got " + repr(pivot-rule))
  let M = M0
  let steps = ()
  let integer = style == "integer"

  // Mid-way simplification of the rows just touched, only when their numbers
  // have grown past one digit.
  let tidy(M, rows) = {
    let sops = ()
    if simplify and integer {
      for i in rows {
        let k = _simplifier(M.at(i))
        if k != none and M.at(i).any(f => calc.abs(f.at(0)) > 9) {
          M.at(i) = _row-scale(k, M.at(i))
          sops.push((kind: "scale", row: i, k: k))
        }
      }
    }
    (M, sops)
  }

  // Integer style: clear denominators and common factors before starting.
  if integer {
    let ops = ()
    for i in range(M.len()) {
      let L = M.at(i).fold(1, (acc, f) => _lcm(acc, f.at(1)))
      if L > 1 {
        M.at(i) = _row-scale((L, 1), M.at(i))
        ops.push((kind: "scale", row: i, k: (L, 1)))
      } else if simplify {
        let k = _simplifier(M.at(i))
        if k != none {
          M.at(i) = _row-scale(k, M.at(i))
          ops.push((kind: "scale", row: i, k: k))
        }
      }
    }
    if ops.len() > 0 { steps.push((ops: ops, matrix: M)) }
  }

  // Forward phase: zeros below the pivots.
  let r = 0
  let pivots = ()
  let pivot-width = if method == "gauss-jordan" { M.at(0).len() } else { ncoef }
  for c in range(pivot-width) {
    if r >= M.len() { break }
    let p = _choose-pivot(M, r, c, rule: pivot-rule)
    if p == none { continue }
    if p != r {
      let tmp = M.at(r)
      M.at(r) = M.at(p)
      M.at(p) = tmp
      steps.push((ops: ((kind: "swap", a: r, b: p),), matrix: M))
    }
    let piv = M.at(r).at(c)
    let ops = ()
    let touched = ()
    for i in range(r + 1, M.len()) {
      let a = M.at(i).at(c)
      if _fzero(a) { continue }
      if proportional {
        let k = _fdiv(a, piv)
        if M.at(i) == _row-scale(k, M.at(r)) {
          M.at(i) = M.at(i).map(_ => (0, 1))
          ops.push((kind: "prop", row: i, src: r, k: k))
          continue
        }
      }
      let (A, B) = _clear-coefs(piv, a, style)
      M.at(i) = _row-comb(A, M.at(i), B, M.at(r))
      ops.push((kind: "comb", row: i, a: A, src: r, b: B))
      touched.push(i)
    }
    if ops.len() > 0 { steps.push((ops: ops, matrix: M)) }
    let (M2, sops) = tidy(M, touched)
    M = M2
    if sops.len() > 0 { steps.push((ops: sops, matrix: M)) }
    pivots.push((r, c))
    r += 1
  }

  if method == "gauss" {
    // Final tidy-up: divide every row by the common factor of its entries.
    if simplify and integer {
      let sops = ()
      for i in range(M.len()) {
        let k = _simplifier(M.at(i))
        if k != none {
          M.at(i) = _row-scale(k, M.at(i))
          sops.push((kind: "scale", row: i, k: k))
        }
      }
      if sops.len() > 0 { steps.push((ops: sops, matrix: M)) }
    }
  } else {
    // Backward phase: zeros above the pivots, from the last pivot up, still
    // with integer combinations.
    for (pr, pc) in pivots.rev() {
      let piv = M.at(pr).at(pc)
      let ops = ()
      let touched = ()
      for i in range(pr) {
        let a = M.at(i).at(pc)
        if _fzero(a) { continue }
        let (A, B) = _clear-coefs(piv, a, style)
        M.at(i) = _row-comb(A, M.at(i), B, M.at(pr))
        ops.push((kind: "comb", row: i, a: A, src: pr, b: B))
        touched.push(i)
      }
      if ops.len() > 0 { steps.push((ops: ops, matrix: M)) }
      // No mid-way simplification here: the last step divides each row by its
      // pivot anyway (F₁ → 1/145 F₁ rather than F₁ → 1/5 F₁, then 1/29 F₁).
    }
    // Last step: every pivot becomes a 1. Fractions, if any, appear only here.
    let ops = ()
    for (pr, pc) in pivots {
      let piv = M.at(pr).at(pc)
      if piv != (1, 1) {
        let k = _fdiv((1, 1), piv)
        M.at(pr) = _row-scale(k, M.at(pr))
        ops.push((kind: "scale", row: pr, k: k))
      }
    }
    if ops.len() > 0 { steps.push((ops: ops, matrix: M)) }
  }
  (steps: steps, matrix: M, pivots: pivots)
}

// Rank of the coefficients, and rank of the whole matrix for a single right-hand
// side or a fully reduced matrix. Gauss can leave a contradictory row without a pivot.
#let _ranks(E, ncoef) = {
  let rA = E.pivots.filter(p => p.at(1) < ncoef).len()
  let rAug = E.pivots.len()
  if E.matrix.slice(rAug).any(R => not _row-zero(R.slice(ncoef))) { rAug += 1 }
  (rA, rAug)
}

// Solve an echelon augmented system (one right-hand column).
// Returns (kind: "unique" | "infinite" | "none", values, params) where `values`
// has one affine form per unknown: an array (c₀, c₁, …, cₖ) meaning
// c₀ + c₁·λ₁ + … + cₖ·λₖ, and `params` lists the free columns (in order).
#let _solve(E, ncoef) = {
  let (rA, rAug) = _ranks(E, ncoef)
  if rA < rAug { return (kind: "none", values: none, params: ()) }
  let M = E.matrix
  let pivot-cols = E.pivots.map(p => p.at(1))
  let free = range(ncoef).filter(j => j not in pivot-cols)
  let k = free.len()
  let zero-form = range(k + 1).map(_ => (0, 1))
  let vals = range(ncoef).map(_ => none)
  for (idx, j) in free.enumerate() {
    let f = zero-form
    f.at(idx + 1) = (1, 1)
    vals.at(j) = f
  }
  for (r, c) in E.pivots.rev() {
    let form = zero-form
    form.at(0) = M.at(r).at(ncoef)
    for j in range(c + 1, ncoef) {
      let m = M.at(r).at(j)
      if _fzero(m) { continue }
      form = form.zip(vals.at(j)).map(((u, v)) => _fsub(u, _fmul(m, v)))
    }
    vals.at(c) = form.map(u => _fdiv(u, M.at(r).at(c)))
  }
  (kind: if k == 0 { "unique" } else { "infinite" }, values: vals, params: free)
}

// ---- rendering -----------------------------------------------------------------

#let _i18n = (
  en: (
    row: "R", rank: "rank", unknowns: "number of unknowns",
    unique: "consistent system with a unique solution",
    infinite: "consistent system with infinitely many solutions",
    nosol: "inconsistent system (no solution)",
    unique-short: "", infinite-short: "", nosol-short: "",
    equivalent: "Equivalent system:", solution: "Solution:",
    noinv: "the matrix is not invertible",
  ),
  es: (
    row: "F", rank: "rg", unknowns: "n.º de incógnitas",
    unique: "sistema compatible determinado",
    infinite: "sistema compatible indeterminado",
    nosol: "sistema incompatible",
    unique-short: " (SCD)", infinite-short: " (SCI)", nosol-short: " (SI)",
    equivalent: "Sistema equivalente:", solution: "Solución:",
    noinv: "la matriz no tiene inversa",
  ),
)

#let _params = ("lambda", "mu", "alpha", "beta", "gamma", "delta")

// Default names of the unknowns, as math strings.
#let _default-vars(n) = {
  if n <= 3 { ("x", "y", "z").slice(0, n) } else if n == 4 { ("x", "y", "z", "t") } else {
    range(n).map(i => "x_" + str(i + 1))
  }
}

#let _rowname(name, i) = name + "_" + str(i + 1)

// Coefficient in front of a row name: 1 → "", k → "k ", fraction → "frac(…) ".
#let _coef-str(f) = if _fone(f) { "" } else if f.at(1) == 1 { str(f.at(0)) + " " } else {
  "inline(frac(" + str(f.at(0)) + ", " + str(f.at(1)) + ")) "
}

// One row operation as a math string.
#let _op-str(op, name) = {
  if op.kind == "swap" {
    _rowname(name, op.a) + " <-> " + _rowname(name, op.b)
  } else if op.kind == "scale" {
    // Fᵢ → k·Fᵢ, the coefficient written first (−Fᵢ, 6Fᵢ, ½Fᵢ, −⅓Fᵢ), with a
    // text-size fraction so the arrow label does not grow.
    let R = _rowname(name, op.row)
    let k = op.k
    let mag = (calc.abs(k.at(0)), k.at(1))
    let coef = if _fone(mag) { "" } else if mag.at(1) == 1 { str(mag.at(0)) + " " } else {
      "inline(frac(" + str(mag.at(0)) + ", " + str(mag.at(1)) + ")) "
    }
    R + " -> " + (if k.at(0) < 0 { "-" } else { "" }) + coef + R
  } else if op.kind == "prop" {
    let k = op.k
    let sign = if k.at(0) < 0 { "-" } else { "" }
    _rowname(name, op.row) + " = " + sign + _coef-str((calc.abs(k.at(0)), k.at(1))) + _rowname(name, op.src)
  } else {
    let R = _rowname(name, op.row)
    let S = _rowname(name, op.src)
    let a = op.a
    let b = op.b
    let lhs-a = (if a.at(0) < 0 { "-" } else { "" }) + _coef-str((calc.abs(a.at(0)), a.at(1))) + R
    let sign = if b.at(0) < 0 { " - " } else { " + " }
    R + " -> " + lhs-a + sign + _coef-str((calc.abs(b.at(0)), b.at(1))) + S
  }
}

// A matrix of fractions as display-math content, with the augment bar.
#let _mat(M, ncoef, color) = {
  let ncols = M.at(0).len()
  let rows = M.map(R => R.map(_fnum))
  let aug = if ncoef < ncols { (augment: (vline: ncoef, stroke: 0.6pt + color)) } else { (:) }
  math.mat(delim: "(", ..aug, ..rows)
}

/// An arrow (or `~`) carrying any number of row operations, for chains of
/// matrices written by hand — like `xarrow(top, opposite: bottom)`, but with as
/// many operations as needed. The arrow stretches to fit them. Use it inside
/// math, between two matrices:
///
/// ```typ
/// $ mat(...) #row-ops($F_2 -> F_2 - F_1$, $F_3 -> F_3 - 2F_1$, $F_4 -> F_4 - F_1$) mat(...) $
/// ```
///
/// - ops (content): the operations, in order (math content or text).
/// - above (auto, int): how many go above the arrow; the rest go below. `auto`
///   puts the first half above (rounding up), so two operations sit one over and
///   one under, as with `xarrow(…, opposite: …)`.
/// - symbol (str): `"arrow"` (default) or `"tilde"` (`~`).
/// - color (none, color): color of the operations (default: inherited).
/// - size (ratio): size of the operations relative to the surrounding text
///   (default `75%`). They keep the normal spacing around `→` and `−`.
/// - gap (length): vertical space between stacked operations (default `0.3em`).
#let row-ops(..ops, above: auto, symbol: "arrow", color: none, size: 75%, gap: 0.3em) = {
  assert(ops.named().len() == 0, message: "row-ops: unknown named argument " + repr(ops.named().keys()))
  let lines = ops.pos()
  assert(above == auto or (type(above) == int and above >= 0 and above <= lines.len()),
    message: "row-ops: `above` must be auto or an integer between 0 and the number of operations.")
  assert(type(size) == ratio and size > 0%, message: "row-ops: `size` must be a positive ratio, e.g. 75%.")
  assert(symbol in ("arrow", "tilde"), message: "row-ops: `symbol` must be \"arrow\" or \"tilde\", got " + repr(symbol))
  let ntop = if above == auto { calc.ceil(lines.len() / 2) } else { above }
  // Each operation in display style (normal spacing around → and −), scaled
  // down with the text size, so every line keeps the same size however many
  // there are.
  let styled = lines.map(l => {
    let l = if color == none { l } else { text(fill: color, l) }
    text(size: size * 1em, math.display(l))
  })
  let column(ls) = if ls.len() == 0 { none } else {
    math.display(math.vec(delim: none, gap: gap, ..ls))
  }
  let top = column(styled.slice(0, ntop))
  let bottom = column(styled.slice(ntop))
  let base = if symbol == "arrow" {
    math.stretch(sym.arrow.r, size: 100% + 0.9em)
  } else {
    math.limits(math.class("relation", sym.tilde.op))
  }
  math.attach(base, t: top, b: bottom)
}

// The connector between two matrices drawn by `gauss`.
#let _connector(ops, name, color, connector) = row-ops(
  ..ops.map(op => eval(_op-str(op, name), mode: "math")),
  symbol: connector, color: color,
)

// The echelon "staircase" of a matrix as a pavemat path: from the top-left
// corner, `S` steps down one row and `D` one column right, running under each
// pivot. Works with any matrix in echelon form produced by `_eliminate`.
#let _pave(E, nrows) = {
  let s = ""
  let x = 0
  let pivot-of = (:)
  for (r, c) in E.pivots { pivot-of.insert(str(r), c) }
  for i in range(nrows) {
    let c = pivot-of.at(str(i), default: none)
    if c != none {
      s += "D" * (c - x) + "S" + "D"
      x = c + 1
    } else {
      s += "S"
    }
  }
  s
}

// An affine form (c₀ + c₁λ + …) as a math string.
#let _form-str(form, names) = {
  let s = ""
  let first = true
  for (i, c) in form.enumerate() {
    if _fzero(c) { continue }
    let mag = (calc.abs(c.at(0)), c.at(1))
    let body = if i == 0 { _fabs-str(mag) } else {
      (if _fone(mag) { "" } else { _fabs-str(mag) + " " }) + names.at(i - 1)
    }
    if first {
      s = (if c.at(0) < 0 { "-" } else { "" }) + body
      first = false
    } else {
      s += (if c.at(0) < 0 { " - " } else { " + " }) + body
    }
  }
  if first { "0" } else { s }
}

// A system of equations (matrix of fractions, last column = right-hand side) as
// display-math content with the unknowns aligned in columns.
#let _system(M, vars, brace: true) = {
  let n = vars.len()
  let lines = ()
  for R in M {
    let cells = ()
    let first = true
    for j in range(n) {
      let c = R.at(j)
      if j > 0 {
        cells.push(if _fzero(c) or first { [] } else if c.at(0) < 0 { $-$ } else { $+$ })
      }
      if _fzero(c) { cells.push([]); continue }
      let mag = (calc.abs(c.at(0)), c.at(1))
      let term = (if _fone(mag) { "" } else { _fabs-str(mag) + " " }) + vars.at(j)
      cells.push(eval((if first and c.at(0) < 0 { "-" } else { "" }) + term, mode: "math"))
      first = false
    }
    if first { cells.at(-1) = $0$ }
    cells.push($=$)
    cells.push(_fnum(R.at(n)))
    lines.push(cells)
  }
  let delim = if brace { ("{", none) } else { none }
  math.equation(block: false, math.display(
    math.mat(delim: delim, align: right, column-gap: 0.25em, ..lines)))
}

/// Write an augmented matrix as a system of linear equations, with the
/// unknowns aligned in columns.
///
/// - rows (array): the augmented matrix, one array per equation; the last entry
///   of each row is the right-hand side. Integers, or string fractions like `"1/2"`.
/// - variables (auto, array): names of the unknowns as math strings
///   (default `x, y, z`; `x, y, z, t` for four; `x_1, …` for more).
/// - brace (bool): draw the left brace (default `true`).
#let linear-system(rows, variables: auto, brace: true) = {
  assert(type(rows) == array and rows.len() >= 1 and rows.all(r => type(r) == array),
    message: "linear-system: `rows` must be an array of rows (arrays).")
  let n = rows.at(0).len() - 1
  assert(n >= 1 and rows.all(r => r.len() == n + 1),
    message: "linear-system: every row must have the same length (coefficients + right-hand side).")
  let vars = if variables == auto { _default-vars(n) } else { variables }
  assert(vars.len() == n, message: "linear-system: expected " + str(n) + " variable names.")
  _system(rows.map(r => r.map(_tofrac)), vars, brace: brace)
}

/// Gaussian elimination, step by step.
///
/// Row-reduces `rows` to echelon form and draws the chain of matrices joined by
/// arrows (or `~`), with the row operations written on each one: the first half
/// above and the rest below, so two operations sit one over and one under the
/// arrow. For an augmented matrix
/// it then discusses the system (Rouché–Frobenius) and gives its solution; for a
/// plain matrix it gives the rank.
///
/// - rows (array): the matrix, one array per row. Integers, ordinary floats that
///   round-trip to simple fractions, or string fractions like `"-3/4"`.
/// - augmented (bool, int): `true`: the last column is the right-hand side of a
///   linear system; an integer `k`: the last `k` columns are (several
///   right-hand sides, e.g. `(A | I)`) (default `false`).
/// - method (str): `"gauss"` (default: row-echelon form) or `"gauss-jordan"`
///   (reduced form: zeros above the pivots too, and every pivot made 1 in the
///   last step).
/// - pivot (str): when to swap rows to get a nicer pivot. `"first"` (default):
///   only for position (1,1), bringing up a row that starts with 1 if there is
///   one, otherwise going on as it is. `"unit"`: for every pivot, a ±1 if there
///   is one. `"none"`: only when the pivot position is 0 (always required).
/// - style (str): `"integer"` (default: teacher style, F₂ → 3F₂ − 2F₁; fractions
///   only in the very last step, if at all) or `"fraction"` (F₂ → F₂ − ⅔F₁).
/// - simplify (bool): in integer style, divide rows by the common factor of their
///   entries, e.g. F₃ → ½F₃: input rows at the start, rows whose numbers grew
///   past one digit during the elimination, and every row at the end, with the
///   sign that leaves the first entry positive (default `true`).
/// - lang (str): `"en"` (default) or `"es"`.
/// - variables (auto, array): names of the unknowns as math strings.
/// - row-name (auto, str): letter for the rows in the operations (default `R`
///   in English, `F` in Spanish).
/// - proportional (bool): annotate a row that is a multiple of the pivot row as
///   `F₃ = 2F₂` and turn it into a zero row, instead of `F₃ → F₃ − 2F₂`
///   (default `true`).
/// - connector (str): `"arrow"` (default: a long arrow that stretches to fit the
///   operations, see `row-ops`) or `"tilde"` (`~`).
/// - per-line (auto, int): matrices per line before the chain wraps. `auto`
///   (default) fits as many as the available width allows.
/// - color (color): accent color for the operations and the augment bar.
/// - show-result (bool): append the discussion / solution or the rank
///   (default `true`).
/// - show-system (bool): for a system, also write the equivalent echelon system
///   (default `true`).
/// - final (none, function): how to draw the last matrix. A function receiving
///   `(matrix, path)` — the matrix as math content and its echelon staircase as
///   a pavemat-style path (`"SDSDSD"`) — returns what to draw instead. For
///   example, with the `pavemat` package:
///   `final: (m, path) => pavemat(m, pave: path, stroke: red + 1pt)`.
#let gauss(
  rows,
  augmented: false,
  method: "gauss",
  pivot: "first",
  style: "integer",
  simplify: true,
  proportional: true,
  lang: "en",
  variables: auto,
  row-name: auto,
  connector: "arrow",
  per-line: auto,
  color: _blue,
  show-result: true,
  show-system: true,
  final: none,
) = {
  assert(type(rows) == array and rows.len() >= 1 and rows.all(r => type(r) == array),
    message: "gauss: `rows` must be an array of rows (arrays).")
  let ncols = rows.at(0).len()
  assert(rows.all(r => r.len() == ncols), message: "gauss: every row must have the same length.")
  assert(type(augmented) == bool or (type(augmented) == int and augmented >= 1 and augmented < ncols),
    message: "gauss: `augmented` must be true, false, or the number of right-hand-side columns.")
  assert(augmented == false or ncols >= 2, message: "gauss: an augmented matrix needs at least two columns.")
  assert(per-line == auto or (type(per-line) == int and per-line >= 1),
    message: "gauss: `per-line` must be auto or a positive integer.")
  assert(connector in ("arrow", "tilde"), message: "gauss: `connector` must be \"arrow\" or \"tilde\", got " + repr(connector))
  assert(final == none or type(final) == function, message: "gauss: `final` must be none or a function (matrix, path) => content.")
  let S = _i18n.at(lang, default: _i18n.en)
  let name = if row-name == auto { S.row } else { row-name }
  let nrhs = if augmented == true { 1 } else if augmented == false { 0 } else { augmented }
  let ncoef = ncols - nrhs

  let M = rows.map(r => r.map(_tofrac))
  let E = _eliminate(M, ncoef, style: style, simplify: simplify, proportional: proportional,
    method: method, pivot-rule: pivot)

  // chain of matrices -----------------------------------------------------------
  // mats.at(i) and mats.at(i + 1) are joined by conns.at(i). Each line is one
  // display equation, so every arrow sits on the math axis of its matrices. The
  // first line holds `per-line` matrices; each later line starts with the arrow
  // that leads into it.
  let mats = (_mat(M, ncoef, color),) + E.steps.map(st => _mat(st.matrix, ncoef, color))
  if final != none {
    let m = mats.at(-1)
    mats.at(-1) = [#final(math.equation(block: true, m), _pave(E, M.len()))]
  }
  let conns = E.steps.map(st => _connector(st.ops, name, color, connector))
  let draw-line(ln) = block(above: 0.9em, below: 0.9em, width: 100%,
    math.equation(block: true, numbering: none, ln.join(h(0.2em))))
  if per-line != auto {
    for start in range(0, mats.len(), step: per-line) {
      let ln = if start > 0 { (conns.at(start - 1),) } else { () }
      let stop = calc.min(start + per-line, mats.len())
      for i in range(start, stop) {
        ln.push(mats.at(i))
        if i + 1 < stop { ln.push(conns.at(i)) }
      }
      draw-line(ln)
    }
  } else {
    // Greedy: keep adding "arrow + matrix" while the line still fits.
    layout(size => {
      let w(x) = measure(math.equation(block: true, numbering: none, x)).width
      let slack = 0.97
      let ln = (mats.at(0),)
      let width = w(mats.at(0))
      for i in range(1, mats.len()) {
        let piece = w(conns.at(i - 1) + h(0.2em) + mats.at(i)) + 0.6em.to-absolute()
        if width + piece > size.width * slack {
          draw-line(ln)
          ln = (conns.at(i - 1), mats.at(i))
          width = piece
        } else {
          ln += (conns.at(i - 1), mats.at(i))
          width += piece
        }
      }
      draw-line(ln)
    })
  }

  if not show-result { return }

  let (rA, rAug) = _ranks(E, ncoef)
  if nrhs != 1 {
    align(center, block(above: 0.6em, $#eval("\"" + S.rank + "\"(A)", mode: "math") = #rA$))
    return
  }

  // discussion --------------------------------------------------------------------
  let rkA = eval("\"" + S.rank + "\"(A)", mode: "math")
  let rkAs = eval("\"" + S.rank + "\"(A^*)", mode: "math")
  let sol = _solve(E, ncoef)
  let verdict = if sol.kind == "unique" { S.unique + S.unique-short } else if sol.kind == "infinite" {
    S.infinite + S.infinite-short
  } else { S.nosol + S.nosol-short }
  let disc = if sol.kind == "none" {
    [$#rkA = #rA != #rkAs = #rAug ==>$ #verdict]
  } else if sol.kind == "unique" {
    [$#rkA = #rkAs = #rA =$ #S.unknowns $==>$ #verdict]
  } else {
    [$#rkA = #rkAs = #rA < #ncoef =$ #S.unknowns $==>$ #verdict]
  }
  align(center, block(above: 0.8em, disc))

  if sol.kind == "none" { return }

  let vars = if variables == auto { _default-vars(ncoef) } else { variables }
  assert(vars.len() == ncoef, message: "gauss: expected " + str(ncoef) + " variable names.")
  if show-system {
    let nonzero = E.matrix.filter(R => not _row-zero(R))
    let system = if nonzero.len() == 0 { $0 = 0$ } else { _system(nonzero, vars) }
    align(center, block(above: 0.8em, grid(columns: 2, column-gutter: 0.6em, align: horizon,
      S.equivalent, system)))
  }
  let pnames = range(sol.params.len()).map(i => _params.at(i, default: "lambda_" + str(i + 1)))
  let lhs = "(" + vars.join(", ") + ")"
  let rhs = "(" + sol.values.map(f => _form-str(f, pnames)).join(", ") + ")"
  let tail = if pnames.len() > 0 { ", quad " + pnames.join(", ") + " in RR" } else { "" }
  align(center, block(above: 0.8em,
    [#S.solution #eval(lhs + " = " + rhs + tail, mode: "math")]))
}

/// The inverse of a square matrix by Gauss–Jordan on `(A | I)`, step by step.
///
/// Draws the chain from `(A | I)` to `(I | A⁻¹)` and then `A⁻¹ = …`, or says
/// that the matrix has no inverse (its rank is less than its order). The steps
/// follow the same rules as `gauss`: integer combinations, and the fractions
/// only in the last step, when every pivot is made 1.
///
/// - rows (array): the square matrix, one array per row.
/// - name (str): the matrix's name in the result line (default `"A"`).
/// - pivot, style, simplify, proportional, lang, row-name, connector, per-line,
///   color, final: as in `gauss`.
/// - show-result (bool): append `A⁻¹ = …` (default `true`).
#let inverse(
  rows,
  name: "A",
  pivot: "first",
  style: "integer",
  simplify: true,
  proportional: true,
  lang: "en",
  row-name: auto,
  connector: "arrow",
  per-line: auto,
  color: _blue,
  show-result: true,
  final: none,
) = {
  assert(type(rows) == array and rows.len() >= 1 and rows.all(r => type(r) == array),
    message: "inverse: `rows` must be an array of rows (arrays).")
  let n = rows.len()
  assert(rows.all(r => r.len() == n), message: "inverse: the matrix must be square.")
  let aug = rows.enumerate().map(((i, r)) => r + range(n).map(j => if i == j { 1 } else { 0 }))
  gauss(aug, augmented: n, method: "gauss-jordan", pivot: pivot, style: style, simplify: simplify,
    proportional: proportional, lang: lang, row-name: row-name, connector: connector,
    per-line: per-line, color: color, show-result: false, final: final)
  if not show-result { return }
  let S = _i18n.at(lang, default: _i18n.en)
  let E = _eliminate(aug.map(r => r.map(_tofrac)), n, style: style, simplify: simplify,
    proportional: proportional, method: "gauss-jordan", pivot-rule: pivot)
  let rA = _ranks(E, n).at(0)
  let A = eval(name, mode: "math")
  if rA < n {
    let rk = eval("\"" + S.rank + "\"(" + name + ")", mode: "math")
    align(center, block(above: 0.8em, [$#rk = #rA < #n ==>$ #S.noinv]))
  } else {
    let inv = math.mat(delim: "(", ..E.matrix.map(R => R.slice(n).map(_fnum)))
    align(center, block(above: 0.8em, math.equation(block: true, numbering: none, $#A^(-1) = #inv$)))
  }
}
