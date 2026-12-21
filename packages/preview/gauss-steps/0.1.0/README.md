# gauss-steps

Typeset **Gaussian elimination step by step** in [Typst](https://typst.app) — the
chain of matrices joined by arrows, with every row operation written on its
arrow, followed by the rank, the Rouché–Frobenius discussion and the solution.
Also **Gauss–Jordan**, the **inverse by `(A | I)`**, and `row-ops`: an arrow that
carries **any number of row operations** (above and below), for chains you write
by hand.

It **computes**: you pass the matrix, and it chooses the pivots, does the exact
arithmetic and annotates each operation. And it does it **the way it is done on
the blackboard**: integer combinations such as `F₂ → 3F₂ − 2F₁` instead of
`F₂ → F₂ − ⅔F₁`, a row with a `±1` pivot is swapped up when there is one, and rows
are simplified (`F₃ → F₃/2`) so the numbers stay small. No dependencies.

<p align="center">
  <img src="https://raw.githubusercontent.com/13Stokes31/gauss-steps/v0.1.0/gallery/g1.png" width="90%" alt="A 3×3 system solved step by step">
</p>
<p align="center">
  <img src="https://raw.githubusercontent.com/13Stokes31/gauss-steps/v0.1.0/gallery/g2.png" width="45%" alt="Infinitely many solutions (Spanish)">
  <img src="https://raw.githubusercontent.com/13Stokes31/gauss-steps/v0.1.0/gallery/g3.png" width="45%" alt="Inconsistent system (Spanish)">
</p>
<p align="center">
  <img src="https://raw.githubusercontent.com/13Stokes31/gauss-steps/v0.1.0/gallery/g4.png" width="60%" alt="Inverse by Gauss–Jordan">
</p>
<p align="center">
  <img src="https://raw.githubusercontent.com/13Stokes31/gauss-steps/v0.1.0/gallery/g6.png" width="60%" alt="row-ops: three operations on one arrow">
</p>

## Usage

```typ
#import "@preview/gauss-steps:0.1.0": gauss, inverse, linear-system, row-ops

//  x + 2y −  z =  2
// 2x −  y +  z =  3
// 3x +  y + 2z = 11
#let S = ((1, 2, -1, 2), (2, -1, 1, 3), (3, 1, 2, 11))

#linear-system(S)                      // the statement, as aligned equations
#gauss(S, augmented: true)             // the elimination, discussion and solution
#gauss(S, augmented: true, lang: "es") // F rows, "sistema compatible determinado (SCD)"
#gauss(S, augmented: true, method: "gauss-jordan")  // reduced form
#inverse(((5, 7), (-2, 3)))            // (A | I) ~ … ~ (I | A⁻¹), then A⁻¹ = …
```

To use a local copy instead, put `lib.typ` beside your document and import
`#import "lib.typ": gauss, inverse, linear-system, row-ops`.

**Rows** are arrays of numbers. For a linear system pass `augmented: true`: the last
entry of each row is the right-hand side.

### Numbers and fractions

Arithmetic is **exact rational arithmetic**, within Typst's integer limits.
Entries can be integers, ordinary floats that round-trip to a simple fraction
(`1/2`, `0.25`), or strings that give the rational value exactly (`"-3/4"`,
`"1/99991"`). The rules are the same as in
[`stair-division`](https://github.com/13Stokes31/stair-division): unsupported
floats stop with an error asking for a string instead of being rounded.

## `gauss(rows, ...)`

| Parameter     | Default      | Meaning |
|---------------|--------------|---------|
| `rows`        | *(required)* | The matrix, one array per row. |
| `augmented`   | `false`      | `true`: the last column is the right-hand side of a linear system. An integer `k`: the last `k` columns are right-hand sides (e.g. `(A \| I)`). |
| `method`      | `"gauss"`    | `"gauss"`: echelon form of the coefficient block. `"gauss-jordan"`: reduced echelon form of the entire matrix, including any right-hand-side columns. |
| `pivot`       | `"first"`    | When to swap rows for a nicer pivot. `"first"`: only for position (1,1), bringing up a row that starts with **1** if there is one, otherwise going on as it is. `"unit"`: for every pivot, a ±1 if there is one. `"none"`: only when the pivot position is 0. |
| `style`       | `"integer"`  | `"integer"`: teacher style, integer combinations (`F₂ → 3F₂ − 2F₁`); fractions only at the very end. `"fraction"`: textbook algorithm (`F₂ → F₂ − ⅔F₁`). |
| `simplify`    | `true`       | Integer style: divide a row by the common factor of its entries (see below). |
| `proportional`| `true`       | A row that is a multiple of the pivot row is annotated `F₃ = 2F₂` and becomes a zero row, instead of `F₃ → F₃ − 2F₂`. |
| `lang`        | `"en"`       | Language of the rendered words: `"en"` or `"es"`. |
| `variables`   | `auto`       | Names of the unknowns as math strings: `x, y, z` (`x, y, z, t` for four, `x_1, …` for more). |
| `row-name`    | `auto`       | Letter for the rows in the operations: `R` in English, `F` in Spanish. |
| `connector`   | `"arrow"`    | `"arrow"`: a long arrow that stretches to fit its operations (see `row-ops` below). `"tilde"`: `~`. |
| `per-line`    | `auto`       | Matrices per line before the chain wraps (each new line starts with its arrow). `auto` fits as many as the width allows. |
| `color`       | blue         | Accent color of the operations and the augment bar. |
| `show-result` | `true`       | Append the discussion and solution (system) or the rank (plain matrix). |
| `show-system` | `true`       | For a system, also write the equivalent echelon system. |
| `final`       | `none`       | A function `(matrix, path) => content` to draw the last matrix, e.g. with its echelon staircase (below). |

### What it writes

| Case | Result |
|---|---|
| Plain matrix | `rank(A) = r` |
| Unique solution | `rank(A) = rank(A*) = n = number of unknowns ⇒ consistent, unique solution`, the equivalent system and `(x, y, z) = (1, 2, 3)` |
| Infinitely many | `rank(A) = rank(A*) = r < n …`, the equivalent system and a parametric solution `(x, y, z) = (−1 + λ, 3 − 2λ, λ), λ ∈ ℝ` |
| No solution | `rank(A) = r ≠ rank(A*) = r + 1 ⇒ inconsistent` |

In Spanish: `rg(A)`, *sistema compatible determinado (SCD)*, *compatible
indeterminado (SCI)*, *incompatible (SI)*.

### How it chooses the steps

- **Proportional rows (`proportional: true`):** a row that is a multiple of the
  pivot row is written `F₃ = 2F₂` (or `F₃ = F₂`, `F₃ = −F₂`) and becomes a zero row.
- **Pivot (`pivot: "first"`):** at position (1,1), if the entry is not 1 and
  another row starts with 1, that row is swapped up (`F₁ ↔ F₃`); otherwise the
  elimination goes on as it is. Later pivots are kept as they are. A zero in the
  pivot position always forces a swap (preferring a row with 1, then −1, then
  the smallest entry). Deterministic: the same matrix always gives the same steps.
- **Elimination (integer style):** to clear an entry `a` with pivot `p`, with
  `g = gcd(p, a)`: `Fᵢ → (p/g)·Fᵢ − (a/g)·Fₚ`, with the coefficient of `Fᵢ`
  positive. With pivot `1` this is the familiar `Fᵢ → Fᵢ − a·Fₚ`. All the
  operations that clear one column are written together over a single `~`.
- **Simplification (integer style, `simplify: true`):**
  - fractions in the input are cleared first (`F₁ → 6F₁`) and rows whose entries
    share a factor are divided (`F₁ → F₁/2`);
  - during the elimination a row is divided only when its numbers have grown past
    one digit;
  - at the end every row is divided by the common factor of its entries, with the
    sign chosen so that its first entry is positive (`F₃ → −1/12 F₃`).
- **Gauss–Jordan:** after the zeros below, the zeros above with the same integer
  combinations (`F₁ → 29F₁ − 7F₂`), from the last pivot up; then, in one last
  step, every pivot is made 1 (`F₁ → 1/145 F₁`, `F₂ → 1/29 F₂`). That last step
  is the only one that brings fractions in.

### Drawing the staircase on the last matrix (`final`)

`final` receives the last matrix as math content and its echelon staircase as a
path in the convention of the [`pavemat`](https://typst.app/universe/package/pavemat)
package (`S` = one row down, `D` = one column right, running under the pivots,
e.g. `"SDSDSD"`). So, with `pavemat` imported in your document:

```typ
#import "@preview/gauss-steps:0.1.0": gauss
#import "@preview/pavemat:0.2.0": pavemat

#let S = ((1, 2, -1, 2), (2, -1, 1, 3), (3, 1, 2, 11))
#gauss(S, augmented: true, final: (m, path) => pavemat(m, pave: path, stroke: red + 1pt))
```

`gauss-steps` itself has no dependencies; any function works
(`final: (m, path) => box(stroke: red, m)`).

## `inverse(rows, ...)`

The inverse of a square matrix by Gauss–Jordan on `(A | I)`: the chain from
`(A | I)` to `(I | A⁻¹)`, then `A⁻¹ = …` — or, if the rank is less than the order,
`rank(A) = r < n ⟹ the matrix is not invertible`.

| Parameter | Default | Meaning |
|-----------|---------|---------|
| `rows`    | *(required)* | The square matrix. |
| `name`    | `"A"`   | Name of the matrix in the result line. |
| `pivot`, `style`, `simplify`, `proportional`, `lang`, `row-name`, `connector`, `per-line`, `color`, `final` | | As in `gauss`. |
| `show-result` | `true` | Append `A⁻¹ = …`. |

## `row-ops(..ops, ...)`

An arrow carrying **any number of row operations**, for chains of matrices written
by hand — like `xarrow(top, opposite: bottom)`, but not limited to two. The arrow
stretches to fit them; by default the first half goes above and the rest below.
Use it inside math:

```typ
#import "@preview/gauss-steps:0.1.0": row-ops

$ mat(1, 1; 1, -1; 2, 1; 1, 2)
  #row-ops($F_2 -> F_2 - F_1$, $F_3 -> F_3 - 2F_1$, $F_4 -> F_4 - F_1$)
  mat(1, 1; 0, -2; 0, -1; 0, 1) $
```

| Parameter | Default   | Meaning |
|-----------|-----------|---------|
| `..ops`   | —         | The operations, in order (math content). |
| `above`   | `auto`    | How many go above the arrow (the rest go below). `auto`: the first half, rounding up. |
| `symbol`  | `"arrow"` | `"arrow"` or `"tilde"`. |
| `color`   | `none`    | Color of the operations (default: inherited). |
| `size`    | `75%`     | Size of the operations; they keep the normal spacing around `→` and `−`. |
| `gap`     | `0.3em`   | Vertical space between stacked operations. |

`gauss` draws its arrows with this same function.

## `linear-system(rows, ...)`

Writes an augmented matrix as a system of equations with the unknowns aligned in
columns — handy for the statement of an exercise. Zero coefficients leave a gap.

| Parameter   | Default      | Meaning |
|-------------|--------------|---------|
| `rows`      | *(required)* | One array per equation; the last entry is the right-hand side. |
| `variables` | `auto`       | Names of the unknowns, as in `gauss`. |
| `brace`     | `true`       | Draw the left brace. |

## Compatibility

- Typst `>= 0.14.0` (tested with 0.14 and 0.15).
- No dependencies.

## Known limitations

- Determinants by elimination and systems with a parameter are planned.
- Numerators, denominators and intermediate arithmetic are limited by Typst's
  signed 64-bit integers. Integer style keeps numbers small for classroom-sized
  matrices, but large inputs can overflow.
- The equivalent system and solution are written for systems with one
  right-hand-side column.

## Verification

Run `python3 tests/run.py` from the repository root. It checks 300 random systems
(Gauss and Gauss–Jordan, every pivot rule) and 120 random inverses against
Python's `Fraction` (ranks, kind of system, unique solutions, inverses), replays
every annotated operation to confirm it reproduces the matrix drawn after it,
checks that integer style shows no fraction before the last step, that every row annotated as
proportional really is, and that every reported solution satisfies the original
system, compiles the rendering examples, and
verifies expected input errors. Only Python 3 and Typst are needed. See
[TESTING.md](https://github.com/13Stokes31/gauss-steps/blob/v0.1.0/TESTING.md) for the visual checklist.

## License

[MIT](LICENSE).
