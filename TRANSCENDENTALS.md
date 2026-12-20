# Using the vsmath transcendentals (0.3.0)

This is a task-oriented guide to the elementwise transcendental API added in
vsmath 0.3.0: `sin`, `cos`, `sincos`, `exp`, `ln`/`log2`/`log10`, `tanh`,
`atan` and `atan2`, plus the complete single-precision unary set `exp2`,
`expm1`, `log1p`, `tan`, `asin`, `acos`, `sinh`, `cosh`, `asinh`, `acosh`,
`atanh` and `cbrt`. It is written for a caller who just wants to compute on a
matrix of `Single`; the kernel internals are described in `KNOWN_ISSUES.md` and
the source.

The guide assumes vsmath 0.3.0 on `x86_64-linux` with FPC 3.2.2+. On other
targets the package still compiles, but the transcendental entry points run the
scalar (`itFPU`) path.

---

## 1. What is available

All entry points are in `MatrixASMDispatchSingle`. They operate on
`PSingle` matrices, in place, and pick the best kernel for the current CPU
level automatically.

| entry point | C equivalent | kind |
|---|---|---|
| `MatrixSin` | `sinf` | unary, in place |
| `MatrixCos` | `cosf` | unary, in place |
| `MatrixSinCos` | `sincosf` | two outputs, one pass |
| `MatrixExp` | `expf` | unary, in place |
| `MatrixLn` | `logf` | unary, in place |
| `MatrixLog` | `logf` | alias of `MatrixLn` |
| `MatrixLog2` | `log2f` | unary, in place |
| `MatrixLog10` | `log10f` | unary, in place |
| `MatrixTanh` | `tanhf` | unary, in place |
| `MatrixAtan` | `atanf` | unary, in place |
| `MatrixAtan2` | `atan2f` | binary, separate output |
| `MatrixExp2` | `exp2f` | unary, in place |
| `MatrixExpm1` | `expm1f` | unary, in place |
| `MatrixLog1p` | `log1pf` | unary, in place |
| `MatrixTan` | `tanf` | unary, in place |
| `MatrixAsin` | `asinf` | unary, in place |
| `MatrixAcos` | `acosf` | unary, in place |
| `MatrixSinh` | `sinhf` | unary, in place |
| `MatrixCosh` | `coshf` | unary, in place |
| `MatrixAsinh` | `asinhf` | unary, in place |
| `MatrixAcosh` | `acoshf` | unary, in place |
| `MatrixAtanh` | `atanhf` | unary, in place |
| `MatrixCbrt` | `cbrtf` | unary, in place |

> **`MatrixLog` is the natural logarithm**, matching C's `log`. It is not
> base 10. Use `MatrixLog10` for that, or `MatrixLog2` for base 2.

---

## 2. Quick start

### Build and link

From the repository root:

```bash
fpc @vsmath.cfg MyProgram.pas
```

`vsmath.cfg` adds `./src` to the unit and include paths and selects
`-Mobjfpc`. With the installed package, add the install `lib/fpc/<version>/vsmath`
directory to your unit path instead. The Lazarus package `vsmath.lpk` works the
same way.

### Initialisation

`MatrixASMDispatchSingle` initialises itself to `GetBestCPUInstrType` when the
unit loads, so simply using it is enough:

```pascal
uses
  MatrixASMDispatchSingle;

// Optional: pin the level explicitly, e.g. for reproducible tests.
InitMathFunctions(GetBestCPUInstrType, False);
```

`TCPUInstrType = (itFPU, itSSE, itAVX, itFMA)`. `InitMathFunctions` never
selects a level the running CPU cannot execute: a wish that is too high is
clamped down, and `itFPU` stays `itFPU`. `GetCurCPUInstrType` reports what is in
use.

### Minimal program

```pascal
program demo;

{$MODE OBJFPC}{$H+}

uses
  MatrixASMDispatchSingle;

const
  W = 8;
  H = 4;

var
  A: array[0..W * H - 1] of Single;
  i: Integer;
  LineWidth: NativeInt;
begin
  InitMathFunctions(GetBestCPUInstrType, False);

  for i := 0 to High(A) do
    A[i] := (i - 16) * 0.25;

  LineWidth := W * SizeOf(Single);   // bytes, not elements
  MatrixSin(@A[0], LineWidth, W, H);

  for i := 0 to High(A) do
    WriteLn(A[i]);
end.
```

A fuller, compilable tour is in
[`examples/transcendentals_demo.pas`](examples/transcendentals_demo.pas).

---

## 3. Data layout contract

These conventions match the rest of vsmath:

- Buffers are `PSingle`.
- `Width` and `Height` are **element counts**; `LineWidth` (and the two extra
  strides of `MatrixAtan2`) are **byte counts**.
- **Any width and height work.** The dispatcher computes the rows/columns the
  vector kernels do not cover with a scalar tail, so a width of 13 or 1 is fine;
  you never pass a parity or lane argument.
- **No alignment is required.** The dispatch layer installs the `UnAligned`
  kernels, which use unaligned loads and stores.
- The operations are **in place** (`Dest` is read and written), except
  `MatrixSinCos` and `MatrixAtan2`, which take separate destinations.
- A non-positive `Width` or `Height` is a no-op.

### Packed and padded matrices

A packed matrix `W x H` has `LineWidth = W * SizeOf(Single)`. A padded matrix
has a larger stride; only the first `Width` elements of each row are touched:

```pascal
const
  W = 13;
  Pad = 3;                              // elements of padding per row
var
  A: array[0..(W + Pad) * H - 1] of Single;
  LineWidth: NativeInt;
begin
  LineWidth := (W + Pad) * SizeOf(Single);
  MatrixExp(@A[0], LineWidth, W, H);    // padding is never read or written
end;
```

---

## 4. Function reference

### 4.1 Unary, in place

```pascal
procedure MatrixSin  (Dest: PSingle; LineWidth: NativeInt; Width, Height: NativeInt);
procedure MatrixCos  (Dest: PSingle; LineWidth: NativeInt; Width, Height: NativeInt);
procedure MatrixExp  (Dest: PSingle; LineWidth: NativeInt; Width, Height: NativeInt);
procedure MatrixLn   (Dest: PSingle; LineWidth: NativeInt; Width, Height: NativeInt);
procedure MatrixLog  (Dest: PSingle; LineWidth: NativeInt; Width, Height: NativeInt);
procedure MatrixLog2 (Dest: PSingle; LineWidth: NativeInt; Width, Height: NativeInt);
procedure MatrixLog10(Dest: PSingle; LineWidth: NativeInt; Width, Height: NativeInt);
procedure MatrixTanh (Dest: PSingle; LineWidth: NativeInt; Width, Height: NativeInt);
procedure MatrixAtan (Dest: PSingle; LineWidth: NativeInt; Width, Height: NativeInt);
procedure MatrixExp2 (Dest: PSingle; LineWidth: NativeInt; Width, Height: NativeInt);
procedure MatrixExpm1(Dest: PSingle; LineWidth: NativeInt; Width, Height: NativeInt);
procedure MatrixLog1p(Dest: PSingle; LineWidth: NativeInt; Width, Height: NativeInt);
procedure MatrixTan  (Dest: PSingle; LineWidth: NativeInt; Width, Height: NativeInt);
procedure MatrixAsin (Dest: PSingle; LineWidth: NativeInt; Width, Height: NativeInt);
procedure MatrixAcos (Dest: PSingle; LineWidth: NativeInt; Width, Height: NativeInt);
procedure MatrixSinh (Dest: PSingle; LineWidth: NativeInt; Width, Height: NativeInt);
procedure MatrixCosh (Dest: PSingle; LineWidth: NativeInt; Width, Height: NativeInt);
procedure MatrixAsinh(Dest: PSingle; LineWidth: NativeInt; Width, Height: NativeInt);
procedure MatrixAcosh(Dest: PSingle; LineWidth: NativeInt; Width, Height: NativeInt);
procedure MatrixAtanh(Dest: PSingle; LineWidth: NativeInt; Width, Height: NativeInt);
procedure MatrixCbrt (Dest: PSingle; LineWidth: NativeInt; Width, Height: NativeInt);
```

```pascal
// 5 x 3 packed matrix
LineWidth := 5 * SizeOf(Single);
MatrixExp(@M[0], LineWidth, 5, 3);
MatrixLn(@M[0], LineWidth, 5, 3);     // undoes the exp (within tolerance)
```

- `MatrixLn` is the natural logarithm; `MatrixLog` is an alias for callers used
  to C's `log`.
- `MatrixLog2` / `MatrixLog10` are `MatrixLn` followed by an in-place scale by
  `log2(e)` / `log10(e)`. They cost one extra memory pass, not a second
  polynomial.

### 4.1b Out-of-place variants (`Matrix*To`)

Every unary operation also has a `*To` twin with separate source and destination
line widths:

```pascal
procedure MatrixTanTo(Dest: PSingle; const DestLineWidth: NativeInt;
  Src: PSingle; const SrcLineWidth: NativeInt; Width, Height: NativeInt);
// likewise MatrixSinTo, MatrixCosTo, MatrixExpTo, MatrixLnTo, MatrixLogTo,
// MatrixLog2To, MatrixLog10To, MatrixTanhTo, MatrixAtanTo, MatrixExp2To,
// MatrixExpm1To, MatrixLog1pTo, MatrixAsinTo, MatrixAcosTo, MatrixSinhTo,
// MatrixCoshTo, MatrixAsinhTo, MatrixAcoshTo, MatrixAtanhTo, MatrixCbrtTo
```

- `NewDest` is written and `Src` is read. They may alias only when the starting
  pointers and line widths match (the fused row kernels load each block before
  storing it, so exact in-place use is safe).
- On the AVX/FMA/AVX-512 tiers the base operations (`sin`, `cos`, `exp`, `ln`,
  `log2`, `log10`, `tanh`, `atan`) and the fused operations (`tan`, `expm1`,
  `log1p`, `sinh`, `cosh`, `atanh`, `asinh`, `acosh`, `cbrt`) use out-of-place
  row kernels that read `Src` and write `Dest` directly, avoiding a separate
  copy pass; `exp2` and `log2`/`log10` fold the scale into the exp/log kernel.
  The remaining `asin`/`acos` paths copy `Src` to `Dest` and run in place.
  AVX-512 kernels process 16 singles per zmm; the dispatch wrapper handles the
  0..15 column tail.
- Padded columns in both buffers are never read or written.

### 4.2 Sin and cos together

```pascal
procedure MatrixSinCos(SinDest, CosDest: PSingle; LineWidth: NativeInt;
                       Width, Height: NativeInt);
```

**Both destinations must hold the argument on entry**; the kernel reads that
common value and overwrites each buffer with the corresponding result. The two
buffers have the same `LineWidth`.

```pascal
for i := 0 to High(A) do
begin
  S[i] := A[i];
  C[i] := A[i];          // same argument in both
end;
MatrixSinCos(@S[0], @C[0], LineWidth, W, H);
// S now holds sin(A), C holds cos(A)
```

Prefer this over separate `MatrixSin` + `MatrixCos` calls: it shares the range
reduction and the polynomial evaluation.

### 4.3 atan2

```pascal
procedure MatrixAtan2(Dest: PSingle; DestLineWidth: NativeInt;
                      Y: PSingle; YLineWidth: NativeInt;
                      X: PSingle; XLineWidth: NativeInt;
                      Width, Height: NativeInt);
// angle = atan2(Y[i], X[i])
```

- Three independent byte strides, so `Y`, `X` and `Dest` may be packed or
  padded differently.
- **`Dest` may alias `Y` or `X`** (the row kernel loads a full lane block before
  storing it), so `MatrixAtan2(@Y[0], lw, @Y[0], lw, @X[0], lw, W, H)` is valid.
- The angle is in `[-pi, pi]` and follows the C99/Pascal `ArcTan2` conventions,
  including signed zero: `atan2(+0, -0) = +pi`, `atan2(-0, -0) = -pi`,
  `atan2(+/-y, 0) = +/-pi/2`, `atan2(+Inf, finite) = +0`,
  `atan2(+Inf, +Inf) = pi/4`.

```pascal
// In-place: overwrite Y with the angle.
MatrixAtan2(@Y[0], LineWidth, @Y[0], LineWidth, @X[0], LineWidth, W, H);
```

---

## 5. Accuracy and special values

The kernels compute in `Single`; the numbers below are the measured error
against the `Double` precision `Math` reference (the same data the test suite
uses). Treat `1e-6` as the working tolerance.

| operation | accuracy | range / notes |
|---|---|---|
| `MatrixSin`, `MatrixCos` | absolute ~4e-8 | accurate for `|x| <= 8192`; beyond that the fast reduction loses precision (no Payne-Hanek) |
| `MatrixExp` | relative ~5e-8 | accurate on `[-87.3365, 88.376]`; above saturates to `+Inf`, below flushes to `0` |
| `MatrixLn` (`MatrixLog`) | absolute ~6e-8 | `x > 0`; denormal inputs are clamped to `FLT_MIN` |
| `MatrixLog2`, `MatrixLog10` | relative ~1e-6 | same domain as `MatrixLn` |
| `MatrixTanh` | absolute ~3e-8 | relative error near zero is limited by the `1 - 2/(e^2x+1)` form |
| `MatrixAtan` | absolute ~1e-7 | all finite values |
| `MatrixAtan2` | absolute ~2.4e-7 | all finite values |
| `MatrixExp2` | relative ~1e-6 | `ln2 * x` then `exp`; overflow/underflow as `exp` |
| `MatrixExpm1` | relative ~1e-6 (small `|x|` corrected) | all finite values |
| `MatrixLog1p` | relative ~1e-6 (small `|x|` corrected) | `x > -1`; `x = -1` is `-Inf`, `x < -1` NaN |
| `MatrixTan` | relative ~1e-5 | `sin/cos`; `+/-Inf` NaN, poles from the quotient |
| `MatrixAsin`, `MatrixAcos` | absolute ~1e-6 | valid on `[-1,1]`, outside NaN |
| `MatrixSinh`, `MatrixCosh` | relative ~1e-6 | `exp(+-x)` composition; overflow to `+/-Inf` |
| `MatrixAsinh` | relative ~1e-6 | `log(sqrt(1+x^2)+|x|)` with sign restore and small-`x` correction |
| `MatrixAcosh` | relative ~1e-6 | valid on `[1,+Inf]`, `x < 1` NaN |
| `MatrixAtanh` | relative ~1e-6 | valid on `(-1,1)`, `+/-1` `+/-Inf`, outside NaN |
| `MatrixCbrt` | relative ~1e-6 | `exp(ln(|x|)/3)` with sign restore |

Special values (NaN propagates through everything; `log2`/`log10` follow `ln`):

| input | `sin` | `cos` | `exp` | `ln` | `tanh` | `atan` |
|---|---|---|---|---|---|---|
| `NaN` | NaN | NaN | NaN | NaN | NaN | NaN |
| `+Inf` | NaN | NaN | `+Inf` | `+Inf` | `1` | `pi/2` |
| `-Inf` | NaN | NaN | `0` | NaN | `-1` | `-pi/2` |
| `+0` | `+0` | `1` | `1` | `-Inf` | `+0` | `+0` |
| `-0` | `-0` | `1` | `1` | `-Inf` | `-0` | `-0` |
| `x < 0` | sin(x) | cos(x) | exp(x) | NaN | tanh(x) | atan(x) |

So `MatrixLn(0)` is `-Inf` (C99/Pascal `Ln`), not NaN.

---

## 6. Performance notes

- **Call once per matrix, not per element.** Each call is a single indirect
  kernel call plus an `MXCSR` save/restore; the per-element cost dominates only
  for very small widths.
- **Use `MatrixSinCos`** when you need both sin and cos of the same values: it
  shares the range reduction and the polynomial work.
- **`MatrixLog2`/`MatrixLog10` are two passes** (`ln` then scale). If you need
  both, compute `ln` once and scale copies yourself.
- **Fused AVX/FMA kernels avoid scratch.** On the AVX and FMA tiers `tan`,
  `expm1`, `log1p`, `sinh`, `cosh`, `atanh`, `asinh`, `acosh` and `cbrt` are
  fused single-pass row kernels and allocate nothing; the `*To` variants skip
  the source-to-destination copy as well. `asinh` uses
  `log(ax + sqrt(1 + ax^2))` with a small-|x| series (no divisions), and `cbrt`
  uses a bit-hack seed with three Newton iterations on a single pass. The FMA
  tier evaluates the hot polynomials with memory-operand FMA constants. On the
  SSE tier the composed paths allocate scratch and free it before returning.
- **Levels:** `itAVX512` uses 16-lane AVX-512F/DQ/BW/VL row kernels (gated by
  `IsAVX512FullPresent`), `itFMA` the FMA3 kernels, `itAVX` the AVX2 ones,
  `itSSE` the 4-wide SSE2 ones, `itFPU` the scalar reference. `itFPU` is
  useful as a reference but is much slower.
- **Widths smaller than the lane width** (8 for AVX/FMA, 4 for SSE) run entirely
  in the scalar tail. That is correct, just not vectorised.
- No allocation, no locks and no alignment requirement; padded rows are
  supported and their padding is never touched.

---

## 7. Threading and floating-point state

- The kernels are **reentrant**: they read only their arguments and the CPU
  feature table, and keep all state in registers. Different threads may process
  different slices concurrently.
- **`InitMathFunctions` / `InitSSEOptFunctions` rewrite the global kernel
  pointers.** Call them once during startup, before worker threads start using
  the API. Do not switch levels while another thread is inside a vsmath call.
  (`GetCurCPUInstrType` is a plain read of that global.)
- Each call **saves, masks and restores `MXCSR` on the calling thread**, so a
  NaN, an Inf or an out-of-`int32`-range argument cannot raise `EInvalidOp` out
  of a caller that runs with the FP exceptions unmasked (FPC's default).
- Consequence: the FP status flags are not meaningful after a vsmath call (the
  saved control word is restored). Do not use the SSE status flags to detect
  overflow/invalid from these operations.

---

## 8. Using the kernels directly (advanced)

Most callers should use `MatrixASMDispatchSingle`. If you need a specific ISA
(for a benchmark, or you already know the target), the kernels are exported by
three units:

| unit | ISA | lane width |
|---|---|---|
| `ASMMatrixTranscendentalOperationsSinglex64` | SSE2 | 4 |
| `AVXMatrixTranscendentalOperationsSinglex64` | AVX2 | 8 |
| `FMAMatrixTranscendentalOperationsSinglex64` | AVX2 + FMA3 | 8 |

Each exposes `...MatrixSinUnAligned`, `...MatrixCosUnAligned`,
`...MatrixSinCosUnAligned`, `...MatrixExpUnAligned`, `...MatrixLogUnAligned`,
`...MatrixTanhUnAligned`, `...MatrixAtanUnAligned` and, for atan2, a contiguous
row kernel:

```pascal
procedure AVXVecAtan2(Dest, Y, X: PSingle; Count: NativeInt);
```

The direct kernels have a **stricter contract** than the dispatch layer:

- `Width` must be a positive **multiple of the lane width** (8 or 4). They carry
  no scalar tail; a partial lane is undefined.
- `Count` of the row kernels must be a positive multiple of the lane width.
- `Height` may be any positive value; `LineWidth` is in bytes.
- The `...Aligned` twins forward to the `...UnAligned` bodies, so they have the
  same behaviour.

```pascal
uses
  AVXMatrixTranscendentalOperationsSinglex64;

// Width must be a multiple of 8 here.
AVXMatrixSinUnAligned(@A[0], LineWidth, Width, Height);
```

If your width is not a lane multiple, use the dispatch entry point instead: it
splits the row into a kernel part and a scalar tail.

---

## 9. Testing your integration

- Compare against the `Double` precision `Math` functions, not against the
  previous level's output bit for bit: the FMA3 kernels round differently from
  the AVX2 and scalar ones.
- Suggested tolerances: `1e-6` absolute for `sin`, `cos`, `tanh`, `atan`,
  `atan2`; `1e-6` relative for `exp`, `ln`, `log2`, `log10`.
- Include the edge cases you care about: `0`, `-0`, `+/-Inf`, `NaN`, negative
  inputs for `ln`, and arguments near `tan(pi/8)` / `1` for `atan` (the
  reduction boundaries).
- `InitMathFunctions(itFPU, False)` gives you the scalar reference on the same
  API, which is convenient for A/B tests:
  ```pascal
  InitMathFunctions(itFPU, False);   // scalar reference
  // ... compare with the same input at GetBestCPUInstrType ...
  InitMathFunctions(GetBestCPUInstrType, False);
  ```

The package's own suite (`tests/TestVsMathTranscendental.pas`) is a good model:
it sweeps the domain, pins the special values, and checks the lane tail at every
dispatch level.

---

## 10. Known limits

These are deliberate and documented in detail in `KNOWN_ISSUES.md`:

- `sin`/`cos` use a fast Cody-Waite reduction: accurate for `|x| <= 8192`, no
  Payne-Hanek reduction for huge arguments.
- `exp` saturates to `+Inf` at `x >= ~88.376` and flushes to `0` below
  `~-87.3365` (the `2^n` scale cannot represent the full float range).
- `ln` clamps denormals to `FLT_MIN`; `x < 0` is NaN, `+/-0` is `-Inf`.
- `tanh` has ~`1e-7` absolute error, but its relative error near zero is limited.
- The vector kernels require lane-multiple widths; the dispatch layer hides that.

---

## 11. Complete example

[`examples/transcendentals_demo.pas`](examples/transcendentals_demo.pas) is a
small program that exercises every entry point on a 5x3 matrix.

Build it from the repository root:

```bash
fpc @vsmath.cfg -FE/tmp -FU/tmp examples/transcendentals_demo.pas
/tmp/transcendentals_demo
```

On an AVX2+FMA3 machine the first line is:

```text
level: itFMA (AVX2+FMA3 kernels)
```

and the output includes, among others:

```text
sin: -0.909297 -0.997495 -0.841471 -0.479426 0.000000 ...
exp: 0.000028 0.000123 0.000553 0.002479 0.011109 ...
ln(exp): -10.500000 -9.000000 -7.500000 -6.000000 -4.500000 ...
atan2(y,x): -2.034444 -2.356194 3.141593 2.356194 2.034444 ...
```

If you see `level: itFPU`, the build is running the scalar reference: the CPU
(or the `VSMATH_NOASM` target) has no usable SSE/AVX kernels, which is correct
but slower.


