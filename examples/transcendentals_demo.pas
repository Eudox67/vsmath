// ###########################################################
// #### vsmath - vector single math
// ####
// #### Copyright 2026 Eudox67. All rights reserved.
// #### Licensed under the Apache License, Version 2.0 - see LICENSE.
// ###########################################################
// Minimal, compilable tour of the vsmath 0.3.0 transcendental API.
// See TRANSCENDENTALS.md for the full guide.
//
// Build from the repository root:
//   fpc @vsmath.cfg -FE/tmp -FU/tmp examples/transcendentals_demo.pas
//   /tmp/transcendentals_demo
program transcendentals_demo;

{$MODE OBJFPC}{$H+}

uses
  SysUtils, MatrixASMDispatchSingle;

const
  W = 5;
  H = 3;
  N = W * H;

var
  A, S, C: array[0..N-1] of Single;
  Y, X, Ang: array[0..N-1] of Single;
  i, row, col: Integer;
  LineWidth: NativeInt;

function LevelName(const L: TCPUInstrType): string;
begin
  case L of
    itFPU: Result := 'itFPU (scalar)';
    itSSE: Result := 'itSSE (SSE2 kernels)';
    itAVX: Result := 'itAVX (AVX2 kernels)';
  else
    Result := 'itFMA (AVX2+FMA3 kernels)';
  end;
end;

procedure Show(const AName: string; P: PSingle);
var
  k: Integer;
begin
  Write(AName, ':');
  for k := 0 to N - 1 do
    Write(' ', P[k]:0:6);
  WriteLn;
end;

begin
  { Optional: the unit already initialises itself to the best available level.
    Calling this explicitly is useful when you want a fixed level for testing. }
  InitMathFunctions(GetBestCPUInstrType, False);
  WriteLn('level: ', LevelName(GetCurCPUInstrType));

  { LineWidth is a byte count; Width/Height are element counts. Any width works
    (the dispatcher scalar-tails the columns the vector kernels do not cover),
    and no alignment is required. }
  LineWidth := W * SizeOf(Single);

  { --- unary, in place ------------------------------------------------ }
  for i := 0 to N - 1 do
    A[i] := (i - 4) * 0.5;
  MatrixSin(@A[0], LineWidth, W, H);
  Show('sin', @A[0]);

  { --- sin and cos of the same argument in one pass ------------------- }
  for i := 0 to N - 1 do
  begin
    S[i] := (i - 4) * 0.5;
    C[i] := S[i];          { both buffers hold the argument on entry }
  end;
  MatrixSinCos(@S[0], @C[0], LineWidth, W, H);
  Show('sin (sincos)', @S[0]);
  Show('cos (sincos)', @C[0]);

  { --- exp, then ln to undo it --------------------------------------- }
  for i := 0 to N - 1 do
    A[i] := (i - 7) * 1.5;
  MatrixExp(@A[0], LineWidth, W, H);
  Show('exp', @A[0]);
  MatrixLn(@A[0], LineWidth, W, H);
  Show('ln(exp)', @A[0]);

  { --- base 2 and base 10 -------------------------------------------- }
  for i := 0 to N - 1 do
    A[i] := (i + 1) * 100.0;
  MatrixLog2(@A[0], LineWidth, W, H);
  Show('log2', @A[0]);
  for i := 0 to N - 1 do
    A[i] := (i + 1) * 100.0;
  MatrixLog10(@A[0], LineWidth, W, H);
  Show('log10', @A[0]);

  { --- atan2: three pointers, three strides, Dest may alias Y ------- }
  for row := 0 to H - 1 do
    for col := 0 to W - 1 do
    begin
      i := row * W + col;
      Y[i] := col - 2;      { y }
      X[i] := row - 1;      { x }
    end;
  MatrixAtan2(@Ang[0], LineWidth, @Y[0], LineWidth, @X[0], LineWidth, W, H);
  Show('atan2(y,x)', @Ang[0]);

  { in place: Dest = Y }
  for row := 0 to H - 1 do
    for col := 0 to W - 1 do
    begin
      i := row * W + col;
      Y[i] := col - 2;
      X[i] := row - 1;
    end;
  MatrixAtan2(@Y[0], LineWidth, @Y[0], LineWidth, @X[0], LineWidth, W, H);
  Show('atan2 in place', @Y[0]);

  { --- tanh and atan -------------------------------------------------- }
  for i := 0 to N - 1 do
    A[i] := (i - 6) * 0.75;
  MatrixTanh(@A[0], LineWidth, W, H);
  Show('tanh', @A[0]);
  for i := 0 to N - 1 do
    A[i] := (i - 6) * 2.0;
  MatrixAtan(@A[0], LineWidth, W, H);
  Show('atan', @A[0]);
end.
