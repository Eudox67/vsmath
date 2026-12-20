// ###########################################################
// #### vsmath - vector single math
// ####
// #### Copyright 2026 Eudox67. All rights reserved.
// #### Licensed under the Apache License, Version 2.0 - see LICENSE.
// ###########################################################
// FPCUnit tests for the transcendental kernels (sin, cos, sincos, exp, log,
// tanh). Transcendentals cannot be compared bit for bit, so the reference is the
// Double precision Math unit and every lane is checked against a documented
// absolute (sin/cos/tanh) or relative (exp/log) tolerance.
unit TestVsMathTranscendental;

{$MODE OBJFPC}{$H+}

{$I VsMath_CPU.inc}

interface

uses
  fpcunit, testregistry;

{$IFDEF CPUX64}

type
  TvsmathTranscendentalTests = class(TTestCase)
  private
    function AVXReady: Boolean;
    function FMAReady: Boolean;
  published
    procedure TestSSESinCos;
    procedure TestSSEExp;
    procedure TestSSELog;
    procedure TestSSETanh;
    procedure TestSSESinCosPair;
    procedure TestAVXSinCos;
    procedure TestAVXExpLogTanh;
    procedure TestFMAKernels;
    procedure TestSinCosMatchesSeparate;
    procedure TestSpecialValues;
    procedure TestWidthTailAndPadding;
    procedure TestAlignedForwarders;
    procedure TestLogAllLevels;
    procedure TestLog2Log10;
    procedure TestSSEAtan;
    procedure TestAVXAtan;
    procedure TestFMAAtan;
    procedure TestSSEAtan2;
    procedure TestAVXAtan2;
    procedure TestFMAAtan2;
    procedure TestAtan2SpecialValues;
    procedure TestAtan2StridedAndAlias;
    procedure TestCompleteUnarySet;
    procedure TestCompleteSpecialValues;
    procedure TestOutOfPlaceUnarySet;
    procedure TestOutOfPlaceAlias;
    procedure TestBasicOutOfPlace;
    procedure TestExtendedCbrtAndAsinh;
  end;

{$ENDIF}

implementation

{$IFDEF CPUX64}

uses
  SysUtils, Math, cpu, CPUFeaturesSingle, MatrixConstSingle,
  ASMMatrixTranscendentalOperationsSinglex64,
  AVXMatrixTranscendentalOperationsSinglex64,
  FMAMatrixTranscendentalOperationsSinglex64,
  MatrixASMDispatchSingle;

const
  cTol = 1e-5;   { the kernels compute in Single, the reference in Double }

type
  TSingleVec = array of Single;
  TUnaryProc = procedure(Dest: PSingle; const LineWidth, Width, Height: NativeInt);
  TAtan2Proc = procedure(Dest, Y, X: PSingle; Count: NativeInt);

function RefOf(AOp: Integer; const V: Double): Double;
var
  ax, t: Double;
begin
  case AOp of
    0: Result := Sin(V);
    1: Result := Cos(V);
    2: Result := Exp(V);
    3: Result := Ln(V);
    7: Result := ArcTan(V);
  else
    ax := Abs(V);
    if ax > 40.0 then t := 1.0
    else t := 1.0 - 2.0 / (Exp(2.0 * ax) + 1.0);
    if V < 0 then t := -t;
    Result := t;
  end;
end;

// op: 0 sin/cos, 1 exp, 2 log, 3 tanh. The log sweep feeds exp(-20..20), so the
// reference argument is log(Input), not Input.
function MakeSweep(AOp, ACount: Integer): TSingleVec;
var
  i: Integer;
  t: Double;
begin
  Result := nil;
  SetLength(Result, ACount);
  for i := 0 to ACount - 1 do
    case AOp of
      0: Result[i] := (i - ACount div 2) * 256.0;   { sin/cos, |x| <= 8192 }
      4: Result[i] := (i - ACount div 2) * 0.37;    { sin/cos, small }
      1: Result[i] := -87.0 + i * (175.0 / (ACount - 1));
      2: begin
           t := -20.0 + i * (40.0 / (ACount - 1));
           Result[i] := Exp(t);
         end;
    else
      Result[i] := -12.0 + i * (24.0 / (ACount - 1));
    end;
end;

procedure CheckKernel(const AName: string; AKernel: TUnaryProc; AOp: Integer;
  const AValues: array of Single; ARelative: Boolean);
var
  Buf: TSingleVec;
  i: Integer;
  Want, Got, Err: Double;
begin
  SetLength(Buf, Length(AValues));
  for i := 0 to High(AValues) do
    Buf[i] := AValues[i];

  AKernel(@Buf[0], Length(Buf) * SizeOf(Single), Length(Buf), 1);

  for i := 0 to High(AValues) do
  begin
    Want := RefOf(AOp, AValues[i]);
    Got := Buf[i];
    Err := Abs(Got - Want);
    if ARelative then
      Err := Err / Math.Max(Abs(Want), 1e-30);
    if not (Err <= cTol) then
      TAssert.AssertTrue(Format('%s: index %d, in %.9g, got %.9g, want %.9g, err %.3g',
        [AName, i, AValues[i], Got, Want, Err]), False);
  end;
end;

procedure MakeAtan2Sweep(out YV, XV: TSingleVec; ACount: Integer);
var
  i: Integer;
begin
  SetLength(YV, ACount);
  SetLength(XV, ACount);
  for i := 0 to ACount - 1 do
  begin
    YV[i] := (i - ACount div 2) * 0.37;
    XV[i] := (ACount div 2 - 1 - i) * 0.21;
  end;
end;

procedure CheckAtan2Kernel(const AName: string; AKernel: TAtan2Proc;
  const YV, XV: array of Single);
var
  Buf: TSingleVec;
  i: Integer;
  Err: Double;
begin
  SetLength(Buf, Length(YV));
  AKernel(@Buf[0], @YV[0], @XV[0], Length(YV));
  for i := 0 to High(YV) do
  begin
    Err := Abs(Buf[i] - ArcTan2(Double(YV[i]), Double(XV[i])));
    if not (Err <= cTol) then
      TAssert.AssertTrue(Format('%s: index %d y=%.9g x=%.9g got %.9g want %.9g',
        [AName, i, YV[i], XV[i], Buf[i],
         ArcTan2(Double(YV[i]), Double(XV[i]))]), False);
  end;
end;

function TvsmathTranscendentalTests.AVXReady: Boolean;
begin
  { the AVX kernels are raw AVX2 (vroundps / vpslld on ymm) }
  Result := AVXSupport and AVX2Support;
  if not Result then
    Ignore('CPU has no AVX2 support');
end;

function TvsmathTranscendentalTests.FMAReady: Boolean;
begin
  Result := AVXReady and IsFMAPresent;
  if not Result then
    Ignore('CPU has no FMA3 support');
end;

procedure TvsmathTranscendentalTests.TestSSESinCos;
var
  V: TSingleVec;
begin
  if not IsSSE3Present then
  begin
    Ignore('CPU has no SSE3 support');
    Exit;
  end;

  V := MakeSweep(4, 64);
  CheckKernel('sse sin (small)', @ASMMatrixSinUnAligned, 0, V, False);
  CheckKernel('sse cos (small)', @ASMMatrixCosUnAligned, 1, V, False);

  { the documented range is |x| <= 8192 }
  V := MakeSweep(0, 64);
  CheckKernel('sse sin wide', @ASMMatrixSinUnAligned, 0, V, False);
  CheckKernel('sse cos wide', @ASMMatrixCosUnAligned, 1, V, False);
end;

procedure TvsmathTranscendentalTests.TestSSEExp;
begin
  if not IsSSE3Present then
  begin
    Ignore('CPU has no SSE3 support');
    Exit;
  end;
  CheckKernel('sse exp', @ASMMatrixExpUnAligned, 2, MakeSweep(1, 64), True);
end;

procedure TvsmathTranscendentalTests.TestSSELog;
begin
  if not IsSSE3Present then
  begin
    Ignore('CPU has no SSE3 support');
    Exit;
  end;
  CheckKernel('sse log', @ASMMatrixLogUnAligned, 3, MakeSweep(2, 64), True);
end;

procedure TvsmathTranscendentalTests.TestSSETanh;
begin
  if not IsSSE3Present then
  begin
    Ignore('CPU has no SSE3 support');
    Exit;
  end;
  CheckKernel('sse tanh', @ASMMatrixTanhUnAligned, 4, MakeSweep(3, 64), False);
end;

procedure TvsmathTranscendentalTests.TestSSESinCosPair;
var
  S, C, Orig: TSingleVec;
  i: Integer;
begin
  if not IsSSE3Present then
  begin
    Ignore('CPU has no SSE3 support');
    Exit;
  end;

  S := MakeSweep(0, 64);
  Orig := Copy(S);
  C := Copy(S);
  ASMMatrixSinCosUnAligned(@S[0], @C[0], 64 * SizeOf(Single), 64, 1);

  for i := 0 to High(S) do
  begin
    if Abs(S[i] - Sin(Orig[i])) > cTol then
      Fail(Format('sse sincos: sin %d got %.9g want %.9g',
        [i, S[i], Sin(Orig[i])]));
    if Abs(C[i] - Cos(Orig[i])) > cTol then
      Fail(Format('sse sincos: cos %d got %.9g want %.9g',
        [i, C[i], Cos(Orig[i])]));
  end;
end;

procedure TvsmathTranscendentalTests.TestAVXSinCos;
var
  V, S, C, Orig: TSingleVec;
  i: Integer;
begin
  if not AVXReady then
    Exit;

  V := MakeSweep(4, 64);
  CheckKernel('avx sin', @AVXMatrixSinUnAligned, 0, V, False);
  CheckKernel('avx cos', @AVXMatrixCosUnAligned, 1, V, False);
  CheckKernel('avx sin wide', @AVXMatrixSinUnAligned, 0, MakeSweep(0, 64), False);

  S := MakeSweep(0, 64);
  Orig := Copy(S);
  C := Copy(S);
  AVXMatrixSinCosUnAligned(@S[0], @C[0], 64 * SizeOf(Single), 64, 1);
  for i := 0 to High(S) do
  begin
    if Abs(S[i] - Sin(Orig[i])) > cTol then
      Fail(Format('avx sincos: sin %d got %.9g want %.9g',
        [i, S[i], Sin(Orig[i])]));
    if Abs(C[i] - Cos(Orig[i])) > cTol then
      Fail(Format('avx sincos: cos %d got %.9g want %.9g',
        [i, C[i], Cos(Orig[i])]));
  end;
end;

procedure TvsmathTranscendentalTests.TestAVXExpLogTanh;
begin
  if not AVXReady then
    Exit;
  CheckKernel('avx exp', @AVXMatrixExpUnAligned, 2, MakeSweep(1, 64), True);
  CheckKernel('avx log', @AVXMatrixLogUnAligned, 3, MakeSweep(2, 64), True);
  CheckKernel('avx tanh', @AVXMatrixTanhUnAligned, 4, MakeSweep(3, 64), False);
end;

procedure TvsmathTranscendentalTests.TestFMAKernels;
var
  S, C, Orig: TSingleVec;
  i: Integer;
begin
  if not FMAReady then
    Exit;
  CheckKernel('fma sin', @FMAMatrixSinUnAligned, 0, MakeSweep(0, 64), False);
  CheckKernel('fma cos', @FMAMatrixCosUnAligned, 1, MakeSweep(4, 64), False);
  CheckKernel('fma exp', @FMAMatrixExpUnAligned, 2, MakeSweep(1, 64), True);
  CheckKernel('fma log', @FMAMatrixLogUnAligned, 3, MakeSweep(2, 64), True);
  CheckKernel('fma tanh', @FMAMatrixTanhUnAligned, 4, MakeSweep(3, 64), False);

  S := MakeSweep(4, 64);
  Orig := Copy(S);
  C := Copy(S);
  FMAMatrixSinCosUnAligned(@S[0], @C[0], 64 * SizeOf(Single), 64, 1);
  for i := 0 to High(S) do
  begin
    if Abs(S[i] - Sin(Orig[i])) > cTol then
      Fail(Format('fma sincos: sin %d got %.9g want %.9g',
        [i, S[i], Sin(Orig[i])]));
    if Abs(C[i] - Cos(Orig[i])) > cTol then
      Fail(Format('fma sincos: cos %d got %.9g want %.9g',
        [i, C[i], Cos(Orig[i])]));
  end;
end;

// SinCos has to agree with the two single-purpose kernels bit for bit (it runs
// the same reduction and polynomials, only the lane selection is shared).
procedure TvsmathTranscendentalTests.TestSinCosMatchesSeparate;
var
  S, C, S2, C2: TSingleVec;
  i: Integer;
begin
  if not IsSSE3Present then
  begin
    Ignore('CPU has no SSE3 support');
    Exit;
  end;

  S := MakeSweep(0, 64);
  C := Copy(S);
  S2 := Copy(S);
  C2 := Copy(S);
  ASMMatrixSinCosUnAligned(@S[0], @C[0], 64 * SizeOf(Single), 64, 1);
  ASMMatrixSinUnAligned(@S2[0], 64 * SizeOf(Single), 64, 1);
  ASMMatrixCosUnAligned(@C2[0], 64 * SizeOf(Single), 64, 1);
  for i := 0 to High(S) do
  begin
    AssertEquals('sse sincos sin ' + IntToStr(i), S2[i], S[i], 0);
    AssertEquals('sse sincos cos ' + IntToStr(i), C2[i], C[i], 0);
  end;

  if not AVXReady then
    Exit;
  S := MakeSweep(4, 64);
  C := Copy(S);
  S2 := Copy(S);
  C2 := Copy(S);
  AVXMatrixSinCosUnAligned(@S[0], @C[0], 64 * SizeOf(Single), 64, 1);
  AVXMatrixSinUnAligned(@S2[0], 64 * SizeOf(Single), 64, 1);
  AVXMatrixCosUnAligned(@C2[0], 64 * SizeOf(Single), 64, 1);
  for i := 0 to High(S) do
  begin
    AssertEquals('avx sincos sin ' + IntToStr(i), S2[i], S[i], 0);
    AssertEquals('avx sincos cos ' + IntToStr(i), C2[i], C[i], 0);
  end;
end;

procedure TvsmathTranscendentalTests.TestSpecialValues;
var
  B: array[0..7] of Single;

  procedure Reset;
  var
    i: Integer;
  begin
    for i := 0 to 7 do
      B[i] := 0;
    B[0] := 0;           B[1] := 1;
    B[2] := Infinity;    B[3] := NegInfinity;
    B[4] := NaN;         B[5] := -1;
    B[6] := -0.0;
  end;

begin
  Reset;
  MatrixSin(@B[0], 8 * SizeOf(Single), 8, 1);
  AssertEquals('sin(0)', 0.0, B[0], 0);
  AssertTrue('sin(+Inf) is NaN', IsNan(Double(B[2])));
  AssertTrue('sin(-Inf) is NaN', IsNan(Double(B[3])));
  AssertTrue('sin(NaN) is NaN', IsNan(Double(B[4])));

  Reset;
  MatrixCos(@B[0], 8 * SizeOf(Single), 8, 1);
  AssertEquals('cos(0)', 1.0, B[0], 0);
  AssertTrue('cos(+Inf) is NaN', IsNan(Double(B[2])));
  AssertTrue('cos(NaN) is NaN', IsNan(Double(B[4])));

  Reset;
  MatrixExp(@B[0], 8 * SizeOf(Single), 8, 1);
  AssertEquals('exp(0)', 1.0, B[0], 0);
  AssertTrue('exp(+Inf) is +Inf', IsInfinite(Double(B[2])) and (B[2] > 0));
  AssertEquals('exp(-Inf) is 0', 0.0, B[3], 0);
  AssertTrue('exp(NaN) is NaN', IsNan(Double(B[4])));

  Reset;
  MatrixLn(@B[0], 8 * SizeOf(Single), 8, 1);
  AssertTrue('ln(0) is -Inf', IsInfinite(Double(B[0])) and (B[0] < 0));
  AssertTrue('ln(-0) is -Inf', IsInfinite(Double(B[6])) and (B[6] < 0));
  AssertEquals('ln(1)', 0.0, B[1], 0);
  AssertTrue('ln(+Inf) is +Inf', IsInfinite(Double(B[2])) and (B[2] > 0));
  AssertTrue('ln(NaN) is NaN', IsNan(Double(B[4])));
  AssertTrue('ln(-1) is NaN', IsNan(Double(B[5])));

  Reset;
  MatrixTanh(@B[0], 8 * SizeOf(Single), 8, 1);
  AssertEquals('tanh(0)', 0.0, B[0], 0);
  AssertEquals('tanh(+Inf)', 1.0, B[2], 0);
  AssertEquals('tanh(-Inf)', -1.0, B[3], 0);
  AssertTrue('tanh(NaN) is NaN', IsNan(Double(B[4])));

  Reset;
  MatrixAtan(@B[0], 8 * SizeOf(Single), 8, 1);
  AssertEquals('atan(0)', 0.0, B[0], 0);
  AssertEquals('atan(1)', Pi / 4, B[1], cTol);
  AssertEquals('atan(+Inf)', Pi / 2, B[2], cTol);
  AssertEquals('atan(-Inf)', -Pi / 2, B[3], cTol);
  AssertTrue('atan(NaN) is NaN', IsNan(Double(B[4])));
end;

// Odd widths exercise the lane tail of every dispatch level, and the pad behind
// the matrix catches a write past the last live element.
procedure TvsmathTranscendentalTests.TestWidthTailAndPadding;
const
  W = 13;
  H = 2;
  PAD = 8;
  POISON = 1.0e6;
var
  A, S, C: array of Single;
  lvl: Integer;
  i, y, idx: Integer;
begin
  SetLength(A, W * H + PAD);
  SetLength(S, W * H + PAD);
  SetLength(C, W * H + PAD);

  for lvl := 0 to 4 do
  begin
    InitMathFunctions(TCPUInstrType(lvl), False);

    for i := 0 to High(A) do
    begin
      A[i] := POISON;
      S[i] := POISON;
      C[i] := POISON;
    end;
    for y := 0 to H - 1 do
      for i := 0 to W - 1 do
      begin
        idx := y * W + i;
        A[idx] := (idx - 10) * 0.25;
        S[idx] := A[idx];
        C[idx] := A[idx];
      end;

    MatrixSin(@A[0], W * SizeOf(Single), W, H);
    for y := 0 to H - 1 do
      for i := 0 to W - 1 do
      begin
        idx := y * W + i;
        AssertEquals(Format('sin tail level %d (%d,%d)', [lvl, i, y]),
          Sin((idx - 10) * 0.25), A[idx], cTol);
      end;
    for i := W * H to High(A) do
      AssertEquals('sin pad at ' + IntToStr(i), POISON, A[i], 0);

    MatrixSinCos(@S[0], @C[0], W * SizeOf(Single), W, H);
    for y := 0 to H - 1 do
      for i := 0 to W - 1 do
      begin
        idx := y * W + i;
        AssertEquals(Format('sincos sin level %d (%d,%d)', [lvl, i, y]),
          Sin((idx - 10) * 0.25), S[idx], cTol);
        AssertEquals(Format('sincos cos level %d (%d,%d)', [lvl, i, y]),
          Cos((idx - 10) * 0.25), C[idx], cTol);
      end;
    for i := W * H to High(S) do
    begin
      AssertEquals('sincos sin pad at ' + IntToStr(i), POISON, S[i], 0);
      AssertEquals('sincos cos pad at ' + IntToStr(i), POISON, C[i], 0);
    end;

    { a wish above the CPU's capability is clamped down }
    if GetCurCPUInstrType <> TCPUInstrType(lvl) then
      Break;
  end;

  InitMathFunctions(GetBestCPUInstrType, False);
end;

// The Aligned twins forward to the UnAligned bodies, so they must agree exactly.
procedure TvsmathTranscendentalTests.TestAlignedForwarders;
var
  A, B: TSingleVec;

  procedure Same(const AName: string; AAligned, AUnAligned: TUnaryProc; ASweep: Integer);
  var
    j: Integer;
  begin
    A := MakeSweep(ASweep, 64);
    B := Copy(A);
    AAligned(@A[0], 64 * SizeOf(Single), 64, 1);
    AUnAligned(@B[0], 64 * SizeOf(Single), 64, 1);
    for j := 0 to High(A) do
      AssertEquals(AName + ' lane ' + IntToStr(j), B[j], A[j], 0);
  end;

begin
  if not IsSSE3Present then
  begin
    Ignore('CPU has no SSE3 support');
    Exit;
  end;

  Same('sse sin aligned', @ASMMatrixSinAligned, @ASMMatrixSinUnAligned, 0);
  Same('sse cos aligned', @ASMMatrixCosAligned, @ASMMatrixCosUnAligned, 0);
  Same('sse exp aligned', @ASMMatrixExpAligned, @ASMMatrixExpUnAligned, 1);
  Same('sse log aligned', @ASMMatrixLogAligned, @ASMMatrixLogUnAligned, 2);
  Same('sse tanh aligned', @ASMMatrixTanhAligned, @ASMMatrixTanhUnAligned, 3);
  Same('sse atan aligned', @ASMMatrixAtanAligned, @ASMMatrixAtanUnAligned, 3);

  if not AVXReady then
    Exit;
  Same('avx sin aligned', @AVXMatrixSinAligned, @AVXMatrixSinUnAligned, 0);
  Same('avx cos aligned', @AVXMatrixCosAligned, @AVXMatrixCosUnAligned, 0);
  Same('avx exp aligned', @AVXMatrixExpAligned, @AVXMatrixExpUnAligned, 1);
  Same('avx log aligned', @AVXMatrixLogAligned, @AVXMatrixLogUnAligned, 2);
  Same('avx tanh aligned', @AVXMatrixTanhAligned, @AVXMatrixTanhUnAligned, 3);
  Same('avx atan aligned', @AVXMatrixAtanAligned, @AVXMatrixAtanUnAligned, 3);
end;

procedure TvsmathTranscendentalTests.TestLogAllLevels;
const
  V: array[0..5] of Single = (0.0, -0.0, 1.0, -1.0, Infinity, NaN);
var
  lvl, i: Integer;
  B: array[0..7] of Single;
begin
  for lvl := 0 to 4 do
  begin
    InitMathFunctions(TCPUInstrType(lvl), False);
    for i := 0 to High(V) do
      B[i] := V[i];
    MatrixLn(@B[0], 8 * SizeOf(Single), 8, 1);
    AssertTrue(Format('ln(0) at level %d', [lvl]),
      IsInfinite(Double(B[0])) and (B[0] < 0));
    AssertTrue(Format('ln(-0) at level %d', [lvl]),
      IsInfinite(Double(B[1])) and (B[1] < 0));
    AssertEquals(Format('ln(1) at level %d', [lvl]), 0.0, B[2], 0);
    AssertTrue(Format('ln(-1) at level %d', [lvl]), IsNan(Double(B[3])));
    AssertTrue(Format('ln(+Inf) at level %d', [lvl]),
      IsInfinite(Double(B[4])) and (B[4] > 0));
    AssertTrue(Format('ln(NaN) at level %d', [lvl]), IsNan(Double(B[5])));
    if GetCurCPUInstrType <> TCPUInstrType(lvl) then
      Break;
  end;
  InitMathFunctions(GetBestCPUInstrType, False);
end;

procedure TvsmathTranscendentalTests.TestLog2Log10;
var
  V, O: TSingleVec;
  i: Integer;
begin
  V := MakeSweep(2, 64);
  O := Copy(V);
  MatrixLog2(@V[0], 64 * SizeOf(Single), 64, 1);
  for i := 0 to High(V) do
    AssertEquals('log2 ' + IntToStr(i), Ln(Double(O[i])) / Ln(2.0), V[i], cTol);

  V := Copy(O);
  MatrixLog10(@V[0], 64 * SizeOf(Single), 64, 1);
  for i := 0 to High(V) do
    AssertEquals('log10 ' + IntToStr(i), Ln(Double(O[i])) / Ln(10.0), V[i], cTol);

  SetLength(V, 64);
  for i := 0 to 63 do
    V[i] := 1.0;
  V[0] := 1.0;
  V[1] := 8.0;
  V[2] := 1000.0;
  MatrixLog2(@V[0], 64 * SizeOf(Single), 64, 1);
  AssertEquals('log2(1)', 0.0, V[0], 0);
  AssertEquals('log2(8)', 3.0, V[1], cTol);
  AssertEquals('log2(1000)', Ln(1000.0) / Ln(2.0), V[2], cTol);

  V[0] := 1.0;
  V[1] := 8.0;
  V[2] := 1000.0;
  MatrixLog10(@V[0], 64 * SizeOf(Single), 64, 1);
  AssertEquals('log10(1)', 0.0, V[0], 0);
  AssertEquals('log10(8)', Ln(8.0) / Ln(10.0), V[1], cTol);
  AssertEquals('log10(1000)', 3.0, V[2], cTol);
end;

procedure TvsmathTranscendentalTests.TestSSEAtan;
begin
  if not IsSSE3Present then
  begin
    Ignore('CPU has no SSE3 support');
    Exit;
  end;
  CheckKernel('sse atan', @ASMMatrixAtanUnAligned, 7, MakeSweep(3, 64), False);
  CheckKernel('sse atan wide', @ASMMatrixAtanUnAligned, 7, MakeSweep(0, 64), False);
end;

procedure TvsmathTranscendentalTests.TestAVXAtan;
begin
  if not AVXReady then
    Exit;
  CheckKernel('avx atan', @AVXMatrixAtanUnAligned, 7, MakeSweep(3, 64), False);
  CheckKernel('avx atan wide', @AVXMatrixAtanUnAligned, 7, MakeSweep(0, 64), False);
end;

procedure TvsmathTranscendentalTests.TestFMAAtan;
begin
  if not FMAReady then
    Exit;
  CheckKernel('fma atan', @FMAMatrixAtanUnAligned, 7, MakeSweep(3, 64), False);
  CheckKernel('fma atan wide', @FMAMatrixAtanUnAligned, 7, MakeSweep(0, 64), False);
end;

procedure TvsmathTranscendentalTests.TestSSEAtan2;
var
  YV, XV: TSingleVec;
begin
  if not IsSSE3Present then
  begin
    Ignore('CPU has no SSE3 support');
    Exit;
  end;
  MakeAtan2Sweep(YV, XV, 64);
  CheckAtan2Kernel('sse atan2', @ASMVecAtan2, YV, XV);
end;

procedure TvsmathTranscendentalTests.TestAVXAtan2;
var
  YV, XV: TSingleVec;
begin
  if not AVXReady then
    Exit;
  MakeAtan2Sweep(YV, XV, 64);
  CheckAtan2Kernel('avx atan2', @AVXVecAtan2, YV, XV);
end;

procedure TvsmathTranscendentalTests.TestFMAAtan2;
var
  YV, XV: TSingleVec;
begin
  if not FMAReady then
    Exit;
  MakeAtan2Sweep(YV, XV, 64);
  CheckAtan2Kernel('fma atan2', @FMAVecAtan2, YV, XV);
end;

procedure TvsmathTranscendentalTests.TestAtan2SpecialValues;
var
  Y, X, D: array[0..7] of Single;
  lvl: Integer;
begin
  Y[0] := 0;            X[0] := 0;
  Y[1] := 0;            X[1] := -0.0;
  Y[2] := -0.0;         X[2] := -0.0;
  Y[3] := Infinity;     X[3] := Infinity;
  Y[4] := NaN;          X[4] := 1;
  Y[5] := 1;            X[5] := NegInfinity;
  Y[6] := 1;            X[6] := 0;
  Y[7] := -1;           X[7] := 0;

  for lvl := 0 to 4 do
  begin
    InitMathFunctions(TCPUInstrType(lvl), False);

    MatrixAtan2(@D[0], 8 * SizeOf(Single), @Y[0], 8 * SizeOf(Single),
      @X[0], 8 * SizeOf(Single), 8, 1);

    AssertEquals(Format('atan2(+0,+0) at %d', [lvl]), 0.0, D[0], 0);
    AssertEquals(Format('atan2(+0,-0) at %d', [lvl]), Pi, D[1], cTol);
    AssertEquals(Format('atan2(-0,-0) at %d', [lvl]), -Pi, D[2], cTol);
    AssertEquals(Format('atan2(+Inf,+Inf) at %d', [lvl]), Pi / 4, D[3], cTol);
    AssertTrue(Format('atan2(NaN,1) at %d', [lvl]), IsNan(Double(D[4])));
    AssertEquals(Format('atan2(1,-Inf) at %d', [lvl]), Pi, D[5], cTol);
    AssertEquals(Format('atan2(1,0) at %d', [lvl]), Pi / 2, D[6], cTol);
    AssertEquals(Format('atan2(-1,0) at %d', [lvl]), -Pi / 2, D[7], cTol);

    if GetCurCPUInstrType <> TCPUInstrType(lvl) then
      Break;
  end;
  InitMathFunctions(GetBestCPUInstrType, False);
end;

procedure TvsmathTranscendentalTests.TestAtan2StridedAndAlias;
const
  W = 9;
  H = 2;
  PAD = 2;
  LW = (W + PAD) * SizeOf(Single);
  POISON = 1.0e6;
var
  Y, X, D: array of Single;
  i, row, col, idx: Integer;
  Want, Got: Double;
begin
  SetLength(Y, (W + PAD) * H);
  SetLength(X, (W + PAD) * H);
  SetLength(D, (W + PAD) * H);
  for i := 0 to High(Y) do
  begin
    Y[i] := POISON;
    X[i] := POISON;
    D[i] := POISON;
  end;
  for row := 0 to H - 1 do
    for col := 0 to W - 1 do
    begin
      idx := row * (W + PAD) + col;
      Y[idx] := (idx - 7) * 0.31;
      X[idx] := (4 - idx) * 0.19;
    end;

  MatrixAtan2(@D[0], LW, @Y[0], LW, @X[0], LW, W, H);

  for row := 0 to H - 1 do
    for col := 0 to W - 1 do
    begin
      idx := row * (W + PAD) + col;
      Want := ArcTan2(Double(Y[idx]), Double(X[idx]));
      Got := D[idx];
      if Abs(Got - Want) > cTol then
        Fail(Format('atan2 strided (%d,%d): got %.9g want %.9g',
          [col, row, Got, Want]));
    end;
  for row := 0 to H - 1 do
    for col := W to W + PAD - 1 do
    begin
      idx := row * (W + PAD) + col;
      AssertEquals('atan2 dest pad at ' + IntToStr(idx), POISON, D[idx], 0);
      AssertEquals('atan2 y pad at ' + IntToStr(idx), POISON, Y[idx], 0);
      AssertEquals('atan2 x pad at ' + IntToStr(idx), POISON, X[idx], 0);
    end;

  { Dest may alias Y: the row kernel loads a whole lane block before storing it }
  for i := 0 to High(Y) do
  begin
    Y[i] := POISON;
    X[i] := POISON;
  end;
  for row := 0 to H - 1 do
    for col := 0 to W - 1 do
    begin
      idx := row * (W + PAD) + col;
      Y[idx] := (idx - 7) * 0.31;
      X[idx] := (4 - idx) * 0.19;
    end;

  MatrixAtan2(@Y[0], LW, @Y[0], LW, @X[0], LW, W, H);

  for row := 0 to H - 1 do
    for col := 0 to W - 1 do
    begin
      idx := row * (W + PAD) + col;
      Want := ArcTan2(Double((idx - 7) * 0.31), Double((4 - idx) * 0.19));
      Got := Y[idx];
      if Abs(Got - Want) > cTol then
        Fail(Format('atan2 alias (%d,%d): got %.9g want %.9g',
          [col, row, Got, Want]));
    end;
end;

{$ENDIF}

// Reference for the additional unary operations (op codes 0..11).
function RefNewOp(AOp: Integer; const V: Double): Double;
begin
  case AOp of
    0: Result := Exp(V * Ln(2.0));
    1: Result := ExpM1(V);
    2: Result := LnXP1(V);
    3: Result := Sin(V) / Cos(V);
    4: if Abs(V) <= 1.0 then Result := ArcSin(V) else Result := NaN;
    5: if Abs(V) <= 1.0 then Result := ArcCos(V) else Result := NaN;
    6: Result := Sinh(V);
    7: Result := Cosh(V);
    8: Result := ArcSinH(V);
    9: if V >= 1.0 then Result := ArcCosH(V) else Result := NaN;
    10: if Abs(V) < 1.0 then Result := ArcTanH(V) else Result := NaN;
    11:
      if V = 0.0 then Result := V
      else if V < 0.0 then Result := -Exp(Ln(-V) / 3.0)
      else Result := Exp(Ln(V) / 3.0);
  else
    Result := NaN;
  end;
end;

procedure ApplyNewOp(AOp: Integer; Dest: PSingle;
  const LineWidth, Width, Height: NativeInt);
begin
  case AOp of
    0: MatrixExp2(Dest, LineWidth, Width, Height);
    1: MatrixExpm1(Dest, LineWidth, Width, Height);
    2: MatrixLog1p(Dest, LineWidth, Width, Height);
    3: MatrixTan(Dest, LineWidth, Width, Height);
    4: MatrixAsin(Dest, LineWidth, Width, Height);
    5: MatrixAcos(Dest, LineWidth, Width, Height);
    6: MatrixSinh(Dest, LineWidth, Width, Height);
    7: MatrixCosh(Dest, LineWidth, Width, Height);
    8: MatrixAsinh(Dest, LineWidth, Width, Height);
    9: MatrixAcosh(Dest, LineWidth, Width, Height);
    10: MatrixAtanh(Dest, LineWidth, Width, Height);
    11: MatrixCbrt(Dest, LineWidth, Width, Height);
  end;
end;

procedure ApplyToNewOp(AOp: Integer; Dest: PSingle; const DestLW, SrcLW, Width, Height: NativeInt; Src: PSingle);
begin
  case AOp of
    0: MatrixExp2To(Dest, DestLW, Src, SrcLW, Width, Height);
    1: MatrixExpm1To(Dest, DestLW, Src, SrcLW, Width, Height);
    2: MatrixLog1pTo(Dest, DestLW, Src, SrcLW, Width, Height);
    3: MatrixTanTo(Dest, DestLW, Src, SrcLW, Width, Height);
    4: MatrixAsinTo(Dest, DestLW, Src, SrcLW, Width, Height);
    5: MatrixAcosTo(Dest, DestLW, Src, SrcLW, Width, Height);
    6: MatrixSinhTo(Dest, DestLW, Src, SrcLW, Width, Height);
    7: MatrixCoshTo(Dest, DestLW, Src, SrcLW, Width, Height);
    8: MatrixAsinhTo(Dest, DestLW, Src, SrcLW, Width, Height);
    9: MatrixAcoshTo(Dest, DestLW, Src, SrcLW, Width, Height);
    10: MatrixAtanhTo(Dest, DestLW, Src, SrcLW, Width, Height);
    11: MatrixCbrtTo(Dest, DestLW, Src, SrcLW, Width, Height);
  end;
end;

function SweepValue(AOp, AIndex, ACount: Integer): Single;
var t: Double;
begin
  if ACount <= 1 then t := 0.0
  else t := -1.0 + 2.0 * AIndex / (ACount - 1);
  case AOp of
    0: Result := Single(t * 60.0);
    1: Result := Single(t * 8.0);
    2: Result := Single(-0.9 + (AIndex + 1.0) / (ACount + 1.0) * 20.0);
    3: Result := Single(t * 1.4);
    4, 5: Result := Single(t);
    6, 7: Result := Single(t * 10.0);
    8: Result := Single(t * 10.0);
    9: Result := Single(1.0 + (AIndex + 1.0) / (ACount + 1.0) * 12.0);
    10: Result := Single(t * 0.95);
    11: Result := Single(t * 1000.0);
  else
    Result := 0.0;
  end;
end;

procedure TvsmathTranscendentalTests.TestCompleteUnarySet;
const
  cLevels: array[0..4] of TCPUInstrType = (itFPU, itSSE, itAVX, itFMA, itAVX512);
  cNames: array[0..4] of string = ('FPU', 'SSE', 'AVX', 'FMA', 'AVX512');
  cCount = 41;
var
  buf: array[0..cCount - 1] of Single;
  op, lev, i: Integer;
  want, got, err: Double;
begin
  if not IsSSE3Present then
  begin
    Ignore('CPU has no SSE3 support');
    exit;
  end;
  for lev := 0 to 4 do
  begin
    if (lev = 2) and not AVXReady then continue;
    if (lev = 3) and not FMAReady then continue;
    if (lev = 4) and not IsAVX512FullPresent then continue;
    InitMathFunctions(cLevels[lev], False);
    for op := 0 to 11 do
    begin
      for i := 0 to cCount - 1 do
        buf[i] := SweepValue(op, i, cCount);
      { width 41 leaves a non-multiple tail at every vector width }
      ApplyNewOp(op, @buf[0], cCount * SizeOf(Single), cCount, 1);
      for i := 0 to cCount - 1 do
      begin
        want := RefNewOp(op, SweepValue(op, i, cCount));
        got := buf[i];
        if IsNan(want) then
          AssertTrue(Format('%s op %d[%d] expected NaN, got %.9g',
            [cNames[lev], op, i, got]), IsNan(got))
        else
        begin
          err := Abs(got - want) / Max(1.0, Abs(want));
          AssertTrue(Format('%s op %d[%d] in %.9g got %.9g want %.9g err %.3g',
            [cNames[lev], op, i, SweepValue(op, i, cCount), got, want, err]),
            err <= 1e-5);
        end;
      end;
    end;
  end;
  InitMathFunctions(GetBestCPUInstrType, False);
end;

procedure TvsmathTranscendentalTests.TestCompleteSpecialValues;
const
  cLevels: array[0..4] of TCPUInstrType = (itFPU, itSSE, itAVX, itFMA, itAVX512);
var
  b: array[0..7] of Single;
  lev: Integer;

  procedure Reset;
  begin
    b[0] := 0.0; b[1] := 1.0; b[2] := Infinity; b[3] := NegInfinity;
    b[4] := NaN; b[5] := -1.0; b[6] := -0.0; b[7] := 2.0;
  end;

begin
  if not IsSSE3Present then
  begin
    Ignore('CPU has no SSE3 support');
    exit;
  end;
  for lev := 0 to 4 do
  begin
    if (lev = 2) and not AVXReady then continue;
    if (lev = 3) and not FMAReady then continue;
    if (lev = 4) and not IsAVX512FullPresent then continue;
    InitMathFunctions(cLevels[lev], False);

    Reset;
    MatrixExp2(@b[0], 8 * SizeOf(Single), 8, 1);
    AssertTrue('exp2 Inf', IsInfinite(b[2]) and (b[2] > 0));
    AssertEquals('exp2 -Inf', 0.0, b[3], 0);
    AssertTrue('exp2 NaN', IsNan(b[4]));
    AssertEquals('exp2 0', 1.0, b[0], 1e-6);

    Reset;
    MatrixExpm1(@b[0], 8 * SizeOf(Single), 8, 1);
    AssertTrue('expm1 NaN', IsNan(b[4]));
    AssertEquals('expm1 -0 sign', 0.0, b[6], 0);
    AssertTrue('expm1 -0 negative', not (b[6] > 0));
    AssertTrue('expm1 Inf', IsInfinite(b[2]) and (b[2] > 0));

    Reset;
    MatrixLog1p(@b[0], 8 * SizeOf(Single), 8, 1);
    AssertTrue('log1p -1 -Inf', IsInfinite(b[5]) and (b[5] < 0));
    AssertTrue('log1p -Inf NaN', IsNan(b[3]));
    AssertTrue('log1p Inf Inf', IsInfinite(b[2]) and (b[2] > 0));
    AssertTrue('log1p NaN', IsNan(b[4]));

    Reset;
    MatrixTan(@b[0], 8 * SizeOf(Single), 8, 1);
    AssertTrue('tan Inf NaN', IsNan(b[2]));
    AssertTrue('tan -Inf NaN', IsNan(b[3]));
    AssertTrue('tan NaN', IsNan(b[4]));

    Reset;
    MatrixAsin(@b[0], 8 * SizeOf(Single), 8, 1);
    AssertEquals('asin 0', 0.0, b[0], 1e-6);
    AssertEquals('asin 1', Pi / 2, b[1], 1e-5);
    AssertEquals('asin -1', -Pi / 2, b[5], 1e-5);
    AssertTrue('asin 2 NaN', IsNan(b[7]));

    Reset;
    MatrixAcos(@b[0], 8 * SizeOf(Single), 8, 1);
    AssertEquals('acos 0', Pi / 2, b[0], 1e-5);
    AssertEquals('acos 1', 0.0, b[1], 1e-6);
    AssertEquals('acos -1', Pi, b[5], 1e-5);
    AssertTrue('acos 2 NaN', IsNan(b[7]));

    Reset;
    MatrixSinh(@b[0], 8 * SizeOf(Single), 8, 1);
    AssertTrue('sinh -0 sign', not (b[6] > 0));
    AssertTrue('sinh Inf', IsInfinite(b[2]) and (b[2] > 0));
    AssertTrue('sinh -Inf', IsInfinite(b[3]) and (b[3] < 0));
    AssertTrue('sinh NaN', IsNan(b[4]));

    Reset;
    MatrixCosh(@b[0], 8 * SizeOf(Single), 8, 1);
    AssertEquals('cosh 0', 1.0, b[0], 1e-6);
    AssertTrue('cosh Inf', IsInfinite(b[2]) and (b[2] > 0));
    AssertTrue('cosh NaN', IsNan(b[4]));

    Reset;
    MatrixAsinh(@b[0], 8 * SizeOf(Single), 8, 1);
    AssertTrue('asinh -0 sign', not (b[6] > 0));
    AssertEquals('asinh 1', 0.881373587, b[1], 1e-5);
    AssertTrue('asinh -Inf', IsInfinite(b[3]) and (b[3] < 0));

    Reset;
    MatrixAcosh(@b[0], 8 * SizeOf(Single), 8, 1);
    AssertTrue('acosh 0 NaN', IsNan(b[0]));
    AssertEquals('acosh 1', 0.0, b[1], 1e-6);
    AssertTrue('acosh Inf', IsInfinite(b[2]) and (b[2] > 0));
    AssertTrue('acosh NaN', IsNan(b[4]));

    Reset;
    MatrixAtanh(@b[0], 8 * SizeOf(Single), 8, 1);
    AssertTrue('atanh 1 Inf', IsInfinite(b[1]) and (b[1] > 0));
    AssertTrue('atanh -1 -Inf', IsInfinite(b[5]) and (b[5] < 0));
    AssertTrue('atanh 2 NaN', IsNan(b[7]));
    AssertTrue('atanh NaN', IsNan(b[4]));

    Reset;
    MatrixCbrt(@b[0], 8 * SizeOf(Single), 8, 1);
    AssertEquals('cbrt 0', 0.0, b[0], 0);
    AssertEquals('cbrt 1', 1.0, b[1], 1e-6);
    AssertTrue('cbrt Inf', IsInfinite(b[2]) and (b[2] > 0));
    AssertTrue('cbrt -Inf', IsInfinite(b[3]) and (b[3] < 0));
    AssertTrue('cbrt -0 sign', not (b[6] > 0));
    AssertTrue('cbrt NaN', IsNan(b[4]));
  end;
  InitMathFunctions(GetBestCPUInstrType, False);
end;

procedure TvsmathTranscendentalTests.TestOutOfPlaceUnarySet;
const
  cLevels: array[0..4] of TCPUInstrType = (itFPU, itSSE, itAVX, itFMA, itAVX512);
  cNames: array[0..4] of string = ('FPU', 'SSE', 'AVX', 'FMA', 'AVX512');
  cWidth = 37;
  cHeight = 3;
  cDstPad = 5;
  cSrcPad = 7;
  cPoison = 1234.5;
var
  Src, Dst: TSingleVec;
  lev, op, row, col, idx, sIdx, dIdx: Integer;
  want, got, err: Double;
begin
  if not IsSSE3Present then
  begin
    Ignore('CPU has no SSE3 support');
    exit;
  end;
  SetLength(Src, (cWidth + cSrcPad) * cHeight + cSrcPad);
  SetLength(Dst, (cWidth + cDstPad) * cHeight + cDstPad);
  for lev := 0 to 4 do
  begin
    if (lev = 2) and not AVXReady then continue;
    if (lev = 3) and not FMAReady then continue;
    if (lev = 4) and not IsAVX512FullPresent then continue;
    InitMathFunctions(cLevels[lev], False);
    for op := 0 to 11 do
    begin
      for idx := 0 to High(Src) do Src[idx] := cPoison;
      for idx := 0 to High(Dst) do Dst[idx] := cPoison;
      for row := 0 to cHeight - 1 do
        for col := 0 to cWidth - 1 do
        begin
          sIdx := row * (cWidth + cSrcPad) + col;
          Src[sIdx] := SweepValue(op, col + row * 3, cWidth + 6);
        end;

      { source and destination line widths deliberately differ }
      ApplyToNewOp(op, @Dst[0], (cWidth + cDstPad) * SizeOf(Single),
        (cWidth + cSrcPad) * SizeOf(Single), cWidth, cHeight, @Src[0]);

      for row := 0 to cHeight - 1 do
        for col := 0 to cWidth - 1 do
        begin
          sIdx := row * (cWidth + cSrcPad) + col;
          dIdx := row * (cWidth + cDstPad) + col;
          want := RefNewOp(op, Src[sIdx]);
          got := Dst[dIdx];
          if IsNan(want) then
            AssertTrue(Format('%s to op %d[%d,%d] expected NaN got %.9g',
              [cNames[lev], op, col, row, got]), IsNan(got))
          else
          begin
            err := Abs(got - want) / Max(1.0, Abs(want));
            AssertTrue(Format('%s to op %d[%d,%d] got %.9g want %.9g err %.3g',
              [cNames[lev], op, col, row, got, want, err]), err <= 1e-5);
          end;
        end;

      { padding columns must stay untouched }
      for row := 0 to cHeight - 1 do
        for col := cWidth to cWidth + cDstPad - 1 do
        begin
          idx := row * (cWidth + cDstPad) + col;
          AssertEquals('dst pad', cPoison, Dst[idx], 0);
        end;
      for row := 0 to cHeight - 1 do
        for col := cWidth to cWidth + cSrcPad - 1 do
        begin
          idx := row * (cWidth + cSrcPad) + col;
          AssertEquals('src pad', cPoison, Src[idx], 0);
        end;
    end;
  end;
  InitMathFunctions(GetBestCPUInstrType, False);
end;

procedure TvsmathTranscendentalTests.TestOutOfPlaceAlias;
const
  cWidth = 29;
  cHeight = 2;
  cPadding = 3;
var
  Buf: TSingleVec;
  op, row, col, idx: Integer;
  want, got, err: Double;
  input: Single;
begin
  if not AVXReady then
  begin
    Ignore('CPU has no AVX2 support');
    exit;
  end;
  InitMathFunctions(itAVX, False);
  SetLength(Buf, (cWidth + cPadding) * cHeight);
  for op := 0 to 11 do
  begin
    for row := 0 to cHeight - 1 do
      for col := 0 to cWidth - 1 do
      begin
        idx := row * (cWidth + cPadding) + col;
        input := SweepValue(op, col + row * 2, cWidth + 4);
        Buf[idx] := input;
      end;
    ApplyToNewOp(op, @Buf[0], (cWidth + cPadding) * SizeOf(Single),
      (cWidth + cPadding) * SizeOf(Single), cWidth, cHeight, @Buf[0]);
    for row := 0 to cHeight - 1 do
      for col := 0 to cWidth - 1 do
      begin
        idx := row * (cWidth + cPadding) + col;
        input := SweepValue(op, col + row * 2, cWidth + 4);
        want := RefNewOp(op, input);
        got := Buf[idx];
        if IsNan(want) then
          AssertTrue(Format('alias op %d expected NaN got %.9g', [op, got]), IsNan(got))
        else
        begin
          err := Abs(got - want) / Max(1.0, Abs(want));
          AssertTrue(Format('alias op %d got %.9g want %.9g err %.3g',
            [op, got, want, err]), err <= 1e-5);
        end;
      end;
  end;
  InitMathFunctions(GetBestCPUInstrType, False);
end;

procedure TvsmathTranscendentalTests.TestBasicOutOfPlace;
const
  cCount = 19;
  cOps = 9;
var
  S, D, Ref: TSingleVec;
  op, i: Integer;
  ps, pd, pr: PSingle;
  err: Double;
begin
  if not IsSSE3Present then
  begin
    Ignore('CPU has no SSE3 support');
    exit;
  end;
  InitMathFunctions(GetBestCPUInstrType, False);
  SetLength(S, cCount); SetLength(D, cCount); SetLength(Ref, cCount);
  for i := 0 to cCount - 1 do
    S[i] := 0.05 + i * 0.53;
  ps := @S[0]; pd := @D[0]; pr := @Ref[0];
  for op := 0 to cOps - 1 do
  begin
    for i := 0 to cCount - 1 do
    begin
      D[i] := 0;
      Ref[i] := S[i];
    end;
    case op of
      0: begin MatrixSinTo(pd, cCount * 4, ps, cCount * 4, cCount, 1); MatrixSin(pr, cCount * 4, cCount, 1); end;
      1: begin MatrixCosTo(pd, cCount * 4, ps, cCount * 4, cCount, 1); MatrixCos(pr, cCount * 4, cCount, 1); end;
      2: begin MatrixExpTo(pd, cCount * 4, ps, cCount * 4, cCount, 1); MatrixExp(pr, cCount * 4, cCount, 1); end;
      3: begin MatrixLnTo(pd, cCount * 4, ps, cCount * 4, cCount, 1); MatrixLn(pr, cCount * 4, cCount, 1); end;
      4: begin MatrixLog2To(pd, cCount * 4, ps, cCount * 4, cCount, 1); MatrixLog2(pr, cCount * 4, cCount, 1); end;
      5: begin MatrixLog10To(pd, cCount * 4, ps, cCount * 4, cCount, 1); MatrixLog10(pr, cCount * 4, cCount, 1); end;
      6: begin MatrixTanhTo(pd, cCount * 4, ps, cCount * 4, cCount, 1); MatrixTanh(pr, cCount * 4, cCount, 1); end;
      7: begin MatrixAtanTo(pd, cCount * 4, ps, cCount * 4, cCount, 1); MatrixAtan(pr, cCount * 4, cCount, 1); end;
      8: begin MatrixExp2To(pd, cCount * 4, ps, cCount * 4, cCount, 1); MatrixExp2(pr, cCount * 4, cCount, 1); end;
    end;
    for i := 0 to cCount - 1 do
    begin
      err := Abs(D[i] - Ref[i]) / Max(1.0, Abs(Ref[i]));
      AssertTrue(Format('basic to op %d[%d] got %.9g ref %.9g err %.3g',
        [op, i, D[i], Ref[i], err]), err <= 1e-5);
    end;
  end;
end;

procedure TvsmathTranscendentalTests.TestExtendedCbrtAndAsinh;
const
  cLevels: array[0..4] of TCPUInstrType = (itFPU, itSSE, itAVX, itFMA, itAVX512);
  cNames: array[0..4] of string = ('FPU', 'SSE', 'AVX', 'FMA', 'AVX512');
  cCbrt: array[0..21] of Single = (
    1.0e-44, -1.0e-44, 1.0e-40, -1.0e-40, 1.0e-38, -1.0e-38,
    1.1754944e-38, -1.1754944e-38, 1.0e-20, -1.0e-20,
    0.5, -0.5, 2.0, -2.0, 8.0, -8.0,
    1.0e10, -1.0e10, 1.0e20, -1.0e20, 3.4028234e38, -3.4028234e38);
  cAsinh: array[0..15] of Single = (
    -1.0e30, -1.0e20, -1.0e10, -100.0, -1.0, -0.5001, -0.4999,
    0.0, 0.01, 0.249, 0.251, 0.5, 1.0, 100.0, 1.0e20, 1.0e30);
var
  lev, i: Integer;
  v, want, got, err: Double;
  sg: Single;
begin
  if not IsSSE3Present then
  begin
    Ignore('CPU has no SSE3 support');
    exit;
  end;
  for lev := 0 to 4 do
  begin
    if (lev = 2) and not AVXReady then continue;
    if (lev = 3) and not FMAReady then continue;
    if (lev = 4) and not IsAVX512FullPresent then continue;
    InitMathFunctions(cLevels[lev], False);
    for i := 0 to High(cCbrt) do
    begin
      v := cCbrt[i];
      sg := cCbrt[i];
      MatrixCbrt(@sg, SizeOf(Single), 1, 1);
      got := sg;
      want := RefNewOp(11, v);
      err := Abs(got - want) / Max(Abs(want), 1e-30);
      AssertTrue(Format('%s cbrt %.9g got %.9g want %.9g rel %.3g',
        [cNames[lev], v, got, want, err]), err <= 1e-5);
    end;
    for i := 0 to High(cAsinh) do
    begin
      v := cAsinh[i];
      sg := cAsinh[i];
      MatrixAsinh(@sg, SizeOf(Single), 1, 1);
      got := sg;
      want := RefNewOp(8, v);
      err := Abs(got - want) / Max(1.0, Abs(want));
      AssertTrue(Format('%s asinh %.9g got %.9g want %.9g err %.3g',
        [cNames[lev], v, got, want, err]), err <= 1e-5);
    end;
  end;
  InitMathFunctions(GetBestCPUInstrType, False);
end;

initialization
{$IFDEF CPUX64}
  RegisterTest(TvsmathTranscendentalTests);
{$ENDIF}
end.


