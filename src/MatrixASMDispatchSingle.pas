// ###################################################################
// #### This file is part of the vsmath project - a 32-bit, single-
// #### precision (mode objfpc) fork of mrMath:
// ####   https://github.com/mikerabat/mrmath
// ####
// #### Derived from mrMath. Copyright (c) 2011, Michael R. All rights reserved.
// #### Licensed under the Apache License, Version 2.0 - see LICENSE.
// ####
// #### Modifications Copyright 2026 Eudox67.
// #### Ported from double/x64 to 32-bit single precision; converted
// #### to {$mode objfpc}. See NOTICE for details.
// ####
// #### vsmath is an independent fork and is not affiliated with,
// #### endorsed by, or supported by the mrMath project or its author.
// ###################################################################

unit MatrixASMDispatchSingle;

// CPU level dispatch for the single precision kernels.
//
//   itFPU   scalar reference code
//   itSSE   ASM...Singlex64 kernels, scalar code where a kernel is a stub
//   itAVX   AVX...Singlex64 kernels, then SSE, then scalar code
//   itFMA   FMA...Singlex64 kernels, then AVX, then SSE, then scalar
//
// Only the *UnAligned* variants are installed, so alignment is never a
// precondition. The *EvenW* variants get a row width that is a multiple of four
// and the last zero to three columns are computed in scalar code. Sum and mean
// stay scalar unless the reduction dimension is a multiple of four; min/max and
// the norm fold the uncovered columns into the kernel result.

interface

{$MODE OBJFPC}{$H+}

// CPU target macros, exactly like the kernel units.
{$I VsMath_CPU.inc}

uses
  MatrixConstSingle;

type
  TCPUInstrType = (itFPU, itSSE, itAVX, itFMA, itAVX512);

// memory

function MtxAlloc(NumBytes: NativeInt): Pointer;
function MtxAllocAlign(NumBytes: NativeInt; var mem: Pointer): Pointer; overload;
function MtxAllocAlign(width, height: NativeInt; var LineWidth: NativeInt; var Mem: Pointer): Pointer; overload;
function MtxMallocAlign(NumBytes: NativeInt; var mem: Pointer): Pointer; overload;
function MtxMallocAlign(width, height: NativeInt; var LineWidth: NativeInt; var Mem: Pointer): Pointer; overload;
procedure MtxMemInit(A: PSingle; NumBytes: NativeInt; const Value: Single);

procedure MatrixCopy(dest: PSingle; const destLineWidth: NativeInt; Src: PSingle; const srcLineWidth: NativeInt; width, height: NativeInt);
procedure MatrixInit(dest: PSingle; const destLineWidth: NativeInt; Width, Height: NativeInt; const value: Single);
procedure MatrixRowSwap(A, B: PSingle; width: NativeInt);
procedure MatrixColSwap(A, B: PSingle; const LineWidthAB: NativeInt; Height: NativeInt);

// elementwise arithmetic

procedure MatrixAdd(dest: PSingle; const destLineWidth: NativeInt; mt1, mt2: PSingle; width: NativeInt; height: NativeInt; const LineWidth1, LineWidth2: NativeInt);
procedure MatrixSub(dest: PSingle; const destLineWidth: NativeInt; mt1, mt2: PSingle; width: NativeInt; height: NativeInt; const LineWidth1, LineWidth2: NativeInt);
procedure MatrixElemMult(dest: PSingle; const destLineWidth: NativeInt; mt1, mt2: PSingle; width: NativeInt; height: NativeInt; const LineWidth1, LineWidth2: NativeInt);
procedure MatrixElemDiv(dest: PSingle; const destLineWidth: NativeInt; mt1, mt2: PSingle; width: NativeInt; height: NativeInt; const LineWidth1, LineWidth2: NativeInt);

procedure MatrixAddVec(A: PSingle; LineWidthA: NativeInt; B: PSingle; incX: NativeInt; width, Height: NativeInt; rowWise: Boolean);
procedure MatrixSubVec(A: PSingle; LineWidthA: NativeInt; B: PSingle; incX: NativeInt; width, Height: NativeInt; rowWise: Boolean);
procedure MatrixVecAdd(X: PSingle; incX: NativeInt; y: PSingle; incY: NativeInt; N: NativeInt; const alpha: Single);

procedure MatrixElemAdd(Dest: PSingle; LineWidth, Width, Height: NativeInt; const dOffset: Single);
procedure MatrixAddAndScale(Dest: PSingle; LineWidth, Width, Height: NativeInt; const dOffset, Scale: Single);
procedure MatrixScaleAndAdd(Dest: PSingle; LineWidth, Width, Height: NativeInt; const dOffset, Scale: Single);

procedure MatrixSQRT(Dest: PSingle; LineWidth: NativeInt; Width, Height: NativeInt);
procedure MatrixAbs(Dest: PSingle; LineWidth: NativeInt; Width, Height: NativeInt);

// elementwise transcendentals (in place). MatrixLn is the natural logarithm;
// MatrixLog is kept as an alias of it (C's `log`), MatrixLog2/MatrixLog10 are
// MatrixLn followed by an in-place scale.
procedure MatrixSin(Dest: PSingle; LineWidth: NativeInt; Width, Height: NativeInt);
procedure MatrixCos(Dest: PSingle; LineWidth: NativeInt; Width, Height: NativeInt);
procedure MatrixExp(Dest: PSingle; LineWidth: NativeInt; Width, Height: NativeInt);
procedure MatrixLn(Dest: PSingle; LineWidth: NativeInt; Width, Height: NativeInt);
procedure MatrixLog(Dest: PSingle; LineWidth: NativeInt; Width, Height: NativeInt);
procedure MatrixLog2(Dest: PSingle; LineWidth: NativeInt; Width, Height: NativeInt);
procedure MatrixLog10(Dest: PSingle; LineWidth: NativeInt; Width, Height: NativeInt);
procedure MatrixTanh(Dest: PSingle; LineWidth: NativeInt; Width, Height: NativeInt);
procedure MatrixAtan(Dest: PSingle; LineWidth: NativeInt; Width, Height: NativeInt);
// Both destinations hold the argument on entry and receive sin/cos of it.
procedure MatrixSinCos(SinDest, CosDest: PSingle; LineWidth: NativeInt; Width, Height: NativeInt);
// atan2(Y, X); Dest may alias Y or X.
procedure MatrixAtan2(Dest: PSingle; DestLineWidth: NativeInt;
                      Y: PSingle; YLineWidth: NativeInt;
                      X: PSingle; XLineWidth: NativeInt;
                      Width, Height: NativeInt);
procedure MatrixExp2(Dest: PSingle; LineWidth: NativeInt; Width, Height: NativeInt);
procedure MatrixExpm1(Dest: PSingle; LineWidth: NativeInt; Width, Height: NativeInt);
procedure MatrixLog1p(Dest: PSingle; LineWidth: NativeInt; Width, Height: NativeInt);
procedure MatrixTan(Dest: PSingle; LineWidth: NativeInt; Width, Height: NativeInt);
procedure MatrixAsin(Dest: PSingle; LineWidth: NativeInt; Width, Height: NativeInt);
procedure MatrixAcos(Dest: PSingle; LineWidth: NativeInt; Width, Height: NativeInt);
procedure MatrixSinh(Dest: PSingle; LineWidth: NativeInt; Width, Height: NativeInt);
procedure MatrixCosh(Dest: PSingle; LineWidth: NativeInt; Width, Height: NativeInt);
procedure MatrixAsinh(Dest: PSingle; LineWidth: NativeInt; Width, Height: NativeInt);
procedure MatrixAcosh(Dest: PSingle; LineWidth: NativeInt; Width, Height: NativeInt);
procedure MatrixAtanh(Dest: PSingle; LineWidth: NativeInt; Width, Height: NativeInt);
procedure MatrixCbrt(Dest: PSingle; LineWidth: NativeInt; Width, Height: NativeInt);

// Out-of-place variants. Src is read and Dest is written; the two may alias
// only when the line widths and starting pointers match. For the fused
// AVX/FMA kernels (Tan, Expm1, Log1p, Sinh, Cosh, Atanh, Asinh, Acosh) the
// row kernel reads Src and writes Dest directly, so no Src->Dest copy pass
// is needed. The remaining operations copy then run their in-place kernel.
procedure MatrixSinTo(Dest: PSingle; const DestLineWidth: NativeInt;
  Src: PSingle; const SrcLineWidth: NativeInt; Width, Height: NativeInt);
procedure MatrixCosTo(Dest: PSingle; const DestLineWidth: NativeInt;
  Src: PSingle; const SrcLineWidth: NativeInt; Width, Height: NativeInt);
procedure MatrixExpTo(Dest: PSingle; const DestLineWidth: NativeInt;
  Src: PSingle; const SrcLineWidth: NativeInt; Width, Height: NativeInt);
procedure MatrixLnTo(Dest: PSingle; const DestLineWidth: NativeInt;
  Src: PSingle; const SrcLineWidth: NativeInt; Width, Height: NativeInt);
procedure MatrixLogTo(Dest: PSingle; const DestLineWidth: NativeInt;
  Src: PSingle; const SrcLineWidth: NativeInt; Width, Height: NativeInt);
procedure MatrixLog2To(Dest: PSingle; const DestLineWidth: NativeInt;
  Src: PSingle; const SrcLineWidth: NativeInt; Width, Height: NativeInt);
procedure MatrixLog10To(Dest: PSingle; const DestLineWidth: NativeInt;
  Src: PSingle; const SrcLineWidth: NativeInt; Width, Height: NativeInt);
procedure MatrixTanhTo(Dest: PSingle; const DestLineWidth: NativeInt;
  Src: PSingle; const SrcLineWidth: NativeInt; Width, Height: NativeInt);
procedure MatrixAtanTo(Dest: PSingle; const DestLineWidth: NativeInt;
  Src: PSingle; const SrcLineWidth: NativeInt; Width, Height: NativeInt);
procedure MatrixExp2To(Dest: PSingle; const DestLineWidth: NativeInt;
  Src: PSingle; const SrcLineWidth: NativeInt; Width, Height: NativeInt);
procedure MatrixExpm1To(Dest: PSingle; const DestLineWidth: NativeInt;
  Src: PSingle; const SrcLineWidth: NativeInt; Width, Height: NativeInt);
procedure MatrixLog1pTo(Dest: PSingle; const DestLineWidth: NativeInt;
  Src: PSingle; const SrcLineWidth: NativeInt; Width, Height: NativeInt);
procedure MatrixTanTo(Dest: PSingle; const DestLineWidth: NativeInt;
  Src: PSingle; const SrcLineWidth: NativeInt; Width, Height: NativeInt);
procedure MatrixAsinTo(Dest: PSingle; const DestLineWidth: NativeInt;
  Src: PSingle; const SrcLineWidth: NativeInt; Width, Height: NativeInt);
procedure MatrixAcosTo(Dest: PSingle; const DestLineWidth: NativeInt;
  Src: PSingle; const SrcLineWidth: NativeInt; Width, Height: NativeInt);
procedure MatrixSinhTo(Dest: PSingle; const DestLineWidth: NativeInt;
  Src: PSingle; const SrcLineWidth: NativeInt; Width, Height: NativeInt);
procedure MatrixCoshTo(Dest: PSingle; const DestLineWidth: NativeInt;
  Src: PSingle; const SrcLineWidth: NativeInt; Width, Height: NativeInt);
procedure MatrixAsinhTo(Dest: PSingle; const DestLineWidth: NativeInt;
  Src: PSingle; const SrcLineWidth: NativeInt; Width, Height: NativeInt);
procedure MatrixAcoshTo(Dest: PSingle; const DestLineWidth: NativeInt;
  Src: PSingle; const SrcLineWidth: NativeInt; Width, Height: NativeInt);
procedure MatrixAtanhTo(Dest: PSingle; const DestLineWidth: NativeInt;
  Src: PSingle; const SrcLineWidth: NativeInt; Width, Height: NativeInt);
procedure MatrixCbrtTo(Dest: PSingle; const DestLineWidth: NativeInt;
  Src: PSingle; const SrcLineWidth: NativeInt; Width, Height: NativeInt);

// reductions

function MatrixMax(mt: PSingle; width, height: NativeInt; const LineWidth: NativeInt): Single;
function MatrixMin(mt: PSingle; width, height: NativeInt; const LineWidth: NativeInt): Single;
function MatrixAbsMax(mt: PSingle; width, height: NativeInt; const LineWidth: NativeInt): Single;
function MatrixAbsMin(mt: PSingle; width, height: NativeInt; const LineWidth: NativeInt): Single;

procedure MatrixSum(dest: PSingle; destLineWidth: NativeInt; Src: PSingle; srcLineWidth: NativeInt; width, height: NativeInt; RowWise: Boolean);
procedure MatrixMean(dest: PSingle; destLineWidth: NativeInt; Src: PSingle; srcLineWidth: NativeInt; width, height: NativeInt; RowWise: Boolean);
function MatrixElementwiseNorm2(dest: PSingle; LineWidth: NativeInt; Width, height: NativeInt; doSqrt: Boolean): Single;
procedure MatrixNormalize(dest: PSingle; destLineWidth: NativeInt; Src: PSingle; srcLineWidth: NativeInt; width, height: NativeInt; RowWise: Boolean);

// structure

procedure MatrixTranspose(dest: PSingle; const destLineWidth: NativeInt; mt: PSingle; const LineWidth: NativeInt; width, height: NativeInt);
procedure MatrixTransposeInplace(mt: PSingle; const LineWidth: NativeInt; N: NativeInt);

procedure MatrixMult(dest: PSingle; const destLineWidth: NativeInt; mt1, mt2: PSingle; width1: NativeInt; height1: NativeInt; width2: NativeInt; height2: NativeInt; const LineWidth1, LineWidth2: NativeInt);
procedure MatrixMtxVecMult(dest: PSingle; destLineWidth: NativeInt; mt1, v: PSingle; LineWidthMT, LineWidthV: NativeInt; width, height: NativeInt; alpha, beta: Single);
procedure MatrixMtxVecMultT(dest: PSingle; destLineWidth: NativeInt; mt1, v: PSingle; LineWidthMT, LineWidthV: NativeInt; width, height: NativeInt; alpha, beta: Single);
function MatrixVecDotMult(x: PSingle; incX: NativeInt; y: PSingle; incY: NativeInt; N: NativeInt): Single;
procedure MatrixRank1Update(A: PSingle; const LineWidthA: NativeInt; width, height: NativeInt; X, Y: PSingle; incX, incY: NativeInt; alpha: Single);

// rotations and geometry

procedure ApplyPlaneRotSeqRVB(width, height: NativeInt; A: PSingle; const LineWidthA: NativeInt; C, S: PConstSingleArr);
procedure ApplyPlaneRotSeqRVF(width, height: NativeInt; A: PSingle; const LineWidthA: NativeInt; C, S: PConstSingleArr);
procedure ApplyPlaneRotSeqLVB(width, height: NativeInt; A: PSingle; const LineWidthA: NativeInt; C, S: PConstSingleArr);
procedure ApplyPlaneRotSeqLVF(width, height: NativeInt; A: PSingle; const LineWidthA: NativeInt; C, S: PConstSingleArr);
procedure MatrixRotate(N: NativeInt; DX: PSingle; const LineWidthDX: NativeInt; DY: PSingle; LineWidthDY: NativeInt; const c, s: Single);

procedure MtxDistanceSqr(dist: PSingle; LineWidthDist: NativeInt; X, Y: PSingle; xLen, yLen: NativeInt);
procedure MtxDistanceAbs(dist: PSingle; LineWidthDist: NativeInt; X, Y: PSingle; xLen, yLen: NativeInt);

// CPU level selection

function GetCurCPUInstrType: TCPUInstrType;
function GetBestCPUInstrType: TCPUInstrType;

// useStrassenMult is accepted and ignored: there is no Strassen path.
procedure InitMathFunctions(instrType: TCPUInstrType; useStrassenMult: Boolean);
procedure InitSSEOptFunctions(instrType: TCPUInstrType);
procedure InitMult(useStrassenMult: Boolean);

implementation

uses
  SysUtils, Math,
{$IFDEF CPUX64}
  ASMMatrixTranscendentalOperationsSinglex64,
  AVXMatrixTranscendentalOperationsSinglex64,
  FMAMatrixTranscendentalOperationsSinglex64,
  AVX512MatrixTranscendentalOperationsSinglex64,
  ASMMoveOperationsSinglex64,
  AVXMoveOperationsSinglex64,
  ASMMatrixAddSubOperationsSinglex64,
  AVXMatrixAddSubOperationsSinglex64,
  ASMMatrixElementwiseMultOperationsSinglex64,
  AVXMatrixElementwiseMultOperationsSinglex64,
  ASMMatrixScaleOperationsSinglex64,
  AVXMatrixScaleOperationsSinglex64,
  ASMMatrixSqrtOperationsSinglex64,
  AVXMatrixSqrtOperationsSinglex64,
  ASMMatrixAbsOperationsSinglex64,
  AVXMatrixAbsOperationsSinglex64,
  ASMMatrixSumOperationsSinglex64,
  AVXMatrixSumOperationsSinglex64,
  ASMMatrixMeanOperationsSinglex64,
  AVXMatrixMeanOperationsSinglex64,
  ASMMatrixMinMaxOperationsSinglex64,
  AVXMatrixMinMaxOperationsSinglex64,
  ASMMatrixNormOperationsSinglex64,
  AVXMatrixNormOperationsSinglex64,
  ASMMatrixTransposeOperationsSinglex64,
  AVXMatrixTransposeOperationsSinglex64,
  ASMMatrixMultOperationsSinglex64,
  AVXMatrixMultOperationsSinglex64,
  FMAMatrixMultOperationsSinglex64,
  ASMMatrixVectorMultOperationsSinglex64,
  AVXMatrixVectorMultOperationsSinglex64,
  FMAMatrixVectorMultOperationsSinglex64,
  ASMMatrixRotationsSinglex64,
  AVXMatrixRotationsSinglex64,
  ASMVecDistSinglex64,
{$ENDIF}
  CPUFeaturesSingle;

type
  TMemInitKernel       = procedure(A: PSingle; NumBytes: NativeInt; Value: Single);
  TMatrixInitKernel    = procedure(dest: PSingle; const destLineWidth: NativeInt; Width, Height: NativeInt; Value: Single);
  TMatrixCopyKernel    = procedure(dest: PSingle; const destLineWidth: NativeInt; src: PSingle; const srcLineWidth: NativeInt; width, height: NativeInt);
  TRowSwapKernel       = procedure(A, B: PSingle; width: NativeInt);
  TMatrixBinaryKernel  = procedure(dest: PSingle; const destLineWidth: NativeInt; mt1, mt2: PSingle; width, height: NativeInt; const LineWidth1, LineWidth2: NativeInt);
  TMatrixVecOpKernel   = procedure(A: PSingle; LineWidthA: NativeInt; B: PSingle; incX: NativeInt; width, Height: NativeInt);
  TVecAddKernel        = procedure(X: PSingle; y: PSingle; N: NativeInt; alpha: Single);
  TVecAddNonSeqKernel  = procedure(X: PSingle; y: PSingle; N: NativeInt; incX, incY: NativeInt; alpha: Single);
  TMatrixScalarKernel  = procedure(Dest: PSingle; const LineWidth, Width, Height: NativeInt; dOffset, Scale: Single);
  TMatrixOffsetKernel  = procedure(Dest: PSingle; const LineWidth, Width, Height: NativeInt; dOffset: Single);
  TMatrixUnaryKernel   = procedure(Dest: PSingle; const LineWidth, Width, Height: NativeInt);
  TMatrixSinCosKernel  = procedure(SinDest, CosDest: PSingle; const LineWidth, Width, Height: NativeInt);
  TAtan2RowKernel      = procedure(Dest, Y, X: PSingle; Count: NativeInt);
  TUnaryRowKernel      = procedure(Dest, Src: PSingle; Count: NativeInt);
  TUnaryRowScaledKernel = procedure(Dest, Src: PSingle; Count: NativeInt; Scale: PSingle);
  TSinhCoshRowKernel   = procedure(SinhDest, CosDest, Src: PSingle; Count: NativeInt);
  TMatrixMinMaxKernel  = function(mt: PSingle; width, height: NativeInt; const LineWidth: NativeInt): Single;
  TMatrixReduceKernel  = procedure(dest: PSingle; const destLineWidth: NativeInt; Src: PSingle; const srcLineWidth: NativeInt; width, height: NativeInt);
  TNorm2Kernel         = function(dest: PSingle; const LineWidth: NativeInt; Width, height: NativeInt): Single;
  TTransposeKernel     = procedure(dest: PSingle; const destLineWidth: NativeInt; mt: PSingle; const LineWidth: NativeInt; width, height: NativeInt);
  TTransposeInplaceKernel = procedure(mt: PSingle; const LineWidth: NativeInt; N: NativeInt);
  TMatrixMultKernel    = procedure(dest: PSingle; const destLineWidth: NativeInt; mt1, mt2: PSingle; width1, height1, width2, height2: NativeInt; const LineWidth1, LineWidth2: NativeInt);
  TMatrixVecMultKernel = procedure(dest: PSingle; destLineWidth: NativeInt; mt1, v: PSingle; LineWidthMT, LineWidthV: NativeInt; width, height: NativeInt; alpha, beta: Single);
  TDotMultKernel       = function(x, y: PSingle; N: NativeInt): Single;
  TDotMultUnevenKernel = function(x, Y: PSingle; incX, incY: NativeInt; N: NativeInt): Single;
  TRank1Kernel         = procedure(A: PSingle; const LineWidthA: NativeInt; width, height: NativeInt; X, Y: PSingle; incX, incY: NativeInt; alpha: Single);
  TPlaneRotKernel      = procedure(width, height: NativeInt; A: PSingle; const LineWidthA: NativeInt; C, S: PConstSingleArr);
  TMatrixRotateKernel  = procedure(N: NativeInt; X: PSingle; const LineWidthDX: NativeInt; Y: PSingle; LineWidthDY: NativeInt; const c, s: Single);
  TDistanceKernel      = procedure(dist: PSingle; LineWidthDist: NativeInt; X, Y: PSingle; xLen, yLen: NativeInt);

var
  // kernels of the current CPU level. nil means "no kernel at this
  // level", the wrapper then takes the scalar reference path.
  gMemInit           : TMemInitKernel;
  gMatrixInit        : TMatrixInitKernel;
  gMatrixCopy        : TMatrixCopyKernel;
  gRowSwap           : TRowSwapKernel;
  gAdd, gSub         : TMatrixBinaryKernel;
  gElemMult          : TMatrixBinaryKernel;
  gElemDiv           : TMatrixBinaryKernel;
  gAddVecRow         : TMatrixVecOpKernel;
  gAddVecCol         : TMatrixVecOpKernel;
  gAddVecVecRow      : TMatrixVecOpKernel;
  gSubVecRow         : TMatrixVecOpKernel;
  gSubVecCol         : TMatrixVecOpKernel;
  gSubVecVecRow      : TMatrixVecOpKernel;
  gVecAddSeq         : TVecAddKernel;
  gVecAddNonSeq      : TVecAddNonSeqKernel;
  gElemAdd           : TMatrixOffsetKernel;
  gAddAndScale       : TMatrixScalarKernel;
  gScaleAndAdd       : TMatrixScalarKernel;
  gSqrt, gAbs        : TMatrixUnaryKernel;
  gSin, gCos         : TMatrixUnaryKernel;
  gExp, gLog, gTanh  : TMatrixUnaryKernel;
  gAtan              : TMatrixUnaryKernel;
  gSinCos            : TMatrixSinCosKernel;
  gAtan2             : TAtan2RowKernel;
  gTanRow            : TUnaryRowKernel;
  gExpm1Row          : TUnaryRowKernel;
  gLog1pRow          : TUnaryRowKernel;
  gAtanhRow          : TUnaryRowKernel;
  gAsinhRow          : TUnaryRowKernel;
  gAcoshRow          : TUnaryRowKernel;
  gSinhCoshRow       : TSinhCoshRowKernel;
  gSinRow            : TUnaryRowKernel;
  gCosRow            : TUnaryRowKernel;
  gTanhRow           : TUnaryRowKernel;
  gAtanRow           : TUnaryRowKernel;
  gCbrtRow           : TUnaryRowKernel;
  gExpRow            : TUnaryRowScaledKernel;
  gLogRow            : TUnaryRowScaledKernel;
  gTrigLane          : NativeInt;   // 8 for AVX/FMA, 4 for SSE (or the scalar path)
  gAtan2Lane         : NativeInt;
  gMax, gMin         : TMatrixMinMaxKernel;
  gAbsMax, gAbsMin   : TMatrixMinMaxKernel;
  gSumRow, gSumCol   : TMatrixReduceKernel;
  gMeanRow, gMeanCol : TMatrixReduceKernel;
  gNorm2             : TNorm2Kernel;
  gNormalizeRow      : TMatrixReduceKernel;
  gNormalizeCol      : TMatrixReduceKernel;
  gTranspose         : TTransposeKernel;
  gTransposeInplace  : TTransposeInplaceKernel;
  gMult              : TMatrixMultKernel;
  gMtxVecMult        : TMatrixVecMultKernel;
  gMtxVecMultT       : TMatrixVecMultKernel;
  gDotMultAligned    : TDotMultKernel;
  gDotMultUnAligned  : TDotMultKernel;
  gDotMultUneven     : TDotMultUnevenKernel;
  gRank1Seq          : TRank1Kernel;
  gRank1SeqAligned   : TRank1Kernel;
  gRank1NonSeq       : TRank1Kernel;
  gRotRVB, gRotRVF   : TPlaneRotKernel;
  gRotLVB, gRotLVF   : TPlaneRotKernel;
  gMatrixRotate      : TMatrixRotateKernel;
  gDistSqr, gDistAbs : TDistanceKernel;

  curUsedCPUInstrSet  : TCPUInstrType = itFPU;
  curUsedStrassenMult : Boolean = False;

// Scalar reference implementations: they define the semantics the kernels are
// tested against, and serve as the fallback whenever the current CPU level has
// no working kernel for an operation.

procedure RefMatrixCopy(dest: PSingle; const destLineWidth: NativeInt; src: PSingle; const srcLineWidth: NativeInt; width, height: NativeInt);
var x, y: NativeInt;
begin
  for y := 0 to height - 1 do
    for x := 0 to width - 1 do
      dest[x + (y*destLineWidth) div sizeof(Single)] := src[x + (y*srcLineWidth) div sizeof(Single)];
end;

procedure RefMatrixInit(dest: PSingle; const destLineWidth: NativeInt; Width, Height: NativeInt; const value: Single);
var x, y: NativeInt;
begin
  for y := 0 to Height - 1 do
    for x := 0 to Width - 1 do
      dest[x + (y*destLineWidth) div sizeof(Single)] := value;
end;

procedure RefRowSwap(A, B: PSingle; width: NativeInt);
var x: NativeInt; tmp: Single;
begin
  for x := 0 to width - 1 do
  begin
    tmp := A[x];
    A[x] := B[x];
    B[x] := tmp;
  end;
end;

procedure RefBinary(dest: PSingle; const destLineWidth: NativeInt; mt1, mt2: PSingle; width, height: NativeInt; const LineWidth1, LineWidth2: NativeInt; op: Byte);
var x, y: NativeInt; i1, i2, id: NativeInt;
begin
  for y := 0 to height - 1 do
  begin
    i1 := (y*LineWidth1) div sizeof(Single);
    i2 := (y*LineWidth2) div sizeof(Single);
    id := (y*destLineWidth) div sizeof(Single);
    for x := 0 to width - 1 do
    begin
      case op of
        0: dest[x+id] := mt1[x+i1] + mt2[x+i2];
        1: dest[x+id] := mt1[x+i1] - mt2[x+i2];
        2: dest[x+id] := mt1[x+i1] * mt2[x+i2];
      else
        dest[x+id] := mt1[x+i1] / mt2[x+i2];
      end;
    end;
  end;
end;

// A := A +/- B, where B is either a row vector (applied to every row)
// or a column vector (applied to every column). add = True for +.
procedure RefMatrixVecOp(A: PSingle; LineWidthA: NativeInt; B: PSingle; incB: NativeInt; width, Height: NativeInt; rowWise: Boolean; add: Boolean);
var x, y: NativeInt; ia, ib: NativeInt;
begin
  for y := 0 to Height - 1 do
  begin
    ia := (y*LineWidthA) div sizeof(Single);
    for x := 0 to width - 1 do
    begin
      if rowWise then ib := (x*incB) div sizeof(Single)
      else ib := (y*incB) div sizeof(Single);
      if add then A[x+ia] := A[x+ia] + B[ib]
      else A[x+ia] := A[x+ia] - B[ib];
    end;
  end;
end;

// X := X + alpha * Y
procedure RefVecAdd(X: PSingle; incX: NativeInt; y: PSingle; incY: NativeInt; N: NativeInt; const alpha: Single);
var i, ix, iy: NativeInt;
begin
  for i := 0 to N - 1 do
  begin
    ix := (i*incX) div sizeof(Single);
    iy := (i*incY) div sizeof(Single);
    X[ix] := X[ix] + alpha * y[iy];
  end;
end;

procedure RefElemAdd(Dest: PSingle; LineWidth, Width, Height: NativeInt; const dOffset: Single);
var x, y, id: NativeInt;
begin
  for y := 0 to Height - 1 do
  begin
    id := (y*LineWidth) div sizeof(Single);
    for x := 0 to Width - 1 do
      Dest[x+id] := Dest[x+id] + dOffset;
  end;
end;

// Dest := (Dest + dOffset) * Scale
procedure RefAddAndScale(Dest: PSingle; LineWidth, Width, Height: NativeInt; const dOffset, Scale: Single);
var x, y, id: NativeInt;
begin
  for y := 0 to Height - 1 do
  begin
    id := (y*LineWidth) div sizeof(Single);
    for x := 0 to Width - 1 do
      Dest[x+id] := (Dest[x+id] + dOffset) * Scale;
  end;
end;

// Dest := Dest * Scale + dOffset
procedure RefScaleAndAdd(Dest: PSingle; LineWidth, Width, Height: NativeInt; const dOffset, Scale: Single);
var x, y, id: NativeInt;
begin
  for y := 0 to Height - 1 do
  begin
    id := (y*LineWidth) div sizeof(Single);
    for x := 0 to Width - 1 do
      Dest[x+id] := Dest[x+id] * Scale + dOffset;
  end;
end;

// The Math unit's NaN constant is a *signaling* NaN: comparing it raises under
// FPC's unmasked exceptions, so NaN is detected from the bit pattern before any
// float operation in the scalar reference.
function SingleIsNan(const v: Single): Boolean;
var Bits: LongWord;
begin
  Bits := PLongWord(@v)^ and $7FFFFFFF;
  Result := Bits > $7F800000;
end;

// atan2 reference for the itFPU path and the column tail. NaN is detected from
// the bit patterns for the same reason as in RefScalarOp.
function RefAtan2(const y, x: Single): Single;
begin
  if SingleIsNan(y) or SingleIsNan(x) then
    Result := NaN
  else
    Result := ArcTan2(y, x);
end;

// 0 = sqrt, 1 = abs, 2 = sin, 3 = cos, 4 = exp, 5 = ln, 6 = tanh,
// 7 = atan, 8 = exp2, 9 = expm1, 10 = log1p, 11 = tan, 12 = asin,
// 13 = acos, 14 = sinh, 15 = cosh, 16 = asinh, 17 = acosh,
// 18 = atanh, 19 = cbrt.
// The transcendental cases evaluate in Double: this is the itFPU reference and
// the column tail of the vector kernels, not a hot loop. The special values are
// handled explicitly because FPC runs with the FP exceptions unmasked: a raw
// Ln(0), Ln(-1) or Exp(NaN) raises instead of returning -Inf/NaN.
function RefScalarOp(const v: Single; op: Byte): Single;
var ax, t, dv: Double;
begin
  if SingleIsNan(v) then
  begin
    Result := NaN;
    exit;
  end;

  Result := 0;
  dv := v;
  case op of
    0: if dv < 0 then Result := NaN
       else Result := Sqrt(dv);
    1: Result := Abs(v);
    2: if IsInfinite(dv) then Result := NaN
       else Result := Sin(dv);
    3: if IsInfinite(dv) then Result := NaN
       else Result := Cos(dv);
    4: if dv >= Double(cTrigExpOver) then Result := Infinity
       else if dv <= Double(cTrigExpUnder) then Result := 0
       else Result := Exp(dv);
    5: if dv > 0 then
       begin
         if IsInfinite(dv) then Result := Infinity
         else Result := Ln(dv);
       end
       else if dv = 0 then Result := NegInfinity
       else Result := NaN;
    6: begin
         // 1 - 2/(exp(2*|x|) + 1) avoids the cancellation and the overflow of
         // the naive (exp(2x)-1)/(exp(2x)+1) form.
         ax := Abs(dv);
         if ax > 40.0 then t := 1.0
         else t := 1.0 - 2.0 / (Exp(2.0 * ax) + 1.0);
         if dv < 0 then t := -t;
         Result := t;
       end;
    7: Result := ArcTan(dv);
    8: if dv * Ln(2.0) >= Double(cTrigExpOver) then Result := Infinity
       else if dv * Ln(2.0) <= Double(cTrigExpUnder) then Result := 0
       else Result := Exp(dv * Ln(2.0));
    9: if dv >= Double(cTrigExpOver) then Result := Infinity
       else if dv <= Double(cTrigExpUnder) then Result := -1.0
       else Result := ExpM1(dv);
    10: begin
          if IsInfinite(dv) then
          begin
            if dv > 0 then Result := Infinity else Result := NaN;
          end
          else if dv = -1.0 then Result := NegInfinity
          else if dv < -1.0 then Result := NaN
          else Result := LnXP1(dv);
        end;
    11: if IsInfinite(dv) then Result := NaN
        else Result := Sin(dv) / Cos(dv);
    12: if (dv < -1.0) or (dv > 1.0) then Result := NaN
        else if dv = 1.0 then Result := Pi / 2.0
        else if dv = -1.0 then Result := -Pi / 2.0
        else Result := ArcSin(dv);
    13: if (dv < -1.0) or (dv > 1.0) then Result := NaN
        else if dv = 1.0 then Result := 0.0
        else if dv = -1.0 then Result := Pi
        else Result := ArcCos(dv);
    14: if dv > 89.4 then Result := Infinity
        else if dv < -89.4 then Result := NegInfinity
        else Result := Sinh(dv);
    15: begin
          ax := Abs(dv);
          if ax > 89.4 then Result := Infinity
          else Result := Cosh(dv);
        end;
    16: if IsInfinite(dv) then Result := dv
        else Result := ArcSinH(dv);
    17: if dv < 1.0 then Result := NaN
        else if dv = 1.0 then Result := 0.0
        else if IsInfinite(dv) then Result := Infinity
        else Result := ArcCosH(dv);
    18: if (dv < -1.0) or (dv > 1.0) then Result := NaN
        else if dv = 1.0 then Result := Infinity
        else if dv = -1.0 then Result := NegInfinity
        else Result := ArcTanH(dv);
    19: begin
          if dv = 0.0 then Result := v
          else if IsInfinite(dv) then Result := dv
          else if dv < 0.0 then Result := -Exp(Ln(-dv) / 3.0)
          else Result := Exp(Ln(dv) / 3.0);
        end;
  else
    Result := NaN;
  end;
end;

procedure RefUnary(Dest: PSingle; LineWidth, Width, Height: NativeInt; op: Byte);
var x, y, id: NativeInt;
begin
  for y := 0 to Height - 1 do
  begin
    id := (y*LineWidth) div sizeof(Single);
    for x := 0 to Width - 1 do
      Dest[x+id] := RefScalarOp(Dest[x+id], op);
  end;
end;

// op: 0 = max, 1 = min. The absolute variants fold |value| instead.
function RefMinMax(mt: PSingle; width, height: NativeInt; const LineWidth: NativeInt; op, absMode: Byte): Single;
var x, y, id: NativeInt; v: Single;
begin
  Result := 0;
  if (width <= 0) or (height <= 0) then exit;

  for y := 0 to height - 1 do
  begin
    id := (y*LineWidth) div sizeof(Single);
    for x := 0 to width - 1 do
    begin
      v := mt[x+id];
      if absMode = 1 then v := Abs(v);
      if (x = 0) and (y = 0) then Result := v
      else if op = 0 then
      begin
        if v > Result then Result := v;
      end
      else if v < Result then Result := v;
    end;
  end;
end;

// op: 0 = sum, 1 = mean. RowWise reduces every row (dest gets one element
// per row), otherwise every column.
procedure RefSumMean(dest: PSingle; destLineWidth: NativeInt; Src: PSingle; srcLineWidth: NativeInt; width, height: NativeInt; RowWise: Boolean; mean: Boolean);
var x, y, isrc, idst: NativeInt; s: Single;
begin
  if RowWise then
  begin
    for y := 0 to height - 1 do
    begin
      isrc := (y*srcLineWidth) div sizeof(Single);
      idst := (y*destLineWidth) div sizeof(Single);
      s := 0;
      for x := 0 to width - 1 do s := s + Src[x+isrc];
      if mean then s := s / width;
      dest[idst] := s;
    end;
  end
  else
  begin
    for x := 0 to width - 1 do
    begin
      s := 0;
      for y := 0 to height - 1 do
        s := s + Src[x + (y*srcLineWidth) div sizeof(Single)];
      if mean then s := s / height;
      dest[(x*destLineWidth) div sizeof(Single)] := s;
    end;
  end;
end;

function RefNorm2(dest: PSingle; LineWidth: NativeInt; Width, height: NativeInt; doSqrt: Boolean): Single;
var x, y, id: NativeInt;
begin
  Result := 0;
  for y := 0 to height - 1 do
  begin
    id := (y*LineWidth) div sizeof(Single);
    for x := 0 to Width - 1 do
      Result := Result + Sqr(dest[x+id]);
  end;
  if doSqrt then Result := Sqrt(Result);
end;

// every row (or column) is divided by its own L2 norm
procedure RefNormalize(dest: PSingle; destLineWidth: NativeInt; Src: PSingle; srcLineWidth: NativeInt; width, height: NativeInt; RowWise: Boolean);
var x, y, isrc, idst: NativeInt; n: Single;
begin
  if RowWise then
  begin
    for y := 0 to height - 1 do
    begin
      isrc := (y*srcLineWidth) div sizeof(Single);
      idst := (y*destLineWidth) div sizeof(Single);
      n := 0;
      for x := 0 to width - 1 do n := n + Sqr(Src[x+isrc]);
      n := Sqrt(n);
      for x := 0 to width - 1 do
        if n <> 0 then dest[x+idst] := Src[x+isrc] / n
        else dest[x+idst] := 0;
    end;
  end
  else
  begin
    for x := 0 to width - 1 do
    begin
      n := 0;
      for y := 0 to height - 1 do
        n := n + Sqr(Src[x + (y*srcLineWidth) div sizeof(Single)]);
      n := Sqrt(n);
      for y := 0 to height - 1 do
      begin
        isrc := (y*srcLineWidth) div sizeof(Single);
        idst := (y*destLineWidth) div sizeof(Single);
        if n <> 0 then dest[x+idst] := Src[x+isrc] / n
        else dest[x+idst] := 0;
      end;
    end;
  end;
end;

procedure RefTranspose(dest: PSingle; const destLineWidth: NativeInt; mt: PSingle; const LineWidth: NativeInt; width, height: NativeInt);
var x, y: NativeInt;
begin
  for y := 0 to height - 1 do
    for x := 0 to width - 1 do
      dest[y + (x*destLineWidth) div sizeof(Single)] := mt[x + (y*LineWidth) div sizeof(Single)];
end;

procedure RefTransposeInplace(mt: PSingle; const LineWidth: NativeInt; N: NativeInt);
var x, y: NativeInt; tmp: Single;
begin
  for y := 0 to N - 1 do
    for x := y + 1 to N - 1 do
    begin
      tmp := mt[x + (y*LineWidth) div sizeof(Single)];
      mt[x + (y*LineWidth) div sizeof(Single)] := mt[y + (x*LineWidth) div sizeof(Single)];
      mt[y + (x*LineWidth) div sizeof(Single)] := tmp;
    end;
end;

procedure RefMult(dest: PSingle; const destLineWidth: NativeInt; mt1, mt2: PSingle; width1, height1, width2, height2: NativeInt; const LineWidth1, LineWidth2: NativeInt);
var x, y, k, i1, i2, id: NativeInt; s: Single;
begin
  for y := 0 to height1 - 1 do
  begin
    i1 := (y*LineWidth1) div sizeof(Single);
    id := (y*destLineWidth) div sizeof(Single);
    for x := 0 to width2 - 1 do
    begin
      s := 0;
      i2 := x;
      for k := 0 to width1 - 1 do
      begin
        s := s + mt1[k+i1] * mt2[i2];
        inc(i2, LineWidth2 div sizeof(Single));
      end;
      dest[x+id] := s;
    end;
  end;
end;

procedure RefMtxVecMult(dest: PSingle; destLineWidth: NativeInt; mt1, v: PSingle; LineWidthMT, LineWidthV: NativeInt; width, height: NativeInt; alpha, beta: Single);
var x, y, i1, iv, id: NativeInt; s: Single;
begin
  for y := 0 to height - 1 do
  begin
    i1 := (y*LineWidthMT) div sizeof(Single);
    id := (y*destLineWidth) div sizeof(Single);
    s := 0;
    iv := 0;
    for x := 0 to width - 1 do
    begin
      s := s + mt1[x+i1] * v[iv];
      inc(iv, LineWidthV div sizeof(Single));
    end;
    dest[id] := alpha * s + beta * dest[id];
  end;
end;

// transposed product: mt1 is height rows of width elements, v holds height
// elements and dest holds width elements, so dest = beta*dest + alpha*mt1^T*v
procedure RefMtxVecMultT(dest: PSingle; destLineWidth: NativeInt; mt1, v: PSingle; LineWidthMT, LineWidthV: NativeInt; width, height: NativeInt; alpha, beta: Single);
var col, row: NativeInt; s: Single; pd: PSingle;
begin
  for col := 0 to width - 1 do
  begin
    s := 0;
    for row := 0 to height - 1 do
      s := s + PSingle(PByte(mt1) + row*LineWidthMT + col*sizeof(Single))^
                * PSingle(PByte(v) + row*LineWidthV)^;

    pd := PSingle(PByte(dest) + col*destLineWidth);
    pd^ := alpha * s + beta * pd^;
  end;
end;

function RefDotMult(x: PSingle; incX: NativeInt; y: PSingle; incY: NativeInt; N: NativeInt): Single;
var i, ix, iy: NativeInt;
begin
  Result := 0;
  ix := 0;
  iy := 0;
  for i := 0 to N - 1 do
  begin
    Result := Result + x[ix] * y[iy];
    inc(ix, incX div sizeof(Single));
    inc(iy, incY div sizeof(Single));
  end;
end;

procedure RefRank1(A: PSingle; const LineWidthA: NativeInt; width, height: NativeInt; X, Y: PSingle; incX, incY: NativeInt; alpha: Single);
var col, row, ia, ix, iy: NativeInt;
begin
  for row := 0 to height - 1 do
  begin
    ia := (row*LineWidthA) div sizeof(Single);
    ix := (row*incX) div sizeof(Single);
    for col := 0 to width - 1 do
    begin
      iy := (col*incY) div sizeof(Single);
      A[col+ia] := A[col+ia] + alpha * X[ix] * Y[iy];
    end;
  end;
end;

procedure RefDistance(dist: PSingle; LineWidthDist: NativeInt; X, Y: PSingle; xLen, yLen: NativeInt; absMode: Boolean);
var i, j, id: NativeInt; d: Single;
begin
  for i := 0 to xLen - 1 do
  begin
    id := (i*LineWidthDist) div sizeof(Single);
    for j := 0 to yLen - 1 do
    begin
      d := X[i] - Y[j];
      if absMode then dist[j+id] := Abs(d)
      else dist[j+id] := Sqr(d);
    end;
  end;
end;

// kernel table

procedure ClearKernels;
begin
  gMemInit := nil;
  gMatrixInit := nil;
  gMatrixCopy := nil;
  gRowSwap := nil;
  gAdd := nil;
  gSub := nil;
  gElemMult := nil;
  gElemDiv := nil;
  gAddVecRow := nil;
  gAddVecCol := nil;
  gAddVecVecRow := nil;
  gSubVecRow := nil;
  gSubVecCol := nil;
  gSubVecVecRow := nil;
  gVecAddSeq := nil;
  gVecAddNonSeq := nil;
  gElemAdd := nil;
  gAddAndScale := nil;
  gScaleAndAdd := nil;
  gSqrt := nil;
  gAbs := nil;
  gSin := nil;
  gCos := nil;
  gExp := nil;
  gLog := nil;
  gTanh := nil;
  gAtan := nil;
  gSinCos := nil;
  gAtan2 := nil;
  gTanRow := nil;
  gExpm1Row := nil;
  gLog1pRow := nil;
  gAtanhRow := nil;
  gAsinhRow := nil;
  gAcoshRow := nil;
  gSinhCoshRow := nil;
  gSinRow := nil;
  gCosRow := nil;
  gTanhRow := nil;
  gAtanRow := nil;
  gCbrtRow := nil;
  gExpRow := nil;
  gLogRow := nil;
  gTrigLane := 4;
  gAtan2Lane := 4;
  gMax := nil;
  gMin := nil;
  gAbsMax := nil;
  gAbsMin := nil;
  gSumRow := nil;
  gSumCol := nil;
  gMeanRow := nil;
  gMeanCol := nil;
  gNorm2 := nil;
  gNormalizeRow := nil;
  gNormalizeCol := nil;
  gTranspose := nil;
  gTransposeInplace := nil;
  gMult := nil;
  gMtxVecMult := nil;
  gMtxVecMultT := nil;
  gDotMultAligned := nil;
  gDotMultUnAligned := nil;
  gDotMultUneven := nil;
  gRank1Seq := nil;
  gRank1SeqAligned := nil;
  gRank1NonSeq := nil;
  gRotRVB := nil;
  gRotRVF := nil;
  gRotLVB := nil;
  gRotLVF := nil;
  gMatrixRotate := nil;
  gDistSqr := nil;
  gDistAbs := nil;
end;

{$IFDEF CPUX64}
{ The SSE matrix*vector kernels come in three flavours and only two of them
  cover a width class: ASMMatrixVectMultEvenUnAlignedVAligned handles
  width and 3 = 0, ASMMatrixVectMultOddUnAlignedVAligned handles
  width and 3 = 1 (its block loop consumes width - 1 elements four at a time
  and adds the last one scalar), and the plain ASMMatrixVectMult covers the
  rest. Picking here keeps that precondition out of every caller.

  The matrix rows are only assumed to be Single aligned, so both SIMD arms use
  the *UnAligned* variants: they load the matrix with movups. This is what
  makes the kernel usable on a matrix whose line width is not a multiple of
  16 bytes, which is the normal case for a sub matrix. }
procedure SSEMtxVecMult(dest: PSingle; destLineWidth: NativeInt;
  mt1, v: PSingle; LineWidthMT, LineWidthV: NativeInt;
  width, height: NativeInt; alpha, beta: Single);
begin
  case width and 3 of
    0: ASMMatrixVectMultEvenUnAlignedVAligned(dest, destLineWidth, mt1, v,
         LineWidthMT, LineWidthV, width, height, alpha, beta);
    1: ASMMatrixVectMultOddUnAlignedVAligned(dest, destLineWidth, mt1, v,
         LineWidthMT, LineWidthV, width, height, alpha, beta);
  else
    ASMMatrixVectMult(dest, destLineWidth, mt1, v,
      LineWidthMT, LineWidthV, width, height, alpha, beta);
  end;
end;

procedure SelectSSE;
begin
  ClearKernels;

  gMemInit          := @ASMInitMemAligned;
  gMatrixInit       := @ASMMatrixInitUnAligned;
  gMatrixCopy       := @ASMMatrixCopyUnAlignedEvenW;
  gRowSwap          := @ASMRowSwapUnAlignedEvenW;

  gAdd              := @ASMMatrixAddUnAlignedEvenW;
  gSub              := @ASMMatrixSubUnAlignedEvenW;
  gElemMult         := @ASMMatrixElemMultUnAlignedEvenW;
  gElemDiv          := @ASMMatrixElemDivUnAlignedEvenW;

  gAddVecRow        := @ASMMatrixAddVecUnalignedRow;
  gAddVecCol        := @ASMMatrixAddVecUnalignedCol;
  gAddVecVecRow     := @ASMMatrixAddVecUnalignedVecRow;
  gSubVecRow        := @ASMMatrixSubVecUnalignedRow;
  gSubVecCol        := @ASMMatrixSubVecUnalignedCol;
  gSubVecVecRow     := @ASMMatrixSubVecUnalignedVecRow;
  gVecAddSeq        := @ASMVecAddUnAlignedSeq;
  gVecAddNonSeq     := @ASMVecAddNonSeq;

  gElemAdd          := @ASMMatrixElemAddUnAlignedEvenW;
  gAddAndScale      := @ASMMatrixAddScaleUnAlignedEvenW;
  gScaleAndAdd      := @ASMMatrixScaleAddUnAlignedEvenW;

  gSqrt             := @ASMMatrixSQRTUnAlignedEvenW;
  gAbs              := @ASMMatrixAbsUnAlignedEvenW;

  gSin              := @ASMMatrixSinUnAligned;
  gCos              := @ASMMatrixCosUnAligned;
  gSinCos           := @ASMMatrixSinCosUnAligned;
  gExp              := @ASMMatrixExpUnAligned;
  gLog              := @ASMMatrixLogUnAligned;
  gTanh             := @ASMMatrixTanhUnAligned;
  gAtan             := @ASMMatrixAtanUnAligned;
  gAtan2            := @ASMVecAtan2;
  gTrigLane         := 4;
  gAtan2Lane        := 4;

  gMax              := @ASMMatrixMaxUnAlignedEvenW;
  gMin              := @ASMMatrixMinUnAlignedEvenW;
  gAbsMax           := @ASMMatrixAbsMaxUnAlignedEvenW;
  gAbsMin           := @ASMMatrixAbsMinUnAlignedEvenW;

  // the SSE sum/mean/norm2 and normalize kernels carry their own tail handling,
  // so no parity or alignment precondition is left
  gSumRow           := @ASMMatrixSumRowUnAlignedEvenW;
  gSumCol           := @ASMMatrixSumColumnUnAlignedEvenW;
  gMeanRow          := @ASMMatrixMeanRowUnAlignedEvenW;
  gMeanCol          := @ASMMatrixMeanColumnUnAlignedEvenW;
  gNorm2            := @ASMMatrixElementwiseNorm2UnAlignedEvenW;
  gNormalizeRow     := @ASMMatrixNormalizeRowUnAlignedEvenW;
  gNormalizeCol     := @ASMMatrixNormalizeColumnUnAlignedEvenW;

  gTranspose        := @ASMMatrixTransposeUnAlignedEvenWEvenH;
  gTransposeInplace := @ASMMatrixTransposeInplace;

  gMult             := @ASMMatrixMultUnAlignedEvenW1EvenW2;
  gMtxVecMult       := @SSEMtxVecMult;
  // unaligned loads, dest used as the accumulator; a destination that is not
  // contiguous falls back to the scalar column loop inside the kernel
  gMtxVecMultT      := @ASMMatrixVectMultT;
  gDotMultAligned   := @ASMMatrixVecDotMultAligned;
  gDotMultUnAligned := @ASMMatrixVecDotMultUnAligned;
  gDotMultUneven    := @ASMMatrixVecDotMultUneven;
  gRank1Seq         := @ASMRank1UpdateSeq;
  gRank1SeqAligned  := @ASMRank1UpdateSeqAligned;
  gRank1NonSeq      := @ASMRank1UpdateNonSeq;

  gRotRVB           := @ASMApplyPlaneRotSeqRVB;
  gRotRVF           := @ASMApplyPlaneRotSeqRVF;
  gRotLVB           := @ASMApplyPlaneRotSeqLVB;
  gRotLVF           := @ASMApplyPlaneRotSeqLVF;
  gMatrixRotate     := @ASMMatrixRotate;

  gDistSqr          := @ASMMtxDistanceSqr;
  gDistAbs          := @ASMMtxDistanceAbs;
end;

procedure SelectAVX;
begin
  SelectSSE;

  gMemInit          := @AVXInitMemAligned;
  gMatrixInit       := @AVXMatrixInitUnAligned;
  gMatrixCopy       := @AVXMatrixCopyUnAligned;
  gRowSwap          := @AVXRowSwapUnAligned;

  gAdd              := @AVXMatrixAddUnAligned;
  gSub              := @AVXMatrixSubUnAligned;
  gElemMult         := @AVXMatrixElemMultUnAligned;
  gElemDiv          := @AVXMatrixElemDivUnAligned;

  gAddVecRow        := @AVXMatrixAddVecUnalignedRow;
  gAddVecCol        := @AVXMatrixAddVecUnalignedCol;
  gAddVecVecRow     := @AVXMatrixAddVecUnalignedVecRow;
  gSubVecRow        := @AVXMatrixSubVecUnalignedRow;
  gSubVecCol        := @AVXMatrixSubVecUnalignedCol;
  gSubVecVecRow     := @AVXMatrixSubVecUnalignedVecRow;

  gElemAdd          := @AVXMatrixAddUnAlignedEvenW;
  gAddAndScale      := @AVXMatrixAddscaleUnAlignedEvenW;
  gScaleAndAdd      := @AVXMatrixScaleAddUnAlignedEvenW;

  gSqrt             := @AVXMatrixSQRTUnAligned;
  gAbs              := @AVXMatrixAbsUnAligned;

  gSin              := @AVXMatrixSinUnAligned;
  gCos              := @AVXMatrixCosUnAligned;
  gSinCos           := @AVXMatrixSinCosUnAligned;
  gExp              := @AVXMatrixExpUnAligned;
  gLog              := @AVXMatrixLogUnAligned;
  gTanh             := @AVXMatrixTanhUnAligned;
  gAtan             := @AVXMatrixAtanUnAligned;
  gAtan2            := @AVXVecAtan2;
  gTanRow           := @AVXMatrixTanRow;
  gExpm1Row         := @AVXMatrixExpm1Row;
  gLog1pRow         := @AVXMatrixLog1pRow;
  gAtanhRow         := @AVXMatrixAtanhRow;
  gAsinhRow         := @AVXMatrixAsinhRow;
  gAcoshRow         := @AVXMatrixAcoshRow;
  gSinhCoshRow      := @AVXMatrixSinhCoshRow;
  gSinRow           := @AVXMatrixSinRow;
  gCosRow           := @AVXMatrixCosRow;
  gTanhRow          := @AVXMatrixTanhRow;
  gAtanRow          := @AVXMatrixAtanRow;
  gCbrtRow          := @AVXMatrixCbrtRow;
  gExpRow           := @AVXMatrixExpScaledRow;
  gLogRow           := @AVXMatrixLogScaledRow;
  gTrigLane         := 8;
  gAtan2Lane        := 8;

  gMax              := @AVXMatrixMaxUnAligned;
  gMin              := @AVXMatrixMinUnAligned;

  gSumRow           := @AVXMatrixSumRowUnAligned;
  gSumCol           := @AVXMatrixSumColumnUnAligned;
  gMeanRow          := @AVXMatrixMeanRowUnAligned;
  gMeanCol          := @AVXMatrixMeanColumnUnAligned;
  gNorm2            := @AVXMatrixElementwiseNorm2UnAligned;
  gNormalizeRow     := @AVXMatrixNormalizeRowUnAligned;
  gNormalizeCol     := @AVXMatrixNormalizeColumnUnAligned;

  gTranspose        := @AVXMatrixTransposeUnaligned;
  gTransposeInplace := @AVXMatrixTransposeInplace;

  gMult             := @AVXMatrixMultUnAligned;
  gMtxVecMult       := @AVXMatrixVectMultUnAlignedVAligned;
  gMtxVecMultT      := @AVXMatrixVectMultT;
  gDotMultAligned   := @AVXMatrixVecDotMultAligned;
  gDotMultUnAligned := @AVXMatrixVecDotMultUnAligned;
  gDotMultUneven    := @AVXMatrixVecDotMultUneven;
  // SeqAligned forwards to Seq rather than risking an alignment fault for a saving
  // no AVX core pays; the strided twin is a plain scalar loop because a stride
  // leaves nothing to vectorise.
  gRank1Seq         := @AVXRank1UpdateSeq;
  gRank1SeqAligned  := @AVXRank1UpdateSeqAligned;
  gRank1NonSeq      := @AVXRank1UpdateNonSeq;

  gRotRVB           := @AVXApplyPlaneRotSeqRVB;
  gRotRVF           := @AVXApplyPlaneRotSeqRVF;
  gRotLVB           := @AVXApplyPlaneRotSeqLVB;
  gRotLVF           := @AVXApplyPlaneRotSeqLVF;
  gMatrixRotate     := @AVXMatrixRotate;

  // no AVX kernel exists for the pairwise distance matrix -> stays on SSE
end;

procedure SelectFMA;
begin
  SelectAVX;

  // FMA kernels exist for the plain matrix multiplication and for the
  // elementwise transcendentals; the AVX twins serve everything else.
  gMult := @FMAMatrixMultUnAligned;

  gSin  := @FMAMatrixSinUnAligned;
  gCos  := @FMAMatrixCosUnAligned;
  gSinCos := @FMAMatrixSinCosUnAligned;
  gExp  := @FMAMatrixExpUnAligned;
  gLog  := @FMAMatrixLogUnAligned;
  gTanh := @FMAMatrixTanhUnAligned;
  gAtan := @FMAMatrixAtanUnAligned;
  gAtan2 := @FMAVecAtan2;
  // gTrigLane / gAtan2Lane stay 8.

  // FMA out-of-place row kernels (used by the *To API and fused exp2/log2/log10)
  gSinRow  := @FMAMatrixSinRow;
  gCosRow  := @FMAMatrixCosRow;
  gExpRow  := @FMAMatrixExpScaledRow;
  gLogRow  := @FMAMatrixLogScaledRow;
  gTanhRow := @FMAMatrixTanhRow;
  gAtanRow := @FMAMatrixAtanRow;
  gTanRow  := @FMAMatrixTanRow;
  gAsinhRow := @FMAMatrixAsinhRow;
  gSinhCoshRow := @FMAMatrixSinhCoshRow;
  gExpm1Row := @FMAMatrixExpm1Row;
  gLog1pRow := @FMAMatrixLog1pRow;
end;
{$ENDIF}

procedure SelectAVX512;
begin
  SelectFMA;

  gSinRow  := @AVX512MatrixSinRow;
  gCosRow  := @AVX512MatrixCosRow;
  gExpRow  := @AVX512MatrixExpScaledRow;
  gLogRow  := @AVX512MatrixLogScaledRow;
  gTanhRow := @AVX512MatrixTanhRow;
  gAtanRow := @AVX512MatrixAtanRow;
  gTanRow  := @AVX512MatrixTanRow;
  gCbrtRow := @AVX512MatrixCbrtRow;
  gSinhCoshRow := @AVX512MatrixSinhCoshRow;
  gAsinhRow := @AVX512MatrixAsinhRow;
  gExpm1Row := @AVX512MatrixExpm1Row;
  gLog1pRow := @AVX512MatrixLog1pRow;
  // expm1/log1p/atanh/acosh fall back to their FMA row kernels, which
  // accept the 16-lane bulk width (the loop steps by 8).
  gTrigLane := 16;
end;

procedure SelectKernels(instrType: TCPUInstrType);
begin
  ClearKernels;
{$IFDEF CPUX64}
  case instrType of
    itSSE: SelectSSE;
    itAVX: SelectAVX;
    itFMA: SelectFMA;
    itAVX512: SelectAVX512;
  end;
{$ENDIF}
  curUsedCPUInstrSet := instrType;
end;

// CPU level inspection / selection

function GetBestCPUInstrType: TCPUInstrType;
begin
  if IsAVXPresent and IsFMAPresent and IsAVX512FullPresent then Result := itAVX512
  else if IsAVXPresent and IsFMAPresent then Result := itFMA
  else if IsAVXPresent then Result := itAVX
  else if IsSSE3Present then Result := itSSE
  else Result := itFPU;
end;

function GetCurCPUInstrType: TCPUInstrType;
begin
  Result := curUsedCPUInstrSet;
end;

procedure InitMathFunctions(instrType: TCPUInstrType; useStrassenMult: Boolean);
var lvl: TCPUInstrType;
begin
  curUsedStrassenMult := useStrassenMult;

  // the scalar level is always available and never upgraded
  if instrType = itFPU then
    lvl := itFPU
  else
  begin
    // never select a level the running CPU cannot execute
    lvl := itFPU;
    if IsSSE3Present then lvl := itSSE;
    if IsAVXPresent and (instrType in [itAVX, itFMA, itAVX512]) then lvl := itAVX;
    if IsAVXPresent and IsFMAPresent and (instrType in [itFMA, itAVX512]) then lvl := itFMA;
    if IsAVXPresent and IsFMAPresent and IsAVX512FullPresent
      and (instrType = itAVX512) then lvl := itAVX512;
  end;

  SelectKernels(lvl);
end;

procedure InitSSEOptFunctions(instrType: TCPUInstrType);
begin
  InitMathFunctions(instrType, curUsedStrassenMult);
end;

procedure InitMult(useStrassenMult: Boolean);
begin
  // no Strassen or blocked multiplication in vsmath - flag is only recorded
  curUsedStrassenMult := useStrassenMult;
end;

// memory helpers

procedure MtxMemInit(A: PSingle; NumBytes: NativeInt; const Value: Single);
var p: PSingle; rest, body, n, k: NativeInt;
begin
  if (A = nil) or (NumBytes < sizeof(Single)) then exit;

  p := A;
  rest := NumBytes;

  // head: single elements until the block is 32 byte aligned
  while (rest >= sizeof(Single)) and ((NativeUInt(p) and $1F) <> 0) do
  begin
    p^ := Value;
    inc(p);
    dec(rest, sizeof(Single));
  end;

  // body: whole lane groups of four, filled by the kernel when one is selected
  body := rest and not 3;
  if body > 0 then
  begin
    if gMemInit <> nil then
    begin
      gMemInit(p, body, Value);
      inc(p, body div sizeof(Single));
    end
    else
    begin
      n := body div sizeof(Single);
      k := 0;
      while k < n do
      begin
        p^ := Value;
        inc(p);
        inc(k);
      end;
    end;
    dec(rest, body);
  end;

  // tail: the remaining zero to three singles
  while rest >= sizeof(Single) do
  begin
    p^ := Value;
    inc(p);
    dec(rest, sizeof(Single));
  end;
end;

function MtxMallocAlign(NumBytes: NativeInt; var mem: Pointer): Pointer;
begin
  Result := nil;
  mem := nil;
  if NumBytes <= 0 then exit;

  inc(NumBytes, $40);
  if (NumBytes and $1F) <> 0 then
    NumBytes := (NumBytes and not $1F) + $20;

  mem := GetMemory(NumBytes);
  if mem <> nil then
    Result := AlignPtr32(mem);
end;

function MtxMallocAlign(width, height: NativeInt; var LineWidth: NativeInt; var mem: Pointer): Pointer;
begin
  if (width and 3) <> 0 then
    width := width + 4 - (width and 3);

  LineWidth := sizeof(Single) * width;
  Result := MtxMallocAlign($20 + Height*LineWidth, mem);
end;

function MtxAlloc(NumBytes: NativeInt): Pointer;
begin
  Result := MtxMallocAlign(NumBytes, Result);
  if Result <> nil then
    MtxMemInit(Result, NumBytes, 0);
end;

function MtxAllocAlign(NumBytes: NativeInt; var mem: Pointer): Pointer;
begin
  Result := MtxMallocAlign(NumBytes, mem);
  if Result <> nil then
    MtxMemInit(Result, NumBytes, 0);
end;

function MtxAllocAlign(width, height: NativeInt; var LineWidth: NativeInt; var Mem: Pointer): Pointer;
begin
  Result := MtxMallocAlign(width, height, LineWidth, Mem);
  if Result <> nil then
    MtxMemInit(Result, $20 + Height*LineWidth, 0);
end;

// memory operations

procedure MatrixCopy(dest: PSingle; const destLineWidth: NativeInt; Src: PSingle; const srcLineWidth: NativeInt; width, height: NativeInt);
var bulk, x, y: NativeInt;
begin
  if (width <= 0) or (height <= 0) then exit;

  if gMatrixCopy = nil then
  begin
    RefMatrixCopy(dest, destLineWidth, Src, srcLineWidth, width, height);
    exit;
  end;

  bulk := width and not 3;
  if bulk > 0 then
    gMatrixCopy(dest, destLineWidth, Src, srcLineWidth, bulk, height);

  if bulk < width then
    for y := 0 to height - 1 do
      for x := bulk to width - 1 do
        dest[x + (y*destLineWidth) div sizeof(Single)] := Src[x + (y*srcLineWidth) div sizeof(Single)];
end;

procedure MatrixInit(dest: PSingle; const destLineWidth: NativeInt; Width, Height: NativeInt; const value: Single);
var bulk, x, y: NativeInt;
begin
  if (Width <= 0) or (Height <= 0) then exit;

  if gMatrixInit = nil then
  begin
    RefMatrixInit(dest, destLineWidth, Width, Height, value);
    exit;
  end;

  bulk := Width and not 3;
  if bulk > 0 then
    gMatrixInit(dest, destLineWidth, bulk, Height, value);

  if bulk < Width then
    for y := 0 to Height - 1 do
      for x := bulk to Width - 1 do
        dest[x + (y*destLineWidth) div sizeof(Single)] := value;
end;

procedure MatrixRowSwap(A, B: PSingle; width: NativeInt);
var bulk, x: NativeInt; tmp: Single;
begin
  if width <= 0 then exit;

  if gRowSwap = nil then
  begin
    RefRowSwap(A, B, width);
    exit;
  end;

  bulk := width and not 3;
  if bulk > 0 then
    gRowSwap(A, B, bulk);

  for x := bulk to width - 1 do
  begin
    tmp := A[x];
    A[x] := B[x];
    B[x] := tmp;
  end;
end;

procedure MatrixColSwap(A, B: PSingle; const LineWidthAB: NativeInt; Height: NativeInt);
var y, i: NativeInt; tmp: Single;
begin
  for y := 0 to Height - 1 do
  begin
    i := (y*LineWidthAB) div sizeof(Single);
    tmp := A[i];
    A[i] := B[i];
    B[i] := tmp;
  end;
end;

// elementwise arithmetic

procedure BinaryOp(dest: PSingle; const destLineWidth: NativeInt; mt1, mt2: PSingle; width, height: NativeInt; const LineWidth1, LineWidth2: NativeInt; kernel: TMatrixBinaryKernel; op: Byte);
var bulk, x, y, i1, i2, id: NativeInt;
begin
  if (width <= 0) or (height <= 0) then exit;

  if kernel = nil then
  begin
    RefBinary(dest, destLineWidth, mt1, mt2, width, height, LineWidth1, LineWidth2, op);
    exit;
  end;

  bulk := width and not 3;
  if bulk > 0 then
    kernel(dest, destLineWidth, mt1, mt2, bulk, height, LineWidth1, LineWidth2);

  if bulk < width then
    for y := 0 to height - 1 do
    begin
      i1 := (y*LineWidth1) div sizeof(Single);
      i2 := (y*LineWidth2) div sizeof(Single);
      id := (y*destLineWidth) div sizeof(Single);
      for x := bulk to width - 1 do
        case op of
          0: dest[x+id] := mt1[x+i1] + mt2[x+i2];
          1: dest[x+id] := mt1[x+i1] - mt2[x+i2];
          2: dest[x+id] := mt1[x+i1] * mt2[x+i2];
        else
          dest[x+id] := mt1[x+i1] / mt2[x+i2];
        end;
    end;
end;

procedure MatrixAdd(dest: PSingle; const destLineWidth: NativeInt; mt1, mt2: PSingle; width: NativeInt; height: NativeInt; const LineWidth1, LineWidth2: NativeInt);
begin
  BinaryOp(dest, destLineWidth, mt1, mt2, width, height, LineWidth1, LineWidth2, gAdd, 0);
end;

procedure MatrixSub(dest: PSingle; const destLineWidth: NativeInt; mt1, mt2: PSingle; width: NativeInt; height: NativeInt; const LineWidth1, LineWidth2: NativeInt);
begin
  BinaryOp(dest, destLineWidth, mt1, mt2, width, height, LineWidth1, LineWidth2, gSub, 1);
end;

procedure MatrixElemMult(dest: PSingle; const destLineWidth: NativeInt; mt1, mt2: PSingle; width: NativeInt; height: NativeInt; const LineWidth1, LineWidth2: NativeInt);
begin
  BinaryOp(dest, destLineWidth, mt1, mt2, width, height, LineWidth1, LineWidth2, gElemMult, 2);
end;

procedure MatrixElemDiv(dest: PSingle; const destLineWidth: NativeInt; mt1, mt2: PSingle; width: NativeInt; height: NativeInt; const LineWidth1, LineWidth2: NativeInt);
begin
  BinaryOp(dest, destLineWidth, mt1, mt2, width, height, LineWidth1, LineWidth2, gElemDiv, 3);
end;

procedure MatrixVecOp(A: PSingle; LineWidthA: NativeInt; B: PSingle; incX: NativeInt; width, Height: NativeInt; rowWise: Boolean; add: Boolean);
var kernel: TMatrixVecOpKernel; bulk, x, y, ia, ib: NativeInt;
begin
  if (width <= 0) or (Height <= 0) then exit;

  if rowWise and (incX = sizeof(Single)) then
  begin
    if add then kernel := gAddVecVecRow
    else kernel := gSubVecVecRow;
  end
  else if rowWise then
  begin
    if add then kernel := gAddVecRow
    else kernel := gSubVecRow;
  end
  else
  begin
    if add then kernel := gAddVecCol
    else kernel := gSubVecCol;
  end;

  if kernel = nil then
  begin
    RefMatrixVecOp(A, LineWidthA, B, incX, width, Height, rowWise, add);
    exit;
  end;

  bulk := width and not 3;
  if bulk > 0 then
    kernel(A, LineWidthA, B, incX, bulk, Height);

  if bulk < width then
    for y := 0 to Height - 1 do
    begin
      ia := (y*LineWidthA) div sizeof(Single);
      for x := bulk to width - 1 do
      begin
        if rowWise then ib := (x*incX) div sizeof(Single)
        else ib := (y*incX) div sizeof(Single);
        if add then A[x+ia] := A[x+ia] + B[ib]
        else A[x+ia] := A[x+ia] - B[ib];
      end;
    end;
end;

procedure MatrixAddVec(A: PSingle; LineWidthA: NativeInt; B: PSingle; incX: NativeInt; width, Height: NativeInt; rowWise: Boolean);
begin
  MatrixVecOp(A, LineWidthA, B, incX, width, Height, rowWise, True);
end;

procedure MatrixSubVec(A: PSingle; LineWidthA: NativeInt; B: PSingle; incX: NativeInt; width, Height: NativeInt; rowWise: Boolean);
begin
  MatrixVecOp(A, LineWidthA, B, incX, width, Height, rowWise, False);
end;

procedure MatrixVecAdd(X: PSingle; incX: NativeInt; y: PSingle; incY: NativeInt; N: NativeInt; const alpha: Single);
begin
  if N <= 0 then exit;

  // X[i] := X[i] + alpha*y[i]. The contiguous kernel carries a scalar tail, so
  // only the strided pair still has a lane aligned precondition.
  if (incX = sizeof(Single)) and (incY = sizeof(Single)) and (gVecAddSeq <> nil) then
    gVecAddSeq(X, y, N, alpha)
  else if ((incX and 3) = 0) and ((incY and 3) = 0) and (gVecAddNonSeq <> nil) then
    gVecAddNonSeq(X, y, N, incX, incY, alpha)
  else
    RefVecAdd(X, incX, y, incY, N, alpha);
end;

procedure MatrixElemAdd(Dest: PSingle; LineWidth, Width, Height: NativeInt; const dOffset: Single);
var bulk, x, y, id: NativeInt;
begin
  if (Width <= 0) or (Height <= 0) then exit;

  if gElemAdd <> nil then
  begin
    bulk := Width and not 3;
    if bulk > 0 then gElemAdd(Dest, LineWidth, bulk, Height, dOffset);
    if bulk >= Width then exit;
  end
  else
  begin
    RefElemAdd(Dest, LineWidth, Width, Height, dOffset);
    exit;
  end;

  for y := 0 to Height - 1 do
  begin
    id := (y*LineWidth) div sizeof(Single);
    for x := bulk to Width - 1 do
      Dest[x+id] := Dest[x+id] + dOffset;
  end;
end;

procedure ScalarOp(Dest: PSingle; LineWidth, Width, Height: NativeInt; const dOffset, Scale: Single; kernel: TMatrixScalarKernel; addAndScale: Boolean);
var bulk, x, y, id: NativeInt;
begin
  if (Width <= 0) or (Height <= 0) then exit;

  if kernel = nil then
  begin
    if addAndScale then RefAddAndScale(Dest, LineWidth, Width, Height, dOffset, Scale)
    else RefScaleAndAdd(Dest, LineWidth, Width, Height, dOffset, Scale);
    exit;
  end;

  bulk := Width and not 3;
  if bulk > 0 then kernel(Dest, LineWidth, bulk, Height, dOffset, Scale);

  if bulk < Width then
    for y := 0 to Height - 1 do
    begin
      id := (y*LineWidth) div sizeof(Single);
      for x := bulk to Width - 1 do
        if addAndScale then Dest[x+id] := (Dest[x+id] + dOffset) * Scale
        else Dest[x+id] := Dest[x+id] * Scale + dOffset;
    end;
end;

procedure MatrixAddAndScale(Dest: PSingle; LineWidth, Width, Height: NativeInt; const dOffset, Scale: Single);
begin
  ScalarOp(Dest, LineWidth, Width, Height, dOffset, Scale, gAddAndScale, True);
end;

procedure MatrixScaleAndAdd(Dest: PSingle; LineWidth, Width, Height: NativeInt; const dOffset, Scale: Single);
begin
  ScalarOp(Dest, LineWidth, Width, Height, dOffset, Scale, gScaleAndAdd, False);
end;

procedure UnaryOp(Dest: PSingle; LineWidth, Width, Height: NativeInt; kernel: TMatrixUnaryKernel; op: Byte; laneWidth: NativeInt);
var bulk, x, y, id: NativeInt;
begin
  if (Width <= 0) or (Height <= 0) then exit;

  if kernel = nil then
  begin
    RefUnary(Dest, LineWidth, Width, Height, op);
    exit;
  end;

  // The transcendentals process whole lane blocks only (8 for AVX/FMA, 4 for
  // SSE); whatever is left is computed by the scalar reference, one element at
  // a time. sqrt/abs keep their 4 lane contract.
  bulk := Width - (Width mod laneWidth);
  if bulk > 0 then kernel(Dest, LineWidth, bulk, Height);

  if bulk < Width then
    for y := 0 to Height - 1 do
    begin
      id := (y*LineWidth) div sizeof(Single);
      for x := bulk to Width - 1 do
        Dest[x+id] := RefScalarOp(Dest[x+id], op);
    end;
end;

procedure MatrixSQRT(Dest: PSingle; LineWidth: NativeInt; Width, Height: NativeInt);
begin
  UnaryOp(Dest, LineWidth, Width, Height, gSqrt, 0, 4);
end;

procedure MatrixAbs(Dest: PSingle; LineWidth: NativeInt; Width, Height: NativeInt);
begin
  UnaryOp(Dest, LineWidth, Width, Height, gAbs, 1, 4);
end;

procedure MatrixSin(Dest: PSingle; LineWidth: NativeInt; Width, Height: NativeInt);
begin
  UnaryOp(Dest, LineWidth, Width, Height, gSin, 2, gTrigLane);
end;

procedure MatrixCos(Dest: PSingle; LineWidth: NativeInt; Width, Height: NativeInt);
begin
  UnaryOp(Dest, LineWidth, Width, Height, gCos, 3, gTrigLane);
end;

procedure MatrixExp(Dest: PSingle; LineWidth: NativeInt; Width, Height: NativeInt);
begin
  UnaryOp(Dest, LineWidth, Width, Height, gExp, 4, gTrigLane);
end;

procedure MatrixLn(Dest: PSingle; LineWidth: NativeInt; Width, Height: NativeInt);
begin
  UnaryOp(Dest, LineWidth, Width, Height, gLog, 5, gTrigLane);
end;

procedure MatrixLog(Dest: PSingle; LineWidth: NativeInt; Width, Height: NativeInt);
begin
  MatrixLn(Dest, LineWidth, Width, Height);
end;

// Scaled out-of-place row helpers: exp(x*Scale) for exp/exp2, and
// log(x)*Scale for ln/log2/log10. The tail uses the same single-precision
// rounding order as the old composed paths so tail/kernel results agree.
procedure ApplyExpScaledRowTo(Dest: PSingle; const DestLineWidth: NativeInt;
  Src: PSingle; const SrcLineWidth: NativeInt; Width, Height: NativeInt;
  Kernel: TUnaryRowScaledKernel; Scale: PSingle);
var
  bulk, x, y: NativeInt;
  pd, ps: PByte;
  sv, v: Single;
begin
  if (Width <= 0) or (Height <= 0) or (Kernel = nil) then exit;
  if gTrigLane > 0 then bulk := Width - (Width mod gTrigLane) else bulk := 0;
  sv := Scale^;
  pd := PByte(Dest);
  ps := PByte(Src);
  for y := 0 to Height - 1 do
  begin
    if bulk > 0 then
      Kernel(PSingle(pd), PSingle(ps), bulk, Scale);
    for x := bulk to Width - 1 do
    begin
      v := PSingle(ps + x*sizeof(Single))^ * sv;
      PSingle(pd + x*sizeof(Single))^ := RefScalarOp(v, 4);
    end;
    inc(pd, DestLineWidth);
    inc(ps, SrcLineWidth);
  end;
end;

procedure ApplyLogScaledRowTo(Dest: PSingle; const DestLineWidth: NativeInt;
  Src: PSingle; const SrcLineWidth: NativeInt; Width, Height: NativeInt;
  Kernel: TUnaryRowScaledKernel; Scale: PSingle);
var
  bulk, x, y: NativeInt;
  pd, ps: PByte;
  sv, v: Single;
begin
  if (Width <= 0) or (Height <= 0) or (Kernel = nil) then exit;
  if gTrigLane > 0 then bulk := Width - (Width mod gTrigLane) else bulk := 0;
  sv := Scale^;
  pd := PByte(Dest);
  ps := PByte(Src);
  for y := 0 to Height - 1 do
  begin
    if bulk > 0 then
      Kernel(PSingle(pd), PSingle(ps), bulk, Scale);
    for x := bulk to Width - 1 do
    begin
      v := RefScalarOp(PSingle(ps + x*sizeof(Single))^, 5) * sv;
      PSingle(pd + x*sizeof(Single))^ := v;
    end;
    inc(pd, DestLineWidth);
    inc(ps, SrcLineWidth);
  end;
end;

procedure MatrixLog2(Dest: PSingle; LineWidth: NativeInt; Width, Height: NativeInt);
begin
  if gLogRow <> nil then
    ApplyLogScaledRowTo(Dest, LineWidth, Dest, LineWidth, Width, Height,
      gLogRow, @cTrigLog2EF)
  else
  begin
    MatrixLn(Dest, LineWidth, Width, Height);
    MatrixScaleAndAdd(Dest, LineWidth, Width, Height, 0.0, cTrigLog2EF);
  end;
end;

procedure MatrixLog10(Dest: PSingle; LineWidth: NativeInt; Width, Height: NativeInt);
begin
  if gLogRow <> nil then
    ApplyLogScaledRowTo(Dest, LineWidth, Dest, LineWidth, Width, Height,
      gLogRow, @cTrigLog10E)
  else
  begin
    MatrixLn(Dest, LineWidth, Width, Height);
    MatrixScaleAndAdd(Dest, LineWidth, Width, Height, 0.0, cTrigLog10E);
  end;
end;

procedure MatrixTanh(Dest: PSingle; LineWidth: NativeInt; Width, Height: NativeInt);
begin
  UnaryOp(Dest, LineWidth, Width, Height, gTanh, 6, gTrigLane);
end;

procedure MatrixAtan(Dest: PSingle; LineWidth: NativeInt; Width, Height: NativeInt);
begin
  UnaryOp(Dest, LineWidth, Width, Height, gAtan, 7, gTrigLane);
end;

procedure MatrixSinCos(SinDest, CosDest: PSingle; LineWidth: NativeInt; Width, Height: NativeInt);
var bulk, x, y, i: NativeInt;
begin
  if (Width <= 0) or (Height <= 0) then exit;

  bulk := 0;
  if gSinCos <> nil then
  begin
    bulk := Width - (Width mod gTrigLane);
    if bulk > 0 then gSinCos(SinDest, CosDest, LineWidth, bulk, Height);
  end;

  for y := 0 to Height - 1 do
  begin
    i := (y*LineWidth) div sizeof(Single);
    for x := bulk to Width - 1 do
    begin
      SinDest[i+x] := RefScalarOp(SinDest[i+x], 2);
      CosDest[i+x] := RefScalarOp(CosDest[i+x], 3);
    end;
  end;
end;

procedure MatrixAtan2(Dest: PSingle; DestLineWidth: NativeInt;
                      Y: PSingle; YLineWidth: NativeInt;
                      X: PSingle; XLineWidth: NativeInt;
                      Width, Height: NativeInt);
var
  row, bulk, col: NativeInt;
  pd, py, px: PSingle;
begin
  if (Width <= 0) or (Height <= 0) then exit;

  // The row kernels process whole lane blocks; the remaining columns use the
  // Double precision reference.
  bulk := 0;
  if gAtan2 <> nil then
    bulk := Width - (Width mod gAtan2Lane);

  pd := Dest;
  py := Y;
  px := X;
  for row := 0 to Height - 1 do
  begin
    if bulk > 0 then gAtan2(pd, py, px, bulk);
    for col := bulk to Width - 1 do
      pd[col] := RefAtan2(py[col], px[col]);
    pd := PSingle(PByte(pd) + DestLineWidth);
    py := PSingle(PByte(py) + YLineWidth);
    px := PSingle(PByte(px) + XLineWidth);
  end;
end;

// ---------------------------------------------------------------------------
// Additional elementwise transcendentals (composed from the tested primitive
// SIMD kernels above). Where cancellation near zero matters, a scalar correction
// pass evaluates the affected elements in Double via RefScalarOp.
// ---------------------------------------------------------------------------

const
  QuietFPUMask = [exInvalidOp, exDenormalized, exZeroDivide, exOverflow,
    exUnderflow, exPrecision];

function AllocScratchMatrix(Width, Height: NativeInt;
  out ScratchLW: NativeInt; out Base: Pointer): PSingle;
begin
  ScratchLW := 0;
  Base := nil;
  Result := nil;
  if (Width <= 0) or (Height <= 0) then exit;
  Result := MtxMallocAlign(Width, Height, ScratchLW, Base);
end;

function SimdComposeReady: Boolean; inline;
begin
  Result := (gMatrixCopy <> nil) and (gAdd <> nil) and (gSub <> nil) and
    (gElemMult <> nil) and (gElemDiv <> nil) and (gElemAdd <> nil) and
    (gScaleAndAdd <> nil) and (gSqrt <> nil) and (gAbs <> nil) and
    (gSin <> nil) and (gCos <> nil) and (gExp <> nil) and (gLog <> nil) and
    (gAtan <> nil) and (gAtan2 <> nil);
end;

procedure FixSmallScalar(Dest: PSingle; LineWidth: NativeInt;
  Width, Height: NativeInt; Orig: PSingle; OrigLW: NativeInt; Op: Byte);
var
  x, y, idD, idO: NativeInt;
  v: Single;
begin
  for y := 0 to Height - 1 do
  begin
    idD := (y * LineWidth) div sizeof(Single);
    idO := (y * OrigLW) div sizeof(Single);
    for x := 0 to Width - 1 do
    begin
      v := Orig[idO + x];
      if Abs(Double(v)) < 0.5 then
        Dest[idD + x] := RefScalarOp(v, Op);
    end;
  end;
end;

procedure MatrixExp2Composed(Dest: PSingle; LineWidth: NativeInt; Width, Height: NativeInt);
var OldMask: TFPUExceptionMask;
begin
  if (Width <= 0) or (Height <= 0) then exit;
  if not SimdComposeReady then
  begin
    RefUnary(Dest, LineWidth, Width, Height, 8);
    exit;
  end;
  OldMask := SetExceptionMask(QuietFPUMask);
  try
    MatrixScaleAndAdd(Dest, LineWidth, Width, Height, 0.0, cTrigLn2);
    MatrixExp(Dest, LineWidth, Width, Height);
  finally
    SetExceptionMask(OldMask);
  end;
end;

procedure MatrixExpm1Composed(Dest: PSingle; LineWidth: NativeInt; Width, Height: NativeInt);
var
  OldMask: TFPUExceptionMask;
  Tmp: PSingle;
  TmpLW: NativeInt;
  Base: Pointer;
begin
  if (Width <= 0) or (Height <= 0) then exit;
  if not SimdComposeReady then
  begin
    RefUnary(Dest, LineWidth, Width, Height, 9);
    exit;
  end;
  OldMask := SetExceptionMask(QuietFPUMask);
  try
    Tmp := AllocScratchMatrix(Width, Height, TmpLW, Base);
    if Tmp = nil then
    begin
      RefUnary(Dest, LineWidth, Width, Height, 9);
      exit;
    end;
    try
      MatrixCopy(Tmp, TmpLW, Dest, LineWidth, Width, Height);
      MatrixExp(Dest, LineWidth, Width, Height);
      MatrixElemAdd(Dest, LineWidth, Width, Height, -1.0);
      FixSmallScalar(Dest, LineWidth, Width, Height, Tmp, TmpLW, 9);
    finally
      FreeMem(Base);
    end;
  finally
    SetExceptionMask(OldMask);
  end;
end;

procedure MatrixLog1pComposed(Dest: PSingle; LineWidth: NativeInt; Width, Height: NativeInt);
var
  OldMask: TFPUExceptionMask;
  Tmp: PSingle;
  TmpLW: NativeInt;
  Base: Pointer;
begin
  if (Width <= 0) or (Height <= 0) then exit;
  if not SimdComposeReady then
  begin
    RefUnary(Dest, LineWidth, Width, Height, 10);
    exit;
  end;
  OldMask := SetExceptionMask(QuietFPUMask);
  try
    Tmp := AllocScratchMatrix(Width, Height, TmpLW, Base);
    if Tmp = nil then
    begin
      RefUnary(Dest, LineWidth, Width, Height, 10);
      exit;
    end;
    try
      MatrixCopy(Tmp, TmpLW, Dest, LineWidth, Width, Height);
      MatrixElemAdd(Dest, LineWidth, Width, Height, 1.0);
      MatrixLog(Dest, LineWidth, Width, Height);
      FixSmallScalar(Dest, LineWidth, Width, Height, Tmp, TmpLW, 10);
    finally
      FreeMem(Base);
    end;
  finally
    SetExceptionMask(OldMask);
  end;
end;

procedure MatrixTanComposed(Dest: PSingle; LineWidth: NativeInt; Width, Height: NativeInt);
var
  OldMask: TFPUExceptionMask;
  Tmp: PSingle;
  TmpLW: NativeInt;
  Base: Pointer;
begin
  if (Width <= 0) or (Height <= 0) then exit;
  if not SimdComposeReady then
  begin
    RefUnary(Dest, LineWidth, Width, Height, 11);
    exit;
  end;
  OldMask := SetExceptionMask(QuietFPUMask);
  try
    Tmp := AllocScratchMatrix(Width, Height, TmpLW, Base);
    if Tmp = nil then
    begin
      RefUnary(Dest, LineWidth, Width, Height, 11);
      exit;
    end;
    try
      MatrixCopy(Tmp, TmpLW, Dest, LineWidth, Width, Height);
      MatrixSin(Dest, LineWidth, Width, Height);
      MatrixCos(Tmp, TmpLW, Width, Height);
      MatrixElemDiv(Dest, LineWidth, Dest, Tmp, Width, Height,
        LineWidth, TmpLW);
    finally
      FreeMem(Base);
    end;
  finally
    SetExceptionMask(OldMask);
  end;
end;

procedure MatrixAsinComposed(Dest: PSingle; LineWidth: NativeInt; Width, Height: NativeInt);
var
  OldMask: TFPUExceptionMask;
  Tmp: PSingle;
  TmpLW: NativeInt;
  Base: Pointer;
begin
  if (Width <= 0) or (Height <= 0) then exit;
  if not SimdComposeReady then
  begin
    RefUnary(Dest, LineWidth, Width, Height, 12);
    exit;
  end;
  OldMask := SetExceptionMask(QuietFPUMask);
  try
    Tmp := AllocScratchMatrix(Width, Height, TmpLW, Base);
    if Tmp = nil then
    begin
      RefUnary(Dest, LineWidth, Width, Height, 12);
      exit;
    end;
    try
      MatrixElemMult(Tmp, TmpLW, Dest, Dest, Width, Height,
        LineWidth, LineWidth);
      MatrixScaleAndAdd(Tmp, TmpLW, Width, Height, 1.0, -1.0);
      MatrixSQRT(Tmp, TmpLW, Width, Height);
      MatrixAtan2(Dest, LineWidth, Dest, LineWidth, Tmp, TmpLW,
        Width, Height);
    finally
      FreeMem(Base);
    end;
  finally
    SetExceptionMask(OldMask);
  end;
end;

procedure MatrixAcosComposed(Dest: PSingle; LineWidth: NativeInt; Width, Height: NativeInt);
var
  OldMask: TFPUExceptionMask;
  Tmp: PSingle;
  TmpLW: NativeInt;
  Base: Pointer;
begin
  if (Width <= 0) or (Height <= 0) then exit;
  if not SimdComposeReady then
  begin
    RefUnary(Dest, LineWidth, Width, Height, 13);
    exit;
  end;
  OldMask := SetExceptionMask(QuietFPUMask);
  try
    Tmp := AllocScratchMatrix(Width, Height, TmpLW, Base);
    if Tmp = nil then
    begin
      RefUnary(Dest, LineWidth, Width, Height, 13);
      exit;
    end;
    try
      MatrixCopy(Tmp, TmpLW, Dest, LineWidth, Width, Height);
      MatrixElemMult(Dest, LineWidth, Dest, Dest, Width, Height,
        LineWidth, LineWidth);
      MatrixScaleAndAdd(Dest, LineWidth, Width, Height, 1.0, -1.0);
      MatrixSQRT(Dest, LineWidth, Width, Height);
      MatrixAtan2(Dest, LineWidth, Dest, LineWidth, Tmp, TmpLW,
        Width, Height);
    finally
      FreeMem(Base);
    end;
  finally
    SetExceptionMask(OldMask);
  end;
end;

procedure MatrixSinhComposed(Dest: PSingle; LineWidth: NativeInt; Width, Height: NativeInt);
var
  OldMask: TFPUExceptionMask;
  Orig, NegExp: PSingle;
  OrigLW, NegLW: NativeInt;
  BaseOrig, BaseNeg: Pointer;
begin
  if (Width <= 0) or (Height <= 0) then exit;
  if not SimdComposeReady then
  begin
    RefUnary(Dest, LineWidth, Width, Height, 14);
    exit;
  end;
  OldMask := SetExceptionMask(QuietFPUMask);
  BaseOrig := nil;
  BaseNeg := nil;
  try
    Orig := AllocScratchMatrix(Width, Height, OrigLW, BaseOrig);
    if Orig = nil then
    begin
      RefUnary(Dest, LineWidth, Width, Height, 14);
      exit;
    end;
    NegExp := AllocScratchMatrix(Width, Height, NegLW, BaseNeg);
    if NegExp = nil then
    begin
      FreeMem(BaseOrig);
      RefUnary(Dest, LineWidth, Width, Height, 14);
      exit;
    end;
    try
      MatrixCopy(Orig, OrigLW, Dest, LineWidth, Width, Height);
      MatrixCopy(NegExp, NegLW, Dest, LineWidth, Width, Height);
      MatrixScaleAndAdd(NegExp, NegLW, Width, Height, 0.0, -1.0);
      MatrixExp(NegExp, NegLW, Width, Height);
      MatrixExp(Dest, LineWidth, Width, Height);
      MatrixSub(Dest, LineWidth, Dest, NegExp, Width, Height,
        LineWidth, NegLW);
      MatrixScaleAndAdd(Dest, LineWidth, Width, Height, 0.0, 0.5);
      FixSmallScalar(Dest, LineWidth, Width, Height, Orig, OrigLW, 14);
    finally
      if BaseNeg <> nil then FreeMem(BaseNeg);
      if BaseOrig <> nil then FreeMem(BaseOrig);
    end;
  finally
    SetExceptionMask(OldMask);
  end;
end;

procedure MatrixCoshComposed(Dest: PSingle; LineWidth: NativeInt; Width, Height: NativeInt);
var
  OldMask: TFPUExceptionMask;
  Orig, NegExp: PSingle;
  OrigLW, NegLW: NativeInt;
  BaseOrig, BaseNeg: Pointer;
begin
  if (Width <= 0) or (Height <= 0) then exit;
  if not SimdComposeReady then
  begin
    RefUnary(Dest, LineWidth, Width, Height, 15);
    exit;
  end;
  OldMask := SetExceptionMask(QuietFPUMask);
  BaseOrig := nil;
  BaseNeg := nil;
  try
    Orig := AllocScratchMatrix(Width, Height, OrigLW, BaseOrig);
    if Orig = nil then
    begin
      RefUnary(Dest, LineWidth, Width, Height, 15);
      exit;
    end;
    NegExp := AllocScratchMatrix(Width, Height, NegLW, BaseNeg);
    if NegExp = nil then
    begin
      FreeMem(BaseOrig);
      RefUnary(Dest, LineWidth, Width, Height, 15);
      exit;
    end;
    try
      MatrixCopy(Orig, OrigLW, Dest, LineWidth, Width, Height);
      MatrixCopy(NegExp, NegLW, Dest, LineWidth, Width, Height);
      MatrixScaleAndAdd(NegExp, NegLW, Width, Height, 0.0, -1.0);
      MatrixExp(NegExp, NegLW, Width, Height);
      MatrixExp(Dest, LineWidth, Width, Height);
      MatrixAdd(Dest, LineWidth, Dest, NegExp, Width, Height,
        LineWidth, NegLW);
      MatrixScaleAndAdd(Dest, LineWidth, Width, Height, 0.0, 0.5);
      FixSmallScalar(Dest, LineWidth, Width, Height, Orig, OrigLW, 15);
    finally
      if BaseNeg <> nil then FreeMem(BaseNeg);
      if BaseOrig <> nil then FreeMem(BaseOrig);
    end;
  finally
    SetExceptionMask(OldMask);
  end;
end;

procedure MatrixAsinhComposed(Dest: PSingle; LineWidth: NativeInt; Width, Height: NativeInt);
var
  OldMask: TFPUExceptionMask;
  Orig, AbsX: PSingle;
  OrigLW, AbsLW: NativeInt;
  BaseOrig, BaseAbs: Pointer;
  x, y, idD, idO: NativeInt;
  v: Single;
begin
  if (Width <= 0) or (Height <= 0) then exit;
  if not SimdComposeReady then
  begin
    RefUnary(Dest, LineWidth, Width, Height, 16);
    exit;
  end;
  OldMask := SetExceptionMask(QuietFPUMask);
  BaseOrig := nil;
  BaseAbs := nil;
  try
    Orig := AllocScratchMatrix(Width, Height, OrigLW, BaseOrig);
    if Orig = nil then
    begin
      RefUnary(Dest, LineWidth, Width, Height, 16);
      exit;
    end;
    AbsX := AllocScratchMatrix(Width, Height, AbsLW, BaseAbs);
    if AbsX = nil then
    begin
      FreeMem(BaseOrig);
      RefUnary(Dest, LineWidth, Width, Height, 16);
      exit;
    end;
    try
      MatrixCopy(Orig, OrigLW, Dest, LineWidth, Width, Height);
      MatrixCopy(AbsX, AbsLW, Dest, LineWidth, Width, Height);
      MatrixAbs(AbsX, AbsLW, Width, Height);
      MatrixElemMult(Dest, LineWidth, Dest, Dest, Width, Height,
        LineWidth, LineWidth);
      MatrixScaleAndAdd(Dest, LineWidth, Width, Height, 1.0, 1.0);
      MatrixSQRT(Dest, LineWidth, Width, Height);
      MatrixAdd(Dest, LineWidth, Dest, AbsX, Width, Height,
        LineWidth, AbsLW);
      MatrixLog(Dest, LineWidth, Width, Height);
      for y := 0 to Height - 1 do
      begin
        idD := (y * LineWidth) div sizeof(Single);
        idO := (y * OrigLW) div sizeof(Single);
        for x := 0 to Width - 1 do
        begin
          v := Orig[idO + x];
          if (Abs(Double(v)) < 0.5) or (Abs(Double(v)) > 1.0e18) then
            Dest[idD + x] := RefScalarOp(v, 16)
          else if (PLongWord(@v)^ and $80000000) <> 0 then
            Dest[idD + x] := -Dest[idD + x];
        end;
      end;
    finally
      if BaseAbs <> nil then FreeMem(BaseAbs);
      if BaseOrig <> nil then FreeMem(BaseOrig);
    end;
  finally
    SetExceptionMask(OldMask);
  end;
end;

procedure MatrixAcoshComposed(Dest: PSingle; LineWidth: NativeInt; Width, Height: NativeInt);
var
  OldMask: TFPUExceptionMask;
  Tmp: PSingle;
  TmpLW: NativeInt;
  Base: Pointer;
  x, y, idD, idT: NativeInt;
  v: Single;
begin
  if (Width <= 0) or (Height <= 0) then exit;
  if not SimdComposeReady then
  begin
    RefUnary(Dest, LineWidth, Width, Height, 17);
    exit;
  end;
  OldMask := SetExceptionMask(QuietFPUMask);
  try
    Tmp := AllocScratchMatrix(Width, Height, TmpLW, Base);
    if Tmp = nil then
    begin
      RefUnary(Dest, LineWidth, Width, Height, 17);
      exit;
    end;
    try
      MatrixCopy(Tmp, TmpLW, Dest, LineWidth, Width, Height);
      MatrixElemAdd(Tmp, TmpLW, Width, Height, -1.0);   // t = x - 1
      MatrixElemAdd(Dest, LineWidth, Width, Height, 1.0); // x + 1 = t + 2
      MatrixElemMult(Dest, LineWidth, Dest, Tmp, Width, Height,
        LineWidth, TmpLW);                                  // x^2 - 1
      MatrixSQRT(Dest, LineWidth, Width, Height);
      MatrixAdd(Dest, LineWidth, Dest, Tmp, Width, Height,
        LineWidth, TmpLW);                                  // t + sqrt(t(t+2))
      MatrixLog1pComposed(Dest, LineWidth, Width, Height);
      for y := 0 to Height - 1 do
      begin
        idD := (y * LineWidth) div sizeof(Single);
        idT := (y * TmpLW) div sizeof(Single);
        for x := 0 to Width - 1 do
        begin
          v := Tmp[idT + x];
          // for huge x, x - 1 rounds back to x; the SIMD x^2 overflows, so
          // use the scalar reference (log(2x)) for that region.
          if Abs(Double(v)) > 1.0e18 then
            Dest[idD + x] := RefScalarOp(v, 17);
        end;
      end;
    finally
      FreeMem(Base);
    end;
  finally
    SetExceptionMask(OldMask);
  end;
end;

procedure MatrixAtanhComposed(Dest: PSingle; LineWidth: NativeInt; Width, Height: NativeInt);
var
  OldMask: TFPUExceptionMask;
  Orig, NegX: PSingle;
  OrigLW, NegLW: NativeInt;
  BaseOrig, BaseNeg: Pointer;
begin
  if (Width <= 0) or (Height <= 0) then exit;
  if not SimdComposeReady then
  begin
    RefUnary(Dest, LineWidth, Width, Height, 18);
    exit;
  end;
  OldMask := SetExceptionMask(QuietFPUMask);
  BaseOrig := nil;
  BaseNeg := nil;
  try
    Orig := AllocScratchMatrix(Width, Height, OrigLW, BaseOrig);
    if Orig = nil then
    begin
      RefUnary(Dest, LineWidth, Width, Height, 18);
      exit;
    end;
    NegX := AllocScratchMatrix(Width, Height, NegLW, BaseNeg);
    if NegX = nil then
    begin
      FreeMem(BaseOrig);
      RefUnary(Dest, LineWidth, Width, Height, 18);
      exit;
    end;
    try
      MatrixCopy(Orig, OrigLW, Dest, LineWidth, Width, Height);
      MatrixCopy(NegX, NegLW, Dest, LineWidth, Width, Height);
      MatrixScaleAndAdd(NegX, NegLW, Width, Height, 0.0, -1.0);
      MatrixLog1pComposed(Dest, LineWidth, Width, Height);
      MatrixLog1pComposed(NegX, NegLW, Width, Height);
      MatrixSub(Dest, LineWidth, Dest, NegX, Width, Height,
        LineWidth, NegLW);
      MatrixScaleAndAdd(Dest, LineWidth, Width, Height, 0.0, 0.5);
      FixSmallScalar(Dest, LineWidth, Width, Height, Orig, OrigLW, 18);
    finally
      if BaseNeg <> nil then FreeMem(BaseNeg);
      if BaseOrig <> nil then FreeMem(BaseOrig);
    end;
  finally
    SetExceptionMask(OldMask);
  end;
end;

procedure MatrixCbrtComposed(Dest: PSingle; LineWidth: NativeInt; Width, Height: NativeInt);
var
  OldMask: TFPUExceptionMask;
  Orig: PSingle;
  OrigLW: NativeInt;
  Base: Pointer;
  x, y, idD, idO: NativeInt;
  v: Single;
  Bits: LongWord;
begin
  if (Width <= 0) or (Height <= 0) then exit;
  if not SimdComposeReady then
  begin
    RefUnary(Dest, LineWidth, Width, Height, 19);
    exit;
  end;
  OldMask := SetExceptionMask(QuietFPUMask);
  try
    Orig := AllocScratchMatrix(Width, Height, OrigLW, Base);
    if Orig = nil then
    begin
      RefUnary(Dest, LineWidth, Width, Height, 19);
      exit;
    end;
    try
      MatrixCopy(Orig, OrigLW, Dest, LineWidth, Width, Height);
      MatrixAbs(Dest, LineWidth, Width, Height);
      MatrixLog(Dest, LineWidth, Width, Height);
      MatrixScaleAndAdd(Dest, LineWidth, Width, Height, 0.0, cTrigThird);
      MatrixExp(Dest, LineWidth, Width, Height);
      for y := 0 to Height - 1 do
      begin
        idD := (y * LineWidth) div sizeof(Single);
        idO := (y * OrigLW) div sizeof(Single);
        for x := 0 to Width - 1 do
        begin
          v := Orig[idO + x];
          Bits := PLongWord(@v)^;
          if (Bits and $7FFFFFFF) = 0 then
            Dest[idD + x] := v
          else if (Bits and $80000000) <> 0 then
            Dest[idD + x] := -Dest[idD + x];
        end;
      end;
    finally
      FreeMem(Base);
    end;
  finally
    SetExceptionMask(OldMask);
  end;
end;

// Out-of-place unary application. The row kernel consumes whole 8-lane blocks
// and the 0..7 column tail is evaluated with the scalar reference so Src and
// Dest may have different line widths and may alias exactly.
procedure ApplyUnaryRowTo(Dest: PSingle; const DestLineWidth: NativeInt;
  Src: PSingle; const SrcLineWidth: NativeInt; Width, Height: NativeInt;
  Kernel: TUnaryRowKernel; Op: Byte);
var
  bulk, x, y: NativeInt;
  pd, ps: PByte;
begin
  if (Width <= 0) or (Height <= 0) or (Kernel = nil) then exit;
  if gTrigLane > 0 then bulk := Width - (Width mod gTrigLane) else bulk := 0;
  pd := PByte(Dest);
  ps := PByte(Src);
  for y := 0 to Height - 1 do
  begin
    if bulk > 0 then
      Kernel(PSingle(pd), PSingle(ps), bulk);
    for x := bulk to Width - 1 do
      PSingle(pd + x*sizeof(Single))^ :=
        RefScalarOp(PSingle(ps + x*sizeof(Single))^, Op);
    inc(pd, DestLineWidth);
    inc(ps, SrcLineWidth);
  end;
end;

procedure ApplySinhCoshRowTo(Dest: PSingle; const DestLineWidth: NativeInt;
  Src: PSingle; const SrcLineWidth: NativeInt; Width, Height: NativeInt;
  Kernel: TSinhCoshRowKernel; Op: Byte; WideCosh: Boolean);
var
  bulk, x, y: NativeInt;
  pd, ps: PByte;
begin
  if (Width <= 0) or (Height <= 0) or (Kernel = nil) then exit;
  if gTrigLane > 0 then bulk := Width - (Width mod gTrigLane) else bulk := 0;
  pd := PByte(Dest);
  ps := PByte(Src);
  for y := 0 to Height - 1 do
  begin
    if bulk > 0 then
    begin
      if WideCosh then
        Kernel(nil, PSingle(pd), PSingle(ps), bulk)
      else
        Kernel(PSingle(pd), nil, PSingle(ps), bulk);
    end;
    for x := bulk to Width - 1 do
      PSingle(pd + x*sizeof(Single))^ :=
        RefScalarOp(PSingle(ps + x*sizeof(Single))^, Op);
    inc(pd, DestLineWidth);
    inc(ps, SrcLineWidth);
  end;
end;

procedure MatrixExp2(Dest: PSingle; LineWidth: NativeInt; Width, Height: NativeInt);
begin
  if gExpRow <> nil then
    ApplyExpScaledRowTo(Dest, LineWidth, Dest, LineWidth, Width, Height,
      gExpRow, @cTrigLn2)
  else
    MatrixExp2Composed(Dest, LineWidth, Width, Height);
end;

procedure MatrixExpm1(Dest: PSingle; LineWidth: NativeInt; Width, Height: NativeInt);
begin
  if gExpm1Row <> nil then
    ApplyUnaryRowTo(Dest, LineWidth, Dest, LineWidth, Width, Height, gExpm1Row, 9)
  else
    MatrixExpm1Composed(Dest, LineWidth, Width, Height);
end;

procedure MatrixLog1p(Dest: PSingle; LineWidth: NativeInt; Width, Height: NativeInt);
begin
  if gLog1pRow <> nil then
    ApplyUnaryRowTo(Dest, LineWidth, Dest, LineWidth, Width, Height, gLog1pRow, 10)
  else
    MatrixLog1pComposed(Dest, LineWidth, Width, Height);
end;

procedure MatrixTan(Dest: PSingle; LineWidth: NativeInt; Width, Height: NativeInt);
begin
  if gTanRow <> nil then
    ApplyUnaryRowTo(Dest, LineWidth, Dest, LineWidth, Width, Height, gTanRow, 11)
  else
    MatrixTanComposed(Dest, LineWidth, Width, Height);
end;

procedure MatrixAsin(Dest: PSingle; LineWidth: NativeInt; Width, Height: NativeInt);
begin
  MatrixAsinComposed(Dest, LineWidth, Width, Height);
end;

procedure MatrixAcos(Dest: PSingle; LineWidth: NativeInt; Width, Height: NativeInt);
begin
  MatrixAcosComposed(Dest, LineWidth, Width, Height);
end;

procedure MatrixSinh(Dest: PSingle; LineWidth: NativeInt; Width, Height: NativeInt);
begin
  if gSinhCoshRow <> nil then
    ApplySinhCoshRowTo(Dest, LineWidth, Dest, LineWidth, Width, Height,
      gSinhCoshRow, 14, False)
  else
    MatrixSinhComposed(Dest, LineWidth, Width, Height);
end;

procedure MatrixCosh(Dest: PSingle; LineWidth: NativeInt; Width, Height: NativeInt);
begin
  if gSinhCoshRow <> nil then
    ApplySinhCoshRowTo(Dest, LineWidth, Dest, LineWidth, Width, Height,
      gSinhCoshRow, 15, True)
  else
    MatrixCoshComposed(Dest, LineWidth, Width, Height);
end;

procedure MatrixAsinh(Dest: PSingle; LineWidth: NativeInt; Width, Height: NativeInt);
begin
  if gAsinhRow <> nil then
    ApplyUnaryRowTo(Dest, LineWidth, Dest, LineWidth, Width, Height, gAsinhRow, 16)
  else
    MatrixAsinhComposed(Dest, LineWidth, Width, Height);
end;

procedure MatrixAcosh(Dest: PSingle; LineWidth: NativeInt; Width, Height: NativeInt);
begin
  if gAcoshRow <> nil then
    ApplyUnaryRowTo(Dest, LineWidth, Dest, LineWidth, Width, Height, gAcoshRow, 17)
  else
    MatrixAcoshComposed(Dest, LineWidth, Width, Height);
end;

procedure MatrixAtanh(Dest: PSingle; LineWidth: NativeInt; Width, Height: NativeInt);
begin
  if gAtanhRow <> nil then
    ApplyUnaryRowTo(Dest, LineWidth, Dest, LineWidth, Width, Height, gAtanhRow, 18)
  else
    MatrixAtanhComposed(Dest, LineWidth, Width, Height);
end;

procedure MatrixCbrt(Dest: PSingle; LineWidth: NativeInt; Width, Height: NativeInt);
begin
  if gCbrtRow <> nil then
    ApplyUnaryRowTo(Dest, LineWidth, Dest, LineWidth, Width, Height, gCbrtRow, 19)
  else
    MatrixCbrtComposed(Dest, LineWidth, Width, Height);
end;

// Out-of-place API

procedure MatrixSinTo(Dest: PSingle; const DestLineWidth: NativeInt;
  Src: PSingle; const SrcLineWidth: NativeInt; Width, Height: NativeInt);
begin
  if gSinRow <> nil then
    ApplyUnaryRowTo(Dest, DestLineWidth, Src, SrcLineWidth, Width, Height, gSinRow, 2)
  else
  begin
    MatrixCopy(Dest, DestLineWidth, Src, SrcLineWidth, Width, Height);
    MatrixSin(Dest, DestLineWidth, Width, Height);
  end;
end;

procedure MatrixCosTo(Dest: PSingle; const DestLineWidth: NativeInt;
  Src: PSingle; const SrcLineWidth: NativeInt; Width, Height: NativeInt);
begin
  if gCosRow <> nil then
    ApplyUnaryRowTo(Dest, DestLineWidth, Src, SrcLineWidth, Width, Height, gCosRow, 3)
  else
  begin
    MatrixCopy(Dest, DestLineWidth, Src, SrcLineWidth, Width, Height);
    MatrixCos(Dest, DestLineWidth, Width, Height);
  end;
end;

procedure MatrixExpTo(Dest: PSingle; const DestLineWidth: NativeInt;
  Src: PSingle; const SrcLineWidth: NativeInt; Width, Height: NativeInt);
begin
  if gExpRow <> nil then
    ApplyExpScaledRowTo(Dest, DestLineWidth, Src, SrcLineWidth, Width, Height,
      gExpRow, @cTrigOne)
  else
  begin
    MatrixCopy(Dest, DestLineWidth, Src, SrcLineWidth, Width, Height);
    MatrixExp(Dest, DestLineWidth, Width, Height);
  end;
end;

procedure MatrixLnTo(Dest: PSingle; const DestLineWidth: NativeInt;
  Src: PSingle; const SrcLineWidth: NativeInt; Width, Height: NativeInt);
begin
  if gLogRow <> nil then
    ApplyLogScaledRowTo(Dest, DestLineWidth, Src, SrcLineWidth, Width, Height,
      gLogRow, @cTrigOne)
  else
  begin
    MatrixCopy(Dest, DestLineWidth, Src, SrcLineWidth, Width, Height);
    MatrixLn(Dest, DestLineWidth, Width, Height);
  end;
end;

procedure MatrixLogTo(Dest: PSingle; const DestLineWidth: NativeInt;
  Src: PSingle; const SrcLineWidth: NativeInt; Width, Height: NativeInt);
begin
  MatrixLnTo(Dest, DestLineWidth, Src, SrcLineWidth, Width, Height);
end;

procedure MatrixLog2To(Dest: PSingle; const DestLineWidth: NativeInt;
  Src: PSingle; const SrcLineWidth: NativeInt; Width, Height: NativeInt);
begin
  if gLogRow <> nil then
    ApplyLogScaledRowTo(Dest, DestLineWidth, Src, SrcLineWidth, Width, Height,
      gLogRow, @cTrigLog2EF)
  else
  begin
    MatrixCopy(Dest, DestLineWidth, Src, SrcLineWidth, Width, Height);
    MatrixLog2(Dest, DestLineWidth, Width, Height);
  end;
end;

procedure MatrixLog10To(Dest: PSingle; const DestLineWidth: NativeInt;
  Src: PSingle; const SrcLineWidth: NativeInt; Width, Height: NativeInt);
begin
  if gLogRow <> nil then
    ApplyLogScaledRowTo(Dest, DestLineWidth, Src, SrcLineWidth, Width, Height,
      gLogRow, @cTrigLog10E)
  else
  begin
    MatrixCopy(Dest, DestLineWidth, Src, SrcLineWidth, Width, Height);
    MatrixLog10(Dest, DestLineWidth, Width, Height);
  end;
end;

procedure MatrixTanhTo(Dest: PSingle; const DestLineWidth: NativeInt;
  Src: PSingle; const SrcLineWidth: NativeInt; Width, Height: NativeInt);
begin
  if gTanhRow <> nil then
    ApplyUnaryRowTo(Dest, DestLineWidth, Src, SrcLineWidth, Width, Height, gTanhRow, 6)
  else
  begin
    MatrixCopy(Dest, DestLineWidth, Src, SrcLineWidth, Width, Height);
    MatrixTanh(Dest, DestLineWidth, Width, Height);
  end;
end;

procedure MatrixAtanTo(Dest: PSingle; const DestLineWidth: NativeInt;
  Src: PSingle; const SrcLineWidth: NativeInt; Width, Height: NativeInt);
begin
  if gAtanRow <> nil then
    ApplyUnaryRowTo(Dest, DestLineWidth, Src, SrcLineWidth, Width, Height, gAtanRow, 7)
  else
  begin
    MatrixCopy(Dest, DestLineWidth, Src, SrcLineWidth, Width, Height);
    MatrixAtan(Dest, DestLineWidth, Width, Height);
  end;
end;

procedure MatrixExp2To(Dest: PSingle; const DestLineWidth: NativeInt;
  Src: PSingle; const SrcLineWidth: NativeInt; Width, Height: NativeInt);
begin
  if gExpRow <> nil then
    ApplyExpScaledRowTo(Dest, DestLineWidth, Src, SrcLineWidth, Width, Height,
      gExpRow, @cTrigLn2)
  else
  begin
    MatrixCopy(Dest, DestLineWidth, Src, SrcLineWidth, Width, Height);
    MatrixExp2Composed(Dest, DestLineWidth, Width, Height);
  end;
end;

procedure MatrixExpm1To(Dest: PSingle; const DestLineWidth: NativeInt;
  Src: PSingle; const SrcLineWidth: NativeInt; Width, Height: NativeInt);
begin
  if gExpm1Row <> nil then
    ApplyUnaryRowTo(Dest, DestLineWidth, Src, SrcLineWidth, Width, Height, gExpm1Row, 9)
  else
  begin
    MatrixCopy(Dest, DestLineWidth, Src, SrcLineWidth, Width, Height);
    MatrixExpm1Composed(Dest, DestLineWidth, Width, Height);
  end;
end;

procedure MatrixLog1pTo(Dest: PSingle; const DestLineWidth: NativeInt;
  Src: PSingle; const SrcLineWidth: NativeInt; Width, Height: NativeInt);
begin
  if gLog1pRow <> nil then
    ApplyUnaryRowTo(Dest, DestLineWidth, Src, SrcLineWidth, Width, Height, gLog1pRow, 10)
  else
  begin
    MatrixCopy(Dest, DestLineWidth, Src, SrcLineWidth, Width, Height);
    MatrixLog1pComposed(Dest, DestLineWidth, Width, Height);
  end;
end;

procedure MatrixTanTo(Dest: PSingle; const DestLineWidth: NativeInt;
  Src: PSingle; const SrcLineWidth: NativeInt; Width, Height: NativeInt);
begin
  if gTanRow <> nil then
    ApplyUnaryRowTo(Dest, DestLineWidth, Src, SrcLineWidth, Width, Height, gTanRow, 11)
  else
  begin
    MatrixCopy(Dest, DestLineWidth, Src, SrcLineWidth, Width, Height);
    MatrixTanComposed(Dest, DestLineWidth, Width, Height);
  end;
end;

procedure MatrixAsinTo(Dest: PSingle; const DestLineWidth: NativeInt;
  Src: PSingle; const SrcLineWidth: NativeInt; Width, Height: NativeInt);
begin
  MatrixCopy(Dest, DestLineWidth, Src, SrcLineWidth, Width, Height);
  MatrixAsin(Dest, DestLineWidth, Width, Height);
end;

procedure MatrixAcosTo(Dest: PSingle; const DestLineWidth: NativeInt;
  Src: PSingle; const SrcLineWidth: NativeInt; Width, Height: NativeInt);
begin
  MatrixCopy(Dest, DestLineWidth, Src, SrcLineWidth, Width, Height);
  MatrixAcos(Dest, DestLineWidth, Width, Height);
end;

procedure MatrixSinhTo(Dest: PSingle; const DestLineWidth: NativeInt;
  Src: PSingle; const SrcLineWidth: NativeInt; Width, Height: NativeInt);
begin
  if gSinhCoshRow <> nil then
    ApplySinhCoshRowTo(Dest, DestLineWidth, Src, SrcLineWidth, Width, Height,
      gSinhCoshRow, 14, False)
  else
  begin
    MatrixCopy(Dest, DestLineWidth, Src, SrcLineWidth, Width, Height);
    MatrixSinhComposed(Dest, DestLineWidth, Width, Height);
  end;
end;

procedure MatrixCoshTo(Dest: PSingle; const DestLineWidth: NativeInt;
  Src: PSingle; const SrcLineWidth: NativeInt; Width, Height: NativeInt);
begin
  if gSinhCoshRow <> nil then
    ApplySinhCoshRowTo(Dest, DestLineWidth, Src, SrcLineWidth, Width, Height,
      gSinhCoshRow, 15, True)
  else
  begin
    MatrixCopy(Dest, DestLineWidth, Src, SrcLineWidth, Width, Height);
    MatrixCoshComposed(Dest, DestLineWidth, Width, Height);
  end;
end;

procedure MatrixAsinhTo(Dest: PSingle; const DestLineWidth: NativeInt;
  Src: PSingle; const SrcLineWidth: NativeInt; Width, Height: NativeInt);
begin
  if gAsinhRow <> nil then
    ApplyUnaryRowTo(Dest, DestLineWidth, Src, SrcLineWidth, Width, Height, gAsinhRow, 16)
  else
  begin
    MatrixCopy(Dest, DestLineWidth, Src, SrcLineWidth, Width, Height);
    MatrixAsinhComposed(Dest, DestLineWidth, Width, Height);
  end;
end;

procedure MatrixAcoshTo(Dest: PSingle; const DestLineWidth: NativeInt;
  Src: PSingle; const SrcLineWidth: NativeInt; Width, Height: NativeInt);
begin
  if gAcoshRow <> nil then
    ApplyUnaryRowTo(Dest, DestLineWidth, Src, SrcLineWidth, Width, Height, gAcoshRow, 17)
  else
  begin
    MatrixCopy(Dest, DestLineWidth, Src, SrcLineWidth, Width, Height);
    MatrixAcoshComposed(Dest, DestLineWidth, Width, Height);
  end;
end;

procedure MatrixAtanhTo(Dest: PSingle; const DestLineWidth: NativeInt;
  Src: PSingle; const SrcLineWidth: NativeInt; Width, Height: NativeInt);
begin
  if gAtanhRow <> nil then
    ApplyUnaryRowTo(Dest, DestLineWidth, Src, SrcLineWidth, Width, Height, gAtanhRow, 18)
  else
  begin
    MatrixCopy(Dest, DestLineWidth, Src, SrcLineWidth, Width, Height);
    MatrixAtanhComposed(Dest, DestLineWidth, Width, Height);
  end;
end;

procedure MatrixCbrtTo(Dest: PSingle; const DestLineWidth: NativeInt;
  Src: PSingle; const SrcLineWidth: NativeInt; Width, Height: NativeInt);
begin
  if gCbrtRow <> nil then
    ApplyUnaryRowTo(Dest, DestLineWidth, Src, SrcLineWidth, Width, Height, gCbrtRow, 19)
  else
  begin
    MatrixCopy(Dest, DestLineWidth, Src, SrcLineWidth, Width, Height);
    MatrixCbrtComposed(Dest, DestLineWidth, Width, Height);
  end;
end;

// reductions

function MinMaxOp(mt: PSingle; width, height: NativeInt; const LineWidth: NativeInt; kernel: TMatrixMinMaxKernel; op, absMode: Byte): Single;
var bulk, x, y, id: NativeInt; v: Single; have: Boolean;
begin
  if (width <= 0) or (height <= 0) then exit(0);

  if kernel = nil then
  begin
    Result := RefMinMax(mt, width, height, LineWidth, op, absMode);
    exit;
  end;

  bulk := width and not 3;
  have := False;
  Result := 0;

  if bulk > 0 then
  begin
    Result := kernel(mt, bulk, height, LineWidth);
    have := True;
  end;

  // fold the columns the kernel did not cover
  for y := 0 to height - 1 do
  begin
    id := (y*LineWidth) div sizeof(Single);
    for x := bulk to width - 1 do
    begin
      v := mt[x+id];
      if absMode = 1 then v := Abs(v);
      if not have then
      begin
        Result := v;
        have := True;
      end
      else if op = 0 then
      begin
        if v > Result then Result := v;
      end
      else if v < Result then Result := v;
    end;
  end;
end;

function MatrixMax(mt: PSingle; width, height: NativeInt; const LineWidth: NativeInt): Single;
begin
  Result := MinMaxOp(mt, width, height, LineWidth, gMax, 0, 0);
end;

function MatrixMin(mt: PSingle; width, height: NativeInt; const LineWidth: NativeInt): Single;
begin
  Result := MinMaxOp(mt, width, height, LineWidth, gMin, 1, 0);
end;

function MatrixAbsMax(mt: PSingle; width, height: NativeInt; const LineWidth: NativeInt): Single;
begin
  Result := MinMaxOp(mt, width, height, LineWidth, gAbsMax, 0, 1);
end;

function MatrixAbsMin(mt: PSingle; width, height: NativeInt; const LineWidth: NativeInt): Single;
begin
  Result := MinMaxOp(mt, width, height, LineWidth, gAbsMin, 1, 1);
end;

procedure MatrixSum(dest: PSingle; destLineWidth: NativeInt; Src: PSingle; srcLineWidth: NativeInt; width, height: NativeInt; RowWise: Boolean);
var kernel: TMatrixReduceKernel;
begin
  if (width <= 0) or (height <= 0) then exit;

  // Both sum kernels handle a reduction length that is not a whole number of
  // lanes, so no parity test is needed here.
  if RowWise then kernel := gSumRow else kernel := gSumCol;

  if kernel = nil then
    RefSumMean(dest, destLineWidth, Src, srcLineWidth, width, height, RowWise, False)
  else
    kernel(dest, destLineWidth, Src, srcLineWidth, width, height);
end;

procedure MatrixMean(dest: PSingle; destLineWidth: NativeInt; Src: PSingle; srcLineWidth: NativeInt; width, height: NativeInt; RowWise: Boolean);
var kernel: TMatrixReduceKernel;
begin
  if (width <= 0) or (height <= 0) then exit;

  // both mean kernels reduce over one extent with a vector loop plus a scalar
  // tail, so no extent has to be lane aligned
  if RowWise then kernel := gMeanRow else kernel := gMeanCol;

  if kernel = nil then
    RefSumMean(dest, destLineWidth, Src, srcLineWidth, width, height, RowWise, True)
  else
    kernel(dest, destLineWidth, Src, srcLineWidth, width, height);
end;

function MatrixElementwiseNorm2(dest: PSingle; LineWidth: NativeInt; Width, height: NativeInt; doSqrt: Boolean): Single;
begin
  if (Width <= 0) or (height <= 0) then exit(0);

  // the kernels sum the squares of every column themselves, so the root is taken
  // once here and no column is folded in twice
  if gNorm2 = nil then
    Result := RefNorm2(dest, LineWidth, Width, height, doSqrt)
  else
  begin
    Result := gNorm2(dest, LineWidth, Width, height);
    if doSqrt then Result := Sqrt(Result);
  end;
end;

procedure MatrixNormalize(dest: PSingle; destLineWidth: NativeInt; Src: PSingle; srcLineWidth: NativeInt; width, height: NativeInt; RowWise: Boolean);
var kernel: TMatrixReduceKernel;
begin
  if (width <= 0) or (height <= 0) then exit;

  // the kernels zero a zero norm, so the empty matrix case above is the only
  // precondition
  if RowWise then kernel := gNormalizeRow else kernel := gNormalizeCol;

  if kernel = nil then
    RefNormalize(dest, destLineWidth, Src, srcLineWidth, width, height, RowWise)
  else
    kernel(dest, destLineWidth, Src, srcLineWidth, width, height);
end;

// structure

procedure MatrixTranspose(dest: PSingle; const destLineWidth: NativeInt; mt: PSingle; const LineWidth: NativeInt; width, height: NativeInt);
begin
  if (width <= 0) or (height <= 0) then exit;

  // the EvenW/EvenH variants need both dimensions to be lane aligned
  if (gTranspose = nil) or ((width and 3) <> 0) or ((height and 3) <> 0) then
    RefTranspose(dest, destLineWidth, mt, LineWidth, width, height)
  else
    gTranspose(dest, destLineWidth, mt, LineWidth, width, height);
end;

procedure MatrixTransposeInplace(mt: PSingle; const LineWidth: NativeInt; N: NativeInt);
begin
  if N <= 1 then exit;

  if gTransposeInplace = nil then
    RefTransposeInplace(mt, LineWidth, N)
  else
    gTransposeInplace(mt, LineWidth, N);
end;

// products

procedure MatrixMult(dest: PSingle; const destLineWidth: NativeInt; mt1, mt2: PSingle; width1: NativeInt; height1: NativeInt; width2: NativeInt; height2: NativeInt; const LineWidth1, LineWidth2: NativeInt);
begin
  if (width1 <= 0) or (height1 <= 0) or (width2 <= 0) or (height2 <= 0) then exit;

  // the EvenW1EvenW2 variants need both loop dimensions to be lane aligned
  if (gMult = nil) or ((width1 and 3) <> 0) or ((width2 and 3) <> 0) then
    RefMult(dest, destLineWidth, mt1, mt2, width1, height1, width2, height2, LineWidth1, LineWidth2)
  else
    gMult(dest, destLineWidth, mt1, mt2, width1, height1, width2, height2, LineWidth1, LineWidth2);
end;

procedure MatrixMtxVecMult(dest: PSingle; destLineWidth: NativeInt; mt1, v: PSingle; LineWidthMT, LineWidthV: NativeInt; width, height: NativeInt; alpha, beta: Single);
begin
  if (width <= 0) or (height <= 0) then exit;

  if gMtxVecMult = nil then
    RefMtxVecMult(dest, destLineWidth, mt1, v, LineWidthMT, LineWidthV, width, height, alpha, beta)
  else
    gMtxVecMult(dest, destLineWidth, mt1, v, LineWidthMT, LineWidthV, width, height, alpha, beta);
end;

procedure MatrixMtxVecMultT(dest: PSingle; destLineWidth: NativeInt; mt1, v: PSingle; LineWidthMT, LineWidthV: NativeInt; width, height: NativeInt; alpha, beta: Single);
begin
  if (width <= 0) or (height <= 0) then exit;

  if gMtxVecMultT = nil then
    RefMtxVecMultT(dest, destLineWidth, mt1, v, LineWidthMT, LineWidthV, width, height, alpha, beta)
  else
    gMtxVecMultT(dest, destLineWidth, mt1, v, LineWidthMT, LineWidthV, width, height, alpha, beta);
end;

function MatrixVecDotMult(x: PSingle; incX: NativeInt; y: PSingle; incY: NativeInt; N: NativeInt): Single;
begin
  Result := 0;
  if N <= 0 then exit;

  if (incX = sizeof(Single)) and (incY = sizeof(Single)) then
  begin
    if ((NativeUInt(x) and $0F) = 0) and ((NativeUInt(y) and $0F) = 0) and (gDotMultAligned <> nil) then
      Result := gDotMultAligned(x, y, N)
    else if gDotMultUnAligned <> nil then
      Result := gDotMultUnAligned(x, y, N)
    else
      Result := RefDotMult(x, incX, y, incY, N);
  end
  else if ((incX and 3) = 0) and ((incY and 3) = 0) and (gDotMultUneven <> nil) then
    Result := gDotMultUneven(x, y, incX, incY, N)
  else
    Result := RefDotMult(x, incX, y, incY, N);
end;

procedure MatrixRank1Update(A: PSingle; const LineWidthA: NativeInt; width, height: NativeInt; X, Y: PSingle; incX, incY: NativeInt; alpha: Single);
begin
  if (width <= 0) or (height <= 0) then exit;

  if (incX = sizeof(Single)) and (incY = sizeof(Single)) then
  begin
    // ASMRank1UpdateSeqAligned loads with movaps, so it needs the matrix base, the
    // matrix line width and Y to be 16 byte aligned - X is only read with movss.
    if ((NativeUInt(A) and $0F) = 0) and ((LineWidthA and $0F) = 0) and
       ((NativeUInt(Y) and $0F) = 0) and (gRank1SeqAligned <> nil) then
      gRank1SeqAligned(A, LineWidthA, width, height, X, Y, incX, incY, alpha)
    else if gRank1Seq <> nil then
      gRank1Seq(A, LineWidthA, width, height, X, Y, incX, incY, alpha)
    else
      RefRank1(A, LineWidthA, width, height, X, Y, incX, incY, alpha);
  end
  else if ((incX and 3) = 0) and ((incY and 3) = 0) and (gRank1NonSeq <> nil) then
    gRank1NonSeq(A, LineWidthA, width, height, X, Y, incX, incY, alpha)
  else
    RefRank1(A, LineWidthA, width, height, X, Y, incX, incY, alpha);
end;

// plane rotations

// rows: the pairs are (x, x + 1) inside a row, C/S are indexed by x

procedure RefPlaneRotRow(width, height: NativeInt; A: PSingle; const LineWidthA: NativeInt; C, S: PConstSingleArr; backward: Boolean);
var x, y, i: NativeInt; u, t, cv, sv: Single;
begin
  if (width < 2) or (height < 1) then exit;

  for y := 0 to height - 1 do
  begin
    i := (y*LineWidthA) div sizeof(Single);
    if backward then
    begin
      x := width - 2;
      while x >= 0 do
      begin
        u := A[x+i]; t := A[x+1+i]; cv := C^[x]; sv := S^[x];
        A[x+i] := u*cv + t*sv;
        A[x+1+i] := t*cv - u*sv;
        dec(x);
      end;
    end
    else
      for x := 0 to width - 2 do
      begin
        u := A[x+i]; t := A[x+1+i]; cv := C^[x]; sv := S^[x];
        A[x+i] := u*cv + t*sv;
        A[x+1+i] := t*cv - u*sv;
      end;
  end;
end;

// columns: the pairs are (y, y + 1) inside a column, C/S indexed by y
procedure RefPlaneRotCol(width, height: NativeInt; A: PSingle; const LineWidthA: NativeInt; C, S: PConstSingleArr; backward: Boolean);
var x, y, i, j: NativeInt; u, t, cv, sv: Single;
begin
  if (width < 1) or (height < 2) then exit;

  for x := 0 to width - 1 do
  begin
    if backward then
    begin
      y := height - 2;
      while y >= 0 do
      begin
        i := (y*LineWidthA) div sizeof(Single);
        j := ((y+1)*LineWidthA) div sizeof(Single);
        u := A[x+i]; t := A[x+j]; cv := C^[y]; sv := S^[y];
        A[x+i] := u*cv + t*sv;
        A[x+j] := t*cv - u*sv;
        dec(y);
      end;
    end
    else
      for y := 0 to height - 2 do
      begin
        i := (y*LineWidthA) div sizeof(Single);
        j := ((y+1)*LineWidthA) div sizeof(Single);
        u := A[x+i]; t := A[x+j]; cv := C^[y]; sv := S^[y];
        A[x+i] := u*cv + t*sv;
        A[x+j] := t*cv - u*sv;
      end;
  end;
end;

procedure ApplyPlaneRotSeqRVB(width, height: NativeInt; A: PSingle; const LineWidthA: NativeInt; C, S: PConstSingleArr);
begin
  if gRotRVB = nil then RefPlaneRotRow(width, height, A, LineWidthA, C, S, True)
  else gRotRVB(width, height, A, LineWidthA, C, S);
end;

procedure ApplyPlaneRotSeqRVF(width, height: NativeInt; A: PSingle; const LineWidthA: NativeInt; C, S: PConstSingleArr);
begin
  if gRotRVF = nil then RefPlaneRotRow(width, height, A, LineWidthA, C, S, False)
  else gRotRVF(width, height, A, LineWidthA, C, S);
end;

procedure ApplyPlaneRotSeqLVB(width, height: NativeInt; A: PSingle; const LineWidthA: NativeInt; C, S: PConstSingleArr);
begin
  if gRotLVB = nil then RefPlaneRotCol(width, height, A, LineWidthA, C, S, True)
  else gRotLVB(width, height, A, LineWidthA, C, S);
end;

procedure ApplyPlaneRotSeqLVF(width, height: NativeInt; A: PSingle; const LineWidthA: NativeInt; C, S: PConstSingleArr);
begin
  if gRotLVF = nil then RefPlaneRotCol(width, height, A, LineWidthA, C, S, False)
  else gRotLVF(width, height, A, LineWidthA, C, S);
end;

procedure MatrixRotate(N: NativeInt; DX: PSingle; const LineWidthDX: NativeInt; DY: PSingle; LineWidthDY: NativeInt; const c, s: Single);
var i, ix, iy: NativeInt; u, t: Single;
begin
  if N <= 0 then exit;

  if gMatrixRotate <> nil then
  begin
    gMatrixRotate(N, DX, LineWidthDX, DY, LineWidthDY, c, s);
    exit;
  end;

  for i := 0 to N - 1 do
  begin
    ix := (i*LineWidthDX) div sizeof(Single);
    iy := (i*LineWidthDY) div sizeof(Single);
    u := DX[ix];
    t := DY[iy];
    DX[ix] := u*c + t*s;
    DY[iy] := t*c - u*s;
  end;
end;

// distance matrices

procedure MtxDistanceSqr(dist: PSingle; LineWidthDist: NativeInt; X, Y: PSingle; xLen, yLen: NativeInt);
begin
  if (xLen <= 0) or (yLen <= 0) then exit;

  if gDistSqr = nil then RefDistance(dist, LineWidthDist, X, Y, xLen, yLen, False)
  else gDistSqr(dist, LineWidthDist, X, Y, xLen, yLen);
end;

procedure MtxDistanceAbs(dist: PSingle; LineWidthDist: NativeInt; X, Y: PSingle; xLen, yLen: NativeInt);
begin
  if (xLen <= 0) or (yLen <= 0) then exit;

  if gDistAbs = nil then RefDistance(dist, LineWidthDist, X, Y, xLen, yLen, True)
  else gDistAbs(dist, LineWidthDist, X, Y, xLen, yLen);
end;

initialization
  InitMathFunctions(GetBestCPUInstrType, False);

end.
