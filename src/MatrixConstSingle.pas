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


unit MatrixConstSingle;

// ##############################################
// #### Constants for the mathematic utilities
// ##############################################

interface

{$MODE OBJFPC}{$H+}

{$IF FPC_FULLVERSION >= 30301}
  { Function references do not exist in FPC 3.2.x. The old guard was `> 30203`, which is true for
    3.2.4 (30204) and made the compiler emit `Illegal compiler switch "FUNCTIONREFERENCES+"` and then
    `Identifier not found "reference"`. Measured on FPC 3.2.4: both messages, verbatim. The feature
    arrived in 3.3.1, so the test is the version it actually exists in - not "newer than 3.2.3". }  
  {$MODESWITCH FUNCTIONREFERENCES}
  {$MODESWITCH ANONYMOUSFUNCTIONS}
  {$DEFINE ANONMETHODS}  
{$ENDIF}

uses SysUtils, Types;

type
  TLinEquResult = (leOk, leSingular);
  TSVDResult = (srOk, srNoConvergence);
  TCholeskyResult = (crOk, crNoPositiveDefinite);
  TLinEquProgress = procedure(Progress : Integer) of Object;
  TLinEquProgressWOObj = procedure(Progress : Integer);
  TMtxProgress = procedure(Sender : TObject; progress : integer) of Object;

 type
   TXMMArr = Array[0..1] of double;
   PXMMArr = ^TXMMArr;

   TYMMArr = Array[0..3] of double;
   PYMMArr = ^TYMMArr;

   TZMMArr = Array[0..7] of double;
   PZMMArr = ^TZMMArr;

   TMeanVarRec = record
     aMean : double;
     aVar : double;
   end;

   TComplex = record
     real : double;
     imag : double;
   end;
   PComplex = ^TComplex;
   TComplexDynArray = Array of TComplex;

   TConstPDoubleArr = Array[0..MaxInt div sizeof(double) - 1] of PDouble;
   PPConstDoubleArr = ^TConstPDoubleArr;

// 32-bit constants for the kernels: anything read with movss/vbroadcastss must be
// 4 bytes wide, anything read with movups/vmovups 16/32 bytes, and a lane mask
// needs one 32-bit element per lane.
const cDefEpsilon : single = 1e-20;
      cMinusOne : single = -1;
      cOne : single = 1;
      cOnes : Array[0..3] of single = (1, 1, 1, 1);
      cDivBy2 : Array[0..3] of single = (0.5, 0.5, 0.5, 0.5);

      // One $7FFFFFFF per Single lane: `andps` with this is abs().
      cAbsMask : Array[0..3] of LongWord = ($7FFFFFFF, $7FFFFFFF, $7FFFFFFF, $7FFFFFFF);
      cAbsMask8 : Array[0..7] of LongWord = ($7FFFFFFF, $7FFFFFFF, $7FFFFFFF, $7FFFFFFF,
                                            $7FFFFFFF, $7FFFFFFF, $7FFFFFFF, $7FFFFFFF);
      // Sign bit of lane 0 only: `xorps` with this negates a two element vector
      // held in [-x, y].
      cMulM1Bits : Array[0..3] of LongWord = ($80000000, 0, 0, 0);

      cNegMaxSingle : single = -3.4028234e38;
      cMaxSingle : single = 3.4028234e38;
      cNegMaxSingles : Array[0..3] of single = (-3.4028234e38, -3.4028234e38,
                                                 -3.4028234e38, -3.4028234e38);
      cMaxSingles : Array[0..3] of single = (3.4028234e38, 3.4028234e38,
                                              3.4028234e38, 3.4028234e38);

      // ############################################################
      // #### Transcendental kernel constants (sin, cos, exp, log, tanh)
      // ############################################################
      // The scalar coefficients are broadcast with `vbroadcastss` (AVX) or
      // `movss` + `shufps` (SSE). The arrays are one 32-bit element per lane and
      // are read with unaligned vector loads, so the masks must stay 4/8 wide.
      //
      // Sine/cosine: Cephes coefficients and the 3 term Cody-Waite reduction of
      // avx_mathfun.h / sse_mathfun.h (zlib licence, see NOTICE).
      cTrigOne        : single = 1.0;
      cTrigHalf       : single = 0.5;
      cTrigTwo        : single = 2.0;
      cTrigMagicRound : single = 12582912.0;   // 1.5 * 2^23: SSE2 round-to-nearest trick
      cTrigFourOverPi : single = 1.27323954473516;      // 4 / pi
      cTrigDP1        : single = -0.78515625;           // -pi/4, hi
      cTrigDP2        : single = -2.4187564849853515625e-4;
      cTrigDP3        : single = -3.77489497744594108e-8;
      cTrigSinP0      : single = -1.9515295891e-4;
      cTrigSinP1      : single =  8.3321608736e-3;
      cTrigSinP2      : single = -1.6666654611e-1;
      cTrigCosP0      : single =  2.443315711809948e-5;
      cTrigCosP1      : single = -1.388731625493765e-3;
      cTrigCosP2      : single =  4.166664568298827e-2;

      // Exponential: Cephes coefficients, base 2 reduction.
      cTrigLog2EF     : single = 1.44269504088896341;   // log2(e)
      cTrigExpC1      : single = 0.693359375;           // ln 2, hi
      cTrigExpC2      : single = -2.12194440e-4;        // ln 2, lo
      cTrigExpP0      : single = 1.9875691500e-4;
      cTrigExpP1      : single = 1.3981999507e-3;
      cTrigExpP2      : single = 8.3334519073e-3;
      cTrigExpP3      : single = 4.1665795894e-2;
      cTrigExpP4      : single = 1.6666665459e-1;
      cTrigExpP5      : single = 5.0000001201e-1;
      // The polynomial itself only covers |x| <= ~88.4; these are the limits of
      // the 2^n exponent field. Beyond them the result is saturated by a mask.
      cTrigExpHi      : single = 88.3762626647949;     // exp(88.3763) is in the top octave
      cTrigExpLo      : single = -88.3762626647949;
      cTrigExpOver    : single = 88.3762626647949;     // beyond: saturate to +Inf
      cTrigExpUnder   : single = -87.33654475021362;    // ln(FLT_MIN); below: flush to 0

      // Natural logarithm: Cephes coefficients, mantissa in [sqrt(1/2), sqrt(2)).
      cTrigSqrtHalf   : single = 0.707106781186547524;
      cTrigMinNormPos : single = 1.1754943508222875e-38;  // 0x00800000
      cTrigLogP0      : single =  7.0376836292e-2;
      cTrigLogP1      : single = -1.1514610310e-1;
      cTrigLogP2      : single =  1.1676998740e-1;
      cTrigLogP3      : single = -1.2420140846e-1;
      cTrigLogP4      : single =  1.4249322787e-1;
      cTrigLogP5      : single = -1.6668057665e-1;
      cTrigLogP6      : single =  2.0000714765e-1;
      cTrigLogP7      : single = -2.4999993993e-1;
      cTrigLogP8      : single =  3.3333331174e-1;
      cTrigLogQ1      : single = -2.12194440e-4;
      cTrigLogQ2      : single =  0.693359375;

      // atan / atan2: two-interval reduction (tan(pi/8) split) and the odd
      // Taylor polynomial of atan on |u| <= tan(pi/8), degree 15. Verified to
      // 1.6e-8 in Double over [0, 2]; the identities used are
      //   atan(x) = pi/2 - atan(1/x)                 for x > 1
      //   atan(x) = pi/4 + atan((x-1)/(x+1))         for x > tan(pi/8)
      cTrigPi         : single = 3.14159265358979323846;
      cTrigPiOver2    : single = 1.57079632679489661923;
      cTrigPiOver4    : single = 0.78539816339744830962;
      cTrigTanPi8     : single = 0.41421356237309504880;
      cTrigLog10E     : single = 0.43429448190325182765;   // log10(e)
      cTrigAtanP0     : single = -1.0 / 3.0;
      cTrigAtanP1     : single =  1.0 / 5.0;
      cTrigAtanP2     : single = -1.0 / 7.0;
      cTrigAtanP3     : single =  1.0 / 9.0;
      cTrigAtanP4     : single = -1.0 / 11.0;
      cTrigAtanP5     : single =  1.0 / 13.0;
      cTrigAtanP6     : single = -1.0 / 15.0;

      // Lane masks and small integer vectors (one 32-bit element per lane).
      cTrigSign4      : Array[0..3] of LongWord = ($80000000, $80000000, $80000000, $80000000);
      cTrigSign8      : Array[0..7] of LongWord = ($80000000, $80000000, $80000000, $80000000,
                                                  $80000000, $80000000, $80000000, $80000000);
      cTrigInvMant4   : Array[0..3] of LongWord = ($807FFFFF, $807FFFFF, $807FFFFF, $807FFFFF);
      cTrigInvMant8   : Array[0..7] of LongWord = ($807FFFFF, $807FFFFF, $807FFFFF, $807FFFFF,
                                                  $807FFFFF, $807FFFFF, $807FFFFF, $807FFFFF);
      cTrigPosInf4    : Array[0..3] of LongWord = ($7F800000, $7F800000, $7F800000, $7F800000);
      cTrigPosInf8    : Array[0..7] of LongWord = ($7F800000, $7F800000, $7F800000, $7F800000,
                                                  $7F800000, $7F800000, $7F800000, $7F800000);
      cTrigNegInf4    : Array[0..3] of LongWord = ($FF800000, $FF800000, $FF800000, $FF800000);
      cTrigNegInf8    : Array[0..7] of LongWord = ($FF800000, $FF800000, $FF800000, $FF800000,
                                                  $FF800000, $FF800000, $FF800000, $FF800000);
      cTrigI1_4       : Array[0..3] of LongWord = (1, 1, 1, 1);
      cTrigI1_8       : Array[0..7] of LongWord = (1, 1, 1, 1, 1, 1, 1, 1);
      cTrigIInv1_4    : Array[0..3] of LongWord = ($FFFFFFFE, $FFFFFFFE, $FFFFFFFE, $FFFFFFFE);
      cTrigIInv1_8    : Array[0..7] of LongWord = ($FFFFFFFE, $FFFFFFFE, $FFFFFFFE, $FFFFFFFE,
                                                  $FFFFFFFE, $FFFFFFFE, $FFFFFFFE, $FFFFFFFE);
      cTrigI2_4       : Array[0..3] of LongWord = (2, 2, 2, 2);
      cTrigI2_8       : Array[0..7] of LongWord = (2, 2, 2, 2, 2, 2, 2, 2);
      cTrigI4_4       : Array[0..3] of LongWord = (4, 4, 4, 4);
      cTrigI4_8       : Array[0..7] of LongWord = (4, 4, 4, 4, 4, 4, 4, 4);
      cTrigI127_4     : Array[0..3] of LongWord = ($7F, $7F, $7F, $7F);
      cTrigI127_8     : Array[0..7] of LongWord = ($7F, $7F, $7F, $7F, $7F, $7F, $7F, $7F);


type
  TEigenvalueConvergence = (qlOk, qlNoConverge, qlMatrixError);
  TEigenvalueEivecNormalize = ( enNone, enLen, enMaxVal ); // none, normalize to length 1, normalize to max = 1

type
  TMathOperationRes = (moSuccess, moFailure);

type
  TDynArrayofDoubleArray = Array of TDoubleDynArray;

type
  TConstDoubleArr = Array[0..MaxInt div sizeof(double) - 1] of double;
  PConstDoubleArr = ^TConstDoubleArr;

  TConstSingleArr = Array[0..MaxInt div sizeof(single) - 1] of single;
  PConstSingleArr = ^TConstSingleArr;

  TConstComplexArr = Array[0..MaxInt div sizeof(TComplex) - 1] of TComplex;
  PConstComplexArr = ^TConstComplexArr;

type
  TMatrixFunc = procedure(var Value : double);
  TMatrixObjFunc = procedure(var Value : double) of Object;
  TMatrixMtxRefFunc = procedure(var Value : double; const data : PDouble; LineWidth : NativeInt; x, y : NativeInt);
  TMatrixMtxRefObjFunc = procedure(var Value : double; const data : PDouble; LineWidth : NativeInt; x, y : NativeInt) of Object;

  TCplxMatrixFunc = procedure(var Value : TComplex);
  TCplxMatrixObjFunc = procedure(var Value : TComplex) of Object;
  TCplxMatrixMtxRefFunc = procedure(var Value : TComplex; const data : PComplex; LineWidth : NativeInt; x, y : NativeInt);
  TCplxMatrixMtxRefObjFunc = procedure(var Value : TComplex; const data : PComplex; LineWidth : NativeInt; x, y : NativeInt) of Object;


{.$DEFINE ANONMETHODS}

{$IFDEF ANONMETHODS}
  TMatrixFuncRef = reference to procedure(var Value : double);
  TMatrixMtxRefFuncRef = reference to procedure(var Value : double; const data : PDouble; LineWidth : NativeInt; x, y : NativeInt);

  TCplxMatrixFuncRef = reference to procedure(var Value : TComplex);
  TCplxMatrixMtxRefFuncRef = reference to procedure(var Value : TComplex; const data : PComplex; LineWidth : NativeInt; x, y : NativeInt);
{$ENDIF}

function ConvEQUProgress(value : TLinEquProgressWOObj) : TLinEquProgress;


// ###########################################
// #### Matrix multiplication constants
const cStrassenMinSize = 32;
      cCacheMtxSize = 256;
      cCacheBlkSize = 16;
      cSymEigSmallSize = 25;

{$I VsMath_CPU.inc}

type
  TMatrixMultDestOperation = (doNone, doAdd, doSub);


// ###########################################
// #### Creates a pointer to the x, y element of the given matrix (row major)
function GenPtr(const A : PDouble; incX, incY : NativeInt; const LineWidthA : NativeInt) : PDouble;
function GenPtrArr(const A : PDouble; incX, incY : NativeInt; const LineWidthA : NativeInt) : PConstDoubleArr;

// complex version
function CplxGenPtr(const A : PComplex; incX, incY : NativeInt; const LineWidthA : NativeInt) : PComplex; 
function CplxGenPtrArr(const A : PComplex; incX, incY : NativeInt; const LineWidthA : NativeInt) : PConstComplexArr; 


// ###########################################
// #### Sets the pointer to the next available 32bytes alligned address
// note: the function does not check if there is still enough memory allocated and left for this operation!
function AlignPtr32( A : Pointer ) : Pointer; 
function AlignPtr64( A : Pointer ) : Pointer; 

// ###########################################
// #### Complex init
function InitComplex( aReal, aImag : double ) : TComplex;

implementation

function InitComplex( aReal, aImag : double ) : TComplex;
begin
     Result.real := aReal;
     Result.imag := aImag;
end;

function GenPtr(const A : PDouble; incX, incY : NativeInt; const LineWidthA : NativeInt) : PDouble; 
begin
     Result := A;
     inc(Result, incX);
     inc(PByte(Result), incY*LineWidthA);
end;

function GenPtrArr(const A : PDouble; incX, incY : NativeInt; const LineWidthA : NativeInt) : PConstDoubleArr;
begin
     Result := PConstDoubleArr(A);
     Result := @Result^[incX];
     inc(PByte(Result), incY*LineWidthA);
end;

function CplxGenPtr(const A : PComplex; incX, incY : NativeInt; const LineWidthA : NativeInt) : PComplex; 
begin
     Result := A;
     inc(Result, incX);
     inc(PByte(Result), incY*LineWidthA);
end;

function CplxGenPtrArr(const A : PComplex; incX, incY : NativeInt; const LineWidthA : NativeInt) : PConstComplexArr; 
begin
     Result := PConstComplexArr(A);
     Result := @Result^[incX];
     inc(PByte(Result), incY*LineWidthA);
end;

function AlignPtr32( A : Pointer ) : Pointer;
begin
     Result := A;
     if (NativeUint(A) and $1F) <> 0 then
        Result := Pointer( NativeUint(Result) + $20 - NativeUint(Result) and $1F );
end;

function AlignPtr64( A : Pointer ) : Pointer;
begin
     Result := A;
     if (NativeUint(A) and $3F) <> 0 then
        Result := Pointer( NativeUint(Result) + $40 - NativeUint(Result) and $3F );
end;

function ConvEQUProgress(value : TLinEquProgressWOObj) : TLinEquProgress;
var meth : TMethod;
begin
     meth.Data := nil;
     meth.Code := Pointer(@Value);

     Result := TLinEquProgress(meth);
end;

end.
