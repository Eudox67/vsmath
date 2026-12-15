// ###################################################################
// #### This file is part of the vsmath project - a 32-bit, single-
// #### precision (mode objfpc) SIMD math library.
// ####
// #### Copyright 2026 Eudox67. All rights reserved.
// #### Licensed under the Apache License, Version 2.0 - see LICENSE.
// ####
// #### The polynomials, the Cody-Waite range reduction and the exp/log
// #### bit tricks are ported from sse_mathfun.h / avx_mathfun.h (zlib
// #### licence, Julien Pommier / Giovanni Garberoglio), which in turn use
// #### the Cephes coefficients. See NOTICE for the full attribution.
// ###################################################################
unit ASMMatrixTranscendentalOperationsSinglex64;

// #####################################################
// #### Elementwise sin, cos, sincos, exp, log and tanh over a matrix (SSE)
// #####################################################
//
// This is the SSE twin of AVXMatrixTranscendentalOperationsSinglex64 and obeys
// the same contract, with two differences:
//   * Width must be a positive multiple of 4 (one 128-bit lane block per
//     step); the dispatcher scalar-tails 1..3 remaining columns.
//   * The rounding step uses the SSE2 magic constant (x + 1.5*2^23) - 1.5*2^23
//     instead of vroundps, and the lane blends use and/andn/or instead of
//     vblendvps, so the kernels need SSE2 only (the itSSE dispatch level is
//     gated on SSE3, which implies SSE2).
//
// All loads and stores are unaligned (movups), so alignment is never a
// precondition. The caller's MXCSR is masked for the duration of the call and
// restored afterwards, so NaN/Inf/out-of-range arguments cannot raise.

interface

{$MODE OBJFPC}{$H+}

{$I VsMath_CPU.inc}

{$IFDEF CPUX64}

uses MatrixConstSingle;

procedure ASMMatrixSinUnAligned(Dest : PSingle; const LineWidth, Width, Height : NativeInt); assembler;
procedure ASMMatrixSinAligned(Dest : PSingle; const LineWidth, Width, Height : NativeInt);

procedure ASMMatrixCosUnAligned(Dest : PSingle; const LineWidth, Width, Height : NativeInt); assembler;
procedure ASMMatrixCosAligned(Dest : PSingle; const LineWidth, Width, Height : NativeInt);

procedure ASMMatrixSinCosUnAligned(SinDest, CosDest : PSingle; const LineWidth, Width, Height : NativeInt); assembler;
procedure ASMMatrixSinCosAligned(SinDest, CosDest : PSingle; const LineWidth, Width, Height : NativeInt);

procedure ASMMatrixExpUnAligned(Dest : PSingle; const LineWidth, Width, Height : NativeInt); assembler;
procedure ASMMatrixExpAligned(Dest : PSingle; const LineWidth, Width, Height : NativeInt);

procedure ASMMatrixLogUnAligned(Dest : PSingle; const LineWidth, Width, Height : NativeInt); assembler;
procedure ASMMatrixLogAligned(Dest : PSingle; const LineWidth, Width, Height : NativeInt);

procedure ASMMatrixTanhUnAligned(Dest : PSingle; const LineWidth, Width, Height : NativeInt); assembler;
procedure ASMMatrixTanhAligned(Dest : PSingle; const LineWidth, Width, Height : NativeInt);

procedure ASMMatrixAtanUnAligned(Dest : PSingle; const LineWidth, Width, Height : NativeInt); assembler;
procedure ASMMatrixAtanAligned(Dest : PSingle; const LineWidth, Width, Height : NativeInt);

// One contiguous row of atan2(y, x); Count must be a positive multiple of 4.
procedure ASMVecAtan2(Dest, Y, X : PSingle; Count : NativeInt); assembler;

{$ENDIF}

implementation

{$IFDEF CPUX64}

procedure ASMMatrixSinAligned(Dest : PSingle; const LineWidth, Width, Height : NativeInt);
begin
  ASMMatrixSinUnAligned(Dest, LineWidth, Width, Height);
end;

procedure ASMMatrixSinUnAligned(Dest : PSingle; const LineWidth, Width, Height : NativeInt); assembler;
var
   SavedMXCSR, MaskedMXCSR : LongWord;
asm
   {$IFDEF UNIX}
   mov r8, rdx;
   mov r9, rcx;
   mov rcx, rdi;
   mov rdx, rsi;
   {$ENDIF}

   stmxcsr SavedMXCSR;
   mov eax, SavedMXCSR;
   or eax, $1F80;
   mov MaskedMXCSR, eax;
   ldmxcsr MaskedMXCSR;

   // rcx = dest, rdx = line width (bytes), r8 = width (elements), r9 = height
   test r8, r8;
   jle @@done;
   test r9, r9;
   jle @@done;

   pxor xmm9, xmm9;          // permanent zero for pcmpeqd

   @@foryloop:
      mov r10, rcx;
      mov r11, r8;

      @@forxloop:
         movups xmm0, [r10];

         movaps xmm2, xmm0;
         movups xmm14, [rip + cTrigSign4];
         andps xmm2, xmm14;          // sign of the argument
         movups xmm14, [rip + cAbsMask];
         andps xmm0, xmm14;            // |x|

         movss xmm1, [rip + cTrigFourOverPi];
         shufps xmm1, xmm1, 0;
         mulps xmm1, xmm0;                        // y = |x| * 4/pi

         cvttps2dq xmm3, xmm1;
         movups xmm14, [rip + cTrigI1_4];
         paddd xmm3, xmm14;
         movups xmm14, [rip + cTrigIInv1_4];
         pand xmm3, xmm14;
         cvtdq2ps xmm1, xmm3;

         movaps xmm4, xmm3;
         movups xmm14, [rip + cTrigI4_4];
         pand xmm4, xmm14;
         pslld xmm4, 29;                          // swap sign
         movaps xmm5, xmm3;
         movups xmm14, [rip + cTrigI2_4];
         pand xmm5, xmm14;
         pcmpeqd xmm5, xmm9;                      // polynomial mask
         xorps xmm2, xmm4;

         movss xmm4, [rip + cTrigDP1];
         shufps xmm4, xmm4, 0;
         mulps xmm4, xmm1;
         addps xmm0, xmm4;
         movss xmm4, [rip + cTrigDP2];
         shufps xmm4, xmm4, 0;
         mulps xmm4, xmm1;
         addps xmm0, xmm4;
         movss xmm4, [rip + cTrigDP3];
         shufps xmm4, xmm4, 0;
         mulps xmm1, xmm4;
         addps xmm0, xmm1;

         movaps xmm6, xmm0;
         mulps xmm6, xmm6;                        // z = x*x

         movss xmm7, [rip + cTrigCosP0];
         shufps xmm7, xmm7, 0;
         mulps xmm7, xmm6;
         movss xmm10, [rip + cTrigCosP1];
         shufps xmm10, xmm10, 0;
         addps xmm7, xmm10;
         mulps xmm7, xmm6;
         movss xmm10, [rip + cTrigCosP2];
         shufps xmm10, xmm10, 0;
         addps xmm7, xmm10;
         mulps xmm7, xmm6;
         mulps xmm7, xmm6;
         movss xmm10, [rip + cTrigHalf];
         shufps xmm10, xmm10, 0;
         mulps xmm10, xmm6;
         subps xmm7, xmm10;
         movss xmm10, [rip + cTrigOne];
         shufps xmm10, xmm10, 0;
         addps xmm7, xmm10;                       // ycos

         movss xmm8, [rip + cTrigSinP0];
         shufps xmm8, xmm8, 0;
         mulps xmm8, xmm6;
         movss xmm10, [rip + cTrigSinP1];
         shufps xmm10, xmm10, 0;
         addps xmm8, xmm10;
         mulps xmm8, xmm6;
         movss xmm10, [rip + cTrigSinP2];
         shufps xmm10, xmm10, 0;
         addps xmm8, xmm10;
         mulps xmm8, xmm6;
         mulps xmm8, xmm0;
         addps xmm8, xmm0;                        // ysin

         movaps xmm1, xmm5;
         andps xmm1, xmm8;
         movaps xmm10, xmm5;
         andnps xmm10, xmm7;
         orps xmm1, xmm10;
         xorps xmm1, xmm2;

         movups [r10], xmm1;

         add r10, 16;
         sub r11, 4;
         jnz @@forxloop;

      add rcx, rdx;
      dec r9;
      jnz @@foryloop;

   @@done:
   ldmxcsr SavedMXCSR;
end;

procedure ASMMatrixCosAligned(Dest : PSingle; const LineWidth, Width, Height : NativeInt);
begin
  ASMMatrixCosUnAligned(Dest, LineWidth, Width, Height);
end;

procedure ASMMatrixCosUnAligned(Dest : PSingle; const LineWidth, Width, Height : NativeInt); assembler;
var
   SavedMXCSR, MaskedMXCSR : LongWord;
asm
   {$IFDEF UNIX}
   mov r8, rdx;
   mov r9, rcx;
   mov rcx, rdi;
   mov rdx, rsi;
   {$ENDIF}

   stmxcsr SavedMXCSR;
   mov eax, SavedMXCSR;
   or eax, $1F80;
   mov MaskedMXCSR, eax;
   ldmxcsr MaskedMXCSR;

   test r8, r8;
   jle @@done;
   test r9, r9;
   jle @@done;

   pxor xmm9, xmm9;

   @@foryloop:
      mov r10, rcx;
      mov r11, r8;

      @@forxloop:
         movups xmm0, [r10];
         movups xmm14, [rip + cAbsMask];
         andps xmm0, xmm14;

         movss xmm1, [rip + cTrigFourOverPi];
         shufps xmm1, xmm1, 0;
         mulps xmm1, xmm0;

         cvttps2dq xmm3, xmm1;
         movups xmm14, [rip + cTrigI1_4];
         paddd xmm3, xmm14;
         movups xmm14, [rip + cTrigIInv1_4];
         pand xmm3, xmm14;
         cvtdq2ps xmm1, xmm3;

         movups xmm14, [rip + cTrigI2_4];

         psubd xmm3, xmm14;
         movaps xmm4, xmm3;
         movups xmm14, [rip + cTrigI4_4];
         pandn xmm4, xmm14;
         pslld xmm4, 29;
         movaps xmm5, xmm3;
         movups xmm14, [rip + cTrigI2_4];
         pand xmm5, xmm14;
         pcmpeqd xmm5, xmm9;

         movss xmm10, [rip + cTrigDP1];
         shufps xmm10, xmm10, 0;
         mulps xmm10, xmm1;
         addps xmm0, xmm10;
         movss xmm10, [rip + cTrigDP2];
         shufps xmm10, xmm10, 0;
         mulps xmm10, xmm1;
         addps xmm0, xmm10;
         movss xmm10, [rip + cTrigDP3];
         shufps xmm10, xmm10, 0;
         mulps xmm1, xmm10;
         addps xmm0, xmm1;

         movaps xmm6, xmm0;
         mulps xmm6, xmm6;

         movss xmm7, [rip + cTrigCosP0];
         shufps xmm7, xmm7, 0;
         mulps xmm7, xmm6;
         movss xmm10, [rip + cTrigCosP1];
         shufps xmm10, xmm10, 0;
         addps xmm7, xmm10;
         mulps xmm7, xmm6;
         movss xmm10, [rip + cTrigCosP2];
         shufps xmm10, xmm10, 0;
         addps xmm7, xmm10;
         mulps xmm7, xmm6;
         mulps xmm7, xmm6;
         movss xmm10, [rip + cTrigHalf];
         shufps xmm10, xmm10, 0;
         mulps xmm10, xmm6;
         subps xmm7, xmm10;
         movss xmm10, [rip + cTrigOne];
         shufps xmm10, xmm10, 0;
         addps xmm7, xmm10;

         movss xmm8, [rip + cTrigSinP0];
         shufps xmm8, xmm8, 0;
         mulps xmm8, xmm6;
         movss xmm10, [rip + cTrigSinP1];
         shufps xmm10, xmm10, 0;
         addps xmm8, xmm10;
         mulps xmm8, xmm6;
         movss xmm10, [rip + cTrigSinP2];
         shufps xmm10, xmm10, 0;
         addps xmm8, xmm10;
         mulps xmm8, xmm6;
         mulps xmm8, xmm0;
         addps xmm8, xmm0;

         movaps xmm1, xmm5;
         andps xmm1, xmm8;
         movaps xmm10, xmm5;
         andnps xmm10, xmm7;
         orps xmm1, xmm10;
         xorps xmm1, xmm4;

         movups [r10], xmm1;

         add r10, 16;
         sub r11, 4;
         jnz @@forxloop;

      add rcx, rdx;
      dec r9;
      jnz @@foryloop;

   @@done:
   ldmxcsr SavedMXCSR;
end;

procedure ASMMatrixExpAligned(Dest : PSingle; const LineWidth, Width, Height : NativeInt);
begin
  ASMMatrixExpUnAligned(Dest, LineWidth, Width, Height);
end;

procedure ASMMatrixExpUnAligned(Dest : PSingle; const LineWidth, Width, Height : NativeInt); assembler;
var
   SavedMXCSR, MaskedMXCSR : LongWord;
asm
   {$IFDEF UNIX}
   mov r8, rdx;
   mov r9, rcx;
   mov rcx, rdi;
   mov rdx, rsi;
   {$ENDIF}

   stmxcsr SavedMXCSR;
   mov eax, SavedMXCSR;
   or eax, $1F80;
   mov MaskedMXCSR, eax;
   ldmxcsr MaskedMXCSR;

   test r8, r8;
   jle @@done;
   test r9, r9;
   jle @@done;

   @@foryloop:
      mov r10, rcx;
      mov r11, r8;

      @@forxloop:
         movups xmm0, [r10];
         movaps xmm11, xmm0;

         movss xmm1, [rip + cTrigExpHi];
         shufps xmm1, xmm1, 0;
         minps xmm0, xmm1;
         movss xmm1, [rip + cTrigExpLo];
         shufps xmm1, xmm1, 0;
         maxps xmm0, xmm1;

         movss xmm1, [rip + cTrigLog2EF];
         shufps xmm1, xmm1, 0;
         mulps xmm1, xmm0;
         movss xmm3, [rip + cTrigMagicRound];
         shufps xmm3, xmm3, 0;
         addps xmm1, xmm3;
         subps xmm1, xmm3;                        // rounded x*log2(e)
         cvttps2dq xmm2, xmm1;

         movss xmm3, [rip + cTrigExpC1];
         shufps xmm3, xmm3, 0;
         mulps xmm3, xmm1;
         subps xmm0, xmm3;
         movss xmm3, [rip + cTrigExpC2];
         shufps xmm3, xmm3, 0;
         mulps xmm3, xmm1;
         subps xmm0, xmm3;

         movaps xmm4, xmm0;
         mulps xmm4, xmm4;

         movss xmm5, [rip + cTrigExpP0];
         shufps xmm5, xmm5, 0;
         mulps xmm5, xmm0;
         movss xmm6, [rip + cTrigExpP1];
         shufps xmm6, xmm6, 0;
         addps xmm5, xmm6;
         mulps xmm5, xmm0;
         movss xmm6, [rip + cTrigExpP2];
         shufps xmm6, xmm6, 0;
         addps xmm5, xmm6;
         mulps xmm5, xmm0;
         movss xmm6, [rip + cTrigExpP3];
         shufps xmm6, xmm6, 0;
         addps xmm5, xmm6;
         mulps xmm5, xmm0;
         movss xmm6, [rip + cTrigExpP4];
         shufps xmm6, xmm6, 0;
         addps xmm5, xmm6;
         mulps xmm5, xmm0;
         movss xmm6, [rip + cTrigExpP5];
         shufps xmm6, xmm6, 0;
         addps xmm5, xmm6;
         mulps xmm5, xmm4;
         addps xmm5, xmm0;
         movss xmm6, [rip + cTrigOne];
         shufps xmm6, xmm6, 0;
         addps xmm5, xmm6;

         movups xmm14, [rip + cTrigI127_4];

         paddd xmm2, xmm14;
         pslld xmm2, 23;
         mulps xmm5, xmm2;

         // x > ln(2^127.5): +Inf
         movss xmm6, [rip + cTrigExpOver];
         shufps xmm6, xmm6, 0;
         movaps xmm7, xmm6;
         cmpps xmm7, xmm11, 1;                    // over < x
         movaps xmm10, xmm7;
         movups xmm14, [rip + cTrigPosInf4];
         andps xmm10, xmm14;
         movaps xmm8, xmm7;
         andnps xmm8, xmm5;
         orps xmm10, xmm8;
         movaps xmm5, xmm10;

         // x < ln(FLT_MIN): zero
         movss xmm6, [rip + cTrigExpUnder];
         shufps xmm6, xmm6, 0;
         movaps xmm7, xmm11;
         cmpps xmm7, xmm6, 1;                     // x < under
         andnps xmm7, xmm5;
         movaps xmm5, xmm7;

         // NaN propagates
         movaps xmm6, xmm11;
         cmpps xmm6, xmm11, 3;
         orps xmm5, xmm6;

         movups [r10], xmm5;

         add r10, 16;
         sub r11, 4;
         jnz @@forxloop;

      add rcx, rdx;
      dec r9;
      jnz @@foryloop;

   @@done:
   ldmxcsr SavedMXCSR;
end;

procedure ASMMatrixLogAligned(Dest : PSingle; const LineWidth, Width, Height : NativeInt);
begin
  ASMMatrixLogUnAligned(Dest, LineWidth, Width, Height);
end;

procedure ASMMatrixLogUnAligned(Dest : PSingle; const LineWidth, Width, Height : NativeInt); assembler;
var
   SavedMXCSR, MaskedMXCSR : LongWord;
asm
   {$IFDEF UNIX}
   mov r8, rdx;
   mov r9, rcx;
   mov rcx, rdi;
   mov rdx, rsi;
   {$ENDIF}

   stmxcsr SavedMXCSR;
   mov eax, SavedMXCSR;
   or eax, $1F80;
   mov MaskedMXCSR, eax;
   ldmxcsr MaskedMXCSR;

   test r8, r8;
   jle @@done;
   test r9, r9;
   jle @@done;

   @@foryloop:
      mov r10, rcx;
      mov r11, r8;

      @@forxloop:
         movups xmm0, [r10];
         movaps xmm11, xmm0;

         movss xmm1, [rip + cTrigMinNormPos];
         shufps xmm1, xmm1, 0;
         maxps xmm0, xmm1;

         movdqa xmm2, xmm0;
         psrld xmm2, 23;
         movups xmm14, [rip + cTrigInvMant4];
         pand xmm0, xmm14;
         movss xmm3, [rip + cTrigHalf];
         shufps xmm3, xmm3, 0;
         orps xmm0, xmm3;

         movups xmm14, [rip + cTrigI127_4];

         psubd xmm2, xmm14;
         cvtdq2ps xmm2, xmm2;
         movss xmm3, [rip + cTrigOne];
         shufps xmm3, xmm3, 0;
         addps xmm2, xmm3;

         movss xmm4, [rip + cTrigSqrtHalf];
         shufps xmm4, xmm4, 0;
         movaps xmm5, xmm0;
         cmpps xmm5, xmm4, 1;                     // m < sqrt(1/2)
         movaps xmm6, xmm0;
         andps xmm6, xmm5;
         subps xmm0, xmm3;
         movaps xmm7, xmm3;
         andps xmm7, xmm5;
         subps xmm2, xmm7;
         addps xmm0, xmm6;

         movaps xmm6, xmm0;
         mulps xmm6, xmm6;

         movss xmm5, [rip + cTrigLogP0];
         shufps xmm5, xmm5, 0;
         mulps xmm5, xmm0;
         movss xmm7, [rip + cTrigLogP1];
         shufps xmm7, xmm7, 0;
         addps xmm5, xmm7;
         mulps xmm5, xmm0;
         movss xmm7, [rip + cTrigLogP2];
         shufps xmm7, xmm7, 0;
         addps xmm5, xmm7;
         mulps xmm5, xmm0;
         movss xmm7, [rip + cTrigLogP3];
         shufps xmm7, xmm7, 0;
         addps xmm5, xmm7;
         mulps xmm5, xmm0;
         movss xmm7, [rip + cTrigLogP4];
         shufps xmm7, xmm7, 0;
         addps xmm5, xmm7;
         mulps xmm5, xmm0;
         movss xmm7, [rip + cTrigLogP5];
         shufps xmm7, xmm7, 0;
         addps xmm5, xmm7;
         mulps xmm5, xmm0;
         movss xmm7, [rip + cTrigLogP6];
         shufps xmm7, xmm7, 0;
         addps xmm5, xmm7;
         mulps xmm5, xmm0;
         movss xmm7, [rip + cTrigLogP7];
         shufps xmm7, xmm7, 0;
         addps xmm5, xmm7;
         mulps xmm5, xmm0;
         movss xmm7, [rip + cTrigLogP8];
         shufps xmm7, xmm7, 0;
         addps xmm5, xmm7;
         mulps xmm5, xmm0;
         mulps xmm5, xmm6;

         movss xmm7, [rip + cTrigLogQ1];
         shufps xmm7, xmm7, 0;
         mulps xmm7, xmm2;
         addps xmm5, xmm7;

         movss xmm7, [rip + cTrigHalf];
         shufps xmm7, xmm7, 0;
         mulps xmm7, xmm6;
         subps xmm5, xmm7;

         movss xmm7, [rip + cTrigLogQ2];
         shufps xmm7, xmm7, 0;
         mulps xmm7, xmm2;

         addps xmm0, xmm5;
         addps xmm0, xmm7;

         // x < 0 -> NaN; x == 0 -> -Inf
         pxor xmm8, xmm8;
         movaps xmm10, xmm11;
         cmpps xmm10, xmm8, 1;
         orps xmm0, xmm10;

         pxor xmm8, xmm8;
         movaps xmm10, xmm11;
         cmpps xmm10, xmm8, 0;                    // x == 0 (also -0)
         movups xmm9, [rip + cTrigNegInf4];
         movaps xmm8, xmm10;
         andps xmm8, xmm9;
         andnps xmm10, xmm0;
         orps xmm8, xmm10;
         movaps xmm0, xmm8;

         // NaN propagates
         movaps xmm10, xmm11;
         cmpps xmm10, xmm11, 3;
         orps xmm0, xmm10;

         // +Inf -> +Inf
         movups xmm9, [rip + cTrigPosInf4];
         movaps xmm10, xmm11;
         cmpps xmm10, xmm9, 0;
         movaps xmm8, xmm10;
         andps xmm8, xmm9;
         andnps xmm10, xmm0;
         orps xmm8, xmm10;
         movaps xmm0, xmm8;

         movups [r10], xmm0;

         add r10, 16;
         sub r11, 4;
         jnz @@forxloop;

      add rcx, rdx;
      dec r9;
      jnz @@foryloop;

   @@done:
   ldmxcsr SavedMXCSR;
end;

procedure ASMMatrixTanhAligned(Dest : PSingle; const LineWidth, Width, Height : NativeInt);
begin
  ASMMatrixTanhUnAligned(Dest, LineWidth, Width, Height);
end;

procedure ASMMatrixTanhUnAligned(Dest : PSingle; const LineWidth, Width, Height : NativeInt); assembler;
var
   SavedMXCSR, MaskedMXCSR : LongWord;
asm
   {$IFDEF UNIX}
   mov r8, rdx;
   mov r9, rcx;
   mov rcx, rdi;
   mov rdx, rsi;
   {$ENDIF}

   stmxcsr SavedMXCSR;
   mov eax, SavedMXCSR;
   or eax, $1F80;
   mov MaskedMXCSR, eax;
   ldmxcsr MaskedMXCSR;

   test r8, r8;
   jle @@done;
   test r9, r9;
   jle @@done;

   @@foryloop:
      mov r10, rcx;
      mov r11, r8;

      @@forxloop:
         movups xmm0, [r10];
         movaps xmm11, xmm0;
         movups xmm14, [rip + cAbsMask];
         andps xmm0, xmm14;
         addps xmm0, xmm0;

         movss xmm1, [rip + cTrigExpHi];
         shufps xmm1, xmm1, 0;
         minps xmm0, xmm1;
         movss xmm1, [rip + cTrigExpLo];
         shufps xmm1, xmm1, 0;
         maxps xmm0, xmm1;

         movss xmm1, [rip + cTrigLog2EF];
         shufps xmm1, xmm1, 0;
         mulps xmm1, xmm0;
         movss xmm3, [rip + cTrigMagicRound];
         shufps xmm3, xmm3, 0;
         addps xmm1, xmm3;
         subps xmm1, xmm3;
         cvttps2dq xmm2, xmm1;

         movss xmm3, [rip + cTrigExpC1];
         shufps xmm3, xmm3, 0;
         mulps xmm3, xmm1;
         subps xmm0, xmm3;
         movss xmm3, [rip + cTrigExpC2];
         shufps xmm3, xmm3, 0;
         mulps xmm3, xmm1;
         subps xmm0, xmm3;

         movaps xmm4, xmm0;
         mulps xmm4, xmm4;

         movss xmm5, [rip + cTrigExpP0];
         shufps xmm5, xmm5, 0;
         mulps xmm5, xmm0;
         movss xmm6, [rip + cTrigExpP1];
         shufps xmm6, xmm6, 0;
         addps xmm5, xmm6;
         mulps xmm5, xmm0;
         movss xmm6, [rip + cTrigExpP2];
         shufps xmm6, xmm6, 0;
         addps xmm5, xmm6;
         mulps xmm5, xmm0;
         movss xmm6, [rip + cTrigExpP3];
         shufps xmm6, xmm6, 0;
         addps xmm5, xmm6;
         mulps xmm5, xmm0;
         movss xmm6, [rip + cTrigExpP4];
         shufps xmm6, xmm6, 0;
         addps xmm5, xmm6;
         mulps xmm5, xmm0;
         movss xmm6, [rip + cTrigExpP5];
         shufps xmm6, xmm6, 0;
         addps xmm5, xmm6;
         mulps xmm5, xmm4;
         addps xmm5, xmm0;
         movss xmm6, [rip + cTrigOne];
         shufps xmm6, xmm6, 0;
         addps xmm5, xmm6;

         movups xmm14, [rip + cTrigI127_4];

         paddd xmm2, xmm14;
         pslld xmm2, 23;
         mulps xmm5, xmm2;                        // t = exp(2*|x|)

         movss xmm6, [rip + cTrigOne];
         shufps xmm6, xmm6, 0;
         addps xmm5, xmm6;
         addps xmm6, xmm6;
         divps xmm6, xmm5;
         movss xmm5, [rip + cTrigOne];
         shufps xmm5, xmm5, 0;
         subps xmm5, xmm6;

         movaps xmm0, xmm11;
         movups xmm14, [rip + cTrigSign4];
         andps xmm0, xmm14;
         orps xmm5, xmm0;

         movaps xmm6, xmm11;
         cmpps xmm6, xmm11, 3;
         orps xmm5, xmm6;

         movups [r10], xmm5;

         add r10, 16;
         sub r11, 4;
         jnz @@forxloop;

      add rcx, rdx;
      dec r9;
      jnz @@foryloop;

   @@done:
   ldmxcsr SavedMXCSR;
end;

procedure ASMMatrixSinCosAligned(SinDest, CosDest : PSingle; const LineWidth, Width, Height : NativeInt);
begin
  ASMMatrixSinCosUnAligned(SinDest, CosDest, LineWidth, Width, Height);
end;

procedure ASMMatrixSinCosUnAligned(SinDest, CosDest : PSingle; const LineWidth, Width, Height : NativeInt); assembler;
var
   iRSI : NativeInt;
   SavedMXCSR, MaskedMXCSR : LongWord;
asm
   mov r10, Height;
   mov r9, Width;
   mov r8, LineWidth;
   mov rdx, CosDest;
   mov rcx, SinDest;

   stmxcsr SavedMXCSR;
   mov eax, SavedMXCSR;
   or eax, $1F80;
   mov MaskedMXCSR, eax;
   ldmxcsr MaskedMXCSR;

   mov iRSI, rsi;          // saved before the early exits below
   test r9, r9;
   jle @@done;
   test r10, r10;
   jle @@done;

   pxor xmm9, xmm9;

   @@foryloop:
      mov rax, rcx;
      mov rsi, rdx;
      mov r11, r9;

      @@forxloop:
         movups xmm0, [rax];

         movaps xmm2, xmm0;
         movups xmm14, [rip + cTrigSign4];
         andps xmm2, xmm14;
         movups xmm14, [rip + cAbsMask];
         andps xmm0, xmm14;

         movss xmm1, [rip + cTrigFourOverPi];
         shufps xmm1, xmm1, 0;
         mulps xmm1, xmm0;

         cvttps2dq xmm3, xmm1;
         movups xmm14, [rip + cTrigI1_4];
         paddd xmm3, xmm14;
         movups xmm14, [rip + cTrigIInv1_4];
         pand xmm3, xmm14;
         cvtdq2ps xmm1, xmm3;

         movaps xmm4, xmm3;
         movups xmm14, [rip + cTrigI4_4];
         pand xmm4, xmm14;
         pslld xmm4, 29;
         movaps xmm5, xmm3;
         movups xmm14, [rip + cTrigI2_4];
         pand xmm5, xmm14;
         pcmpeqd xmm5, xmm9;
         xorps xmm2, xmm4;

         movups xmm14, [rip + cTrigI2_4];

         psubd xmm3, xmm14;
         movaps xmm4, xmm3;
         movups xmm14, [rip + cTrigI4_4];
         pandn xmm4, xmm14;
         pslld xmm4, 29;

         movss xmm10, [rip + cTrigDP1];
         shufps xmm10, xmm10, 0;
         mulps xmm10, xmm1;
         addps xmm0, xmm10;
         movss xmm10, [rip + cTrigDP2];
         shufps xmm10, xmm10, 0;
         mulps xmm10, xmm1;
         addps xmm0, xmm10;
         movss xmm10, [rip + cTrigDP3];
         shufps xmm10, xmm10, 0;
         mulps xmm1, xmm10;
         addps xmm0, xmm1;

         movaps xmm6, xmm0;
         mulps xmm6, xmm6;

         movss xmm7, [rip + cTrigCosP0];
         shufps xmm7, xmm7, 0;
         mulps xmm7, xmm6;
         movss xmm10, [rip + cTrigCosP1];
         shufps xmm10, xmm10, 0;
         addps xmm7, xmm10;
         mulps xmm7, xmm6;
         movss xmm10, [rip + cTrigCosP2];
         shufps xmm10, xmm10, 0;
         addps xmm7, xmm10;
         mulps xmm7, xmm6;
         mulps xmm7, xmm6;
         movss xmm10, [rip + cTrigHalf];
         shufps xmm10, xmm10, 0;
         mulps xmm10, xmm6;
         subps xmm7, xmm10;
         movss xmm10, [rip + cTrigOne];
         shufps xmm10, xmm10, 0;
         addps xmm7, xmm10;

         movss xmm8, [rip + cTrigSinP0];
         shufps xmm8, xmm8, 0;
         mulps xmm8, xmm6;
         movss xmm10, [rip + cTrigSinP1];
         shufps xmm10, xmm10, 0;
         addps xmm8, xmm10;
         mulps xmm8, xmm6;
         movss xmm10, [rip + cTrigSinP2];
         shufps xmm10, xmm10, 0;
         addps xmm8, xmm10;
         mulps xmm8, xmm6;
         mulps xmm8, xmm0;
         addps xmm8, xmm0;

         movaps xmm10, xmm5;
         andps xmm10, xmm8;
         movaps xmm13, xmm5;
         andnps xmm13, xmm7;
         orps xmm10, xmm13;
         xorps xmm10, xmm2;
         movups [rax], xmm10;

         movaps xmm10, xmm5;
         andps xmm10, xmm7;
         movaps xmm13, xmm5;
         andnps xmm13, xmm8;
         orps xmm10, xmm13;
         xorps xmm10, xmm4;
         movups [rsi], xmm10;

         add rax, 16;
         add rsi, 16;
         sub r11, 4;
         jnz @@forxloop;

      add rcx, r8;
      add rdx, r8;
      dec r10;
      jnz @@foryloop;

   @@done:
   mov rsi, iRSI;
   ldmxcsr SavedMXCSR;
end;

procedure ASMMatrixAtanAligned(Dest : PSingle; const LineWidth, Width, Height : NativeInt);
begin
  ASMMatrixAtanUnAligned(Dest, LineWidth, Width, Height);
end;

procedure ASMMatrixAtanUnAligned(Dest : PSingle; const LineWidth, Width, Height : NativeInt); assembler;
var
   SavedMXCSR, MaskedMXCSR : LongWord;
asm
   {$IFDEF UNIX}
   mov r8, rdx;
   mov r9, rcx;
   mov rcx, rdi;
   mov rdx, rsi;
   {$ENDIF}

   stmxcsr SavedMXCSR;
   mov eax, SavedMXCSR;
   or eax, $1F80;
   mov MaskedMXCSR, eax;
   ldmxcsr MaskedMXCSR;

   test r8, r8;
   jle @@done;
   test r9, r9;
   jle @@done;

   @@foryloop:
      mov r10, rcx;
      mov r11, r8;

      @@forxloop:
         movups xmm0, [r10];
         movaps xmm1, xmm0;
         movups xmm15, [rip + cTrigSign4];
         andps xmm1, xmm15;         // sign of the argument
         movaps xmm2, xmm0;
         movups xmm15, [rip + cAbsMask];
         andps xmm2, xmm15;           // ax = |x|

         // big = ax > 1 (one < ax, ordered)
         movss xmm7, [rip + cTrigOne];
         shufps xmm7, xmm7, 0;
         movaps xmm6, xmm7;
         cmpps xmm6, xmm2, 1;
         movaps xmm9, xmm7;
         divps xmm9, xmm2;                       // 1/ax
         movaps xmm10, xmm6;
         andps xmm10, xmm9;
         movaps xmm9, xmm6;
         andnps xmm9, xmm2;
         orps xmm10, xmm9;
         movaps xmm3, xmm10;                     // r

         // big2 = r > tan(pi/8)
         movss xmm7, [rip + cTrigTanPi8];
         shufps xmm7, xmm7, 0;
         movaps xmm8, xmm7;
         cmpps xmm8, xmm3, 1;
         movss xmm7, [rip + cTrigOne];
         shufps xmm7, xmm7, 0;
         movaps xmm9, xmm3;
         subps xmm9, xmm7;
         movaps xmm10, xmm3;
         addps xmm10, xmm7;
         divps xmm9, xmm10;                      // (r-1)/(r+1)
         movaps xmm10, xmm8;
         andps xmm10, xmm9;
         movaps xmm11, xmm8;
         andnps xmm11, xmm3;
         orps xmm10, xmm11;
         movaps xmm4, xmm10;                     // u

         movaps xmm5, xmm4;
         mulps xmm5, xmm4;                       // z = u*u

         movss xmm10, [rip + cTrigAtanP6];
         shufps xmm10, xmm10, 0;
         mulps xmm10, xmm5;
         movss xmm7, [rip + cTrigAtanP5];
         shufps xmm7, xmm7, 0;
         addps xmm10, xmm7;
         mulps xmm10, xmm5;
         movss xmm7, [rip + cTrigAtanP4];
         shufps xmm7, xmm7, 0;
         addps xmm10, xmm7;
         mulps xmm10, xmm5;
         movss xmm7, [rip + cTrigAtanP3];
         shufps xmm7, xmm7, 0;
         addps xmm10, xmm7;
         mulps xmm10, xmm5;
         movss xmm7, [rip + cTrigAtanP2];
         shufps xmm7, xmm7, 0;
         addps xmm10, xmm7;
         mulps xmm10, xmm5;
         movss xmm7, [rip + cTrigAtanP1];
         shufps xmm7, xmm7, 0;
         addps xmm10, xmm7;
         mulps xmm10, xmm5;
         movss xmm7, [rip + cTrigAtanP0];
         shufps xmm7, xmm7, 0;
         addps xmm10, xmm7;
         mulps xmm10, xmm5;
         mulps xmm10, xmm4;
         addps xmm10, xmm4;                      // atan(u)

         // big2: pi/4 + atan(u)
         movss xmm7, [rip + cTrigPiOver4];
         shufps xmm7, xmm7, 0;
         addps xmm7, xmm10;
         movaps xmm9, xmm8;
         andps xmm9, xmm7;
         movaps xmm11, xmm8;
         andnps xmm11, xmm10;
         orps xmm9, xmm11;
         movaps xmm10, xmm9;

         // big: pi/2 - atan(r)
         movss xmm7, [rip + cTrigPiOver2];
         shufps xmm7, xmm7, 0;
         subps xmm7, xmm10;
         movaps xmm9, xmm6;
         andps xmm9, xmm7;
         movaps xmm11, xmm6;
         andnps xmm11, xmm10;
         orps xmm9, xmm11;

         movups xmm15, [rip + cAbsMask];

         andps xmm9, xmm15;
         orps xmm9, xmm1;                        // copysign(result, x)
         movups [r10], xmm9;

         add r10, 16;
         sub r11, 4;
         jnz @@forxloop;

      add rcx, rdx;
      dec r9;
      jnz @@foryloop;

   @@done:
   ldmxcsr SavedMXCSR;
end;

procedure ASMVecAtan2(Dest, Y, X : PSingle; Count : NativeInt); assembler;
var
   SavedMXCSR, MaskedMXCSR : LongWord;
asm
   mov r10, Count;
   mov r9, X;
   mov r8, Y;
   mov rax, Dest;

   stmxcsr SavedMXCSR;
   mov ecx, SavedMXCSR;
   or ecx, $1F80;
   mov MaskedMXCSR, ecx;
   ldmxcsr MaskedMXCSR;

   test r10, r10;
   jle @@done;

   @@loop:
      movups xmm0, [r9];                       // x
      movups xmm1, [r8];                       // y
      movaps xmm2, xmm0;
      movups xmm15, [rip + cAbsMask];
      andps xmm2, xmm15;            // ax
      movaps xmm3, xmm1;
      movups xmm15, [rip + cAbsMask];
      andps xmm3, xmm15;            // ay
      movaps xmm4, xmm2;
      maxps xmm4, xmm3;                        // mx
      movaps xmm5, xmm2;
      minps xmm5, xmm3;                        // mn
      movaps xmm6, xmm5;
      divps xmm6, xmm4;                        // r = mn/mx

      // mx == 0 -> r = 0
      pxor xmm7, xmm7;
      movaps xmm8, xmm4;
      cmpps xmm8, xmm7, 0;
      andnps xmm8, xmm6;
      movaps xmm6, xmm8;

      // mn == +Inf (both infinite) -> r = 1
      movups xmm9, [rip + cTrigPosInf4];
      movaps xmm8, xmm5;
      cmpps xmm8, xmm9, 0;
      movss xmm10, [rip + cTrigOne];
      shufps xmm10, xmm10, 0;
      movaps xmm11, xmm8;
      andps xmm11, xmm10;
      andnps xmm8, xmm6;
      orps xmm11, xmm8;
      movaps xmm6, xmm11;

      // big2 = r > tan(pi/8) (tan < r)
      movss xmm7, [rip + cTrigTanPi8];
      shufps xmm7, xmm7, 0;
      movaps xmm13, xmm7;
      cmpps xmm13, xmm6, 1;

      // u = big2 ? (r-1)/(r+1) : r
      movss xmm7, [rip + cTrigOne];
      shufps xmm7, xmm7, 0;
      movaps xmm9, xmm6;
      subps xmm9, xmm7;
      movaps xmm10, xmm6;
      addps xmm10, xmm7;
      divps xmm9, xmm10;
      movaps xmm11, xmm13;
      andps xmm11, xmm9;
      movaps xmm12, xmm13;
      andnps xmm12, xmm6;
      orps xmm11, xmm12;
      movaps xmm7, xmm11;                      // u

      movaps xmm8, xmm7;
      mulps xmm8, xmm7;                        // z = u*u

      movss xmm10, [rip + cTrigAtanP6];
      shufps xmm10, xmm10, 0;
      mulps xmm10, xmm8;
      movss xmm9, [rip + cTrigAtanP5];
      shufps xmm9, xmm9, 0;
      addps xmm10, xmm9;
      mulps xmm10, xmm8;
      movss xmm9, [rip + cTrigAtanP4];
      shufps xmm9, xmm9, 0;
      addps xmm10, xmm9;
      mulps xmm10, xmm8;
      movss xmm9, [rip + cTrigAtanP3];
      shufps xmm9, xmm9, 0;
      addps xmm10, xmm9;
      mulps xmm10, xmm8;
      movss xmm9, [rip + cTrigAtanP2];
      shufps xmm9, xmm9, 0;
      addps xmm10, xmm9;
      mulps xmm10, xmm8;
      movss xmm9, [rip + cTrigAtanP1];
      shufps xmm9, xmm9, 0;
      addps xmm10, xmm9;
      mulps xmm10, xmm8;
      movss xmm9, [rip + cTrigAtanP0];
      shufps xmm9, xmm9, 0;
      addps xmm10, xmm9;
      mulps xmm10, xmm8;
      mulps xmm10, xmm7;
      addps xmm10, xmm7;                       // atan(u)

      // big2: pi/4 + atan(u)
      movss xmm9, [rip + cTrigPiOver4];
      shufps xmm9, xmm9, 0;
      addps xmm9, xmm10;
      movaps xmm11, xmm13;
      andps xmm11, xmm9;
      movaps xmm12, xmm13;
      andnps xmm12, xmm10;
      orps xmm11, xmm12;
      movaps xmm10, xmm11;                     // atan(r)

      // angle = ax >= ay ? atan(r) : pi/2 - atan(r)
      movaps xmm9, xmm2;
      cmpps xmm9, xmm3, 1;                     // lt = ax < ay
      movss xmm11, [rip + cTrigPiOver2];
      shufps xmm11, xmm11, 0;
      subps xmm11, xmm10;
      movaps xmm12, xmm9;
      andps xmm12, xmm11;
      movaps xmm14, xmm9;
      andnps xmm14, xmm10;
      orps xmm12, xmm14;
      movaps xmm10, xmm12;

      // x negative (including -0): pi - angle
      movss xmm11, [rip + cTrigPi];
      shufps xmm11, xmm11, 0;
      subps xmm11, xmm10;
      movaps xmm12, xmm0;
      movups xmm15, [rip + cTrigSign4];
      andps xmm12, xmm15;
      psrad xmm12, 31;                         // sign bit -> all ones mask
      movaps xmm14, xmm12;
      andps xmm14, xmm11;
      andnps xmm12, xmm10;
      orps xmm14, xmm12;
      movaps xmm10, xmm14;

      // copysign(angle, y)
      movups xmm15, [rip + cAbsMask];
      andps xmm10, xmm15;
      movaps xmm12, xmm1;
      movups xmm15, [rip + cTrigSign4];
      andps xmm12, xmm15;
      orps xmm10, xmm12;

      // NaN propagates
      movaps xmm11, xmm0;
      cmpps xmm11, xmm0, 3;
      movaps xmm12, xmm1;
      cmpps xmm12, xmm1, 3;
      orps xmm11, xmm12;
      orps xmm10, xmm11;

      movups [rax], xmm10;

      add rax, 16;
      add r8, 16;
      add r9, 16;
      sub r10, 4;
      jnz @@loop;

   @@done:
   ldmxcsr SavedMXCSR;
end;

{$ENDIF}

end.