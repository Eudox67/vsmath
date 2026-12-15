// ###################################################################
// #### This file is part of the vsmath project - a 32-bit, single-
// #### precision (mode objfpc) SIMD math library.
// ####
// #### Copyright 2026 Eudox67. All rights reserved.
// #### Licensed under the Apache License, Version 2.0 - see LICENSE.
// ####
// #### The polynomials, the Cody-Waite range reduction and the exp/log
// #### bit tricks are ported from avx_mathfun.h / sse_mathfun.h (zlib
// #### licence, Julien Pommier / Giovanni Garberoglio), which in turn use
// #### the Cephes coefficients. See NOTICE for the full attribution.
// ###################################################################
unit AVXMatrixTranscendentalOperationsSinglex64;

// #####################################################
// #### Elementwise sin, cos, sincos, exp, log and tanh over a matrix
// #####################################################
//
// Contract of the kernels in this unit:
//   * Width must be a positive multiple of 8 (one AVX2 lane block per step).
//     The caller (MatrixASMDispatchSingle, or a direct caller with a vector)
//     computes the remaining 1..7 columns; these kernels do not carry a scalar
//     tail, because a scalar transcendental would need its own polynomial.
//   * Height rows are visited top down, LineWidth is in bytes and every load
//     and store is unaligned (vmovups), so no alignment is a precondition.
//   * The operations are in place: Dest is read and written.
//   * sin/cos: absolute error ~1e-6 for |x| <= 8192 (the Cephes fast range
//     reduction; arguments above that are not reduced to full precision).
//     NaN propagates, +/-Inf returns NaN.
//   * exp: accurate for -87.3365 <= x <= 88.7228; below that it flushes to
//     zero, above it saturates to +Inf; NaN propagates.
//   * log: natural logarithm. x > 0; x = 0 and x < 0 return NaN (the upstream
//     behaviour), +Inf returns +Inf, NaN propagates. Denormal inputs are
//     clamped to FLT_MIN before the polynomial.
//   * tanh: absolute error ~1e-6; +/-Inf returns +/-1, NaN propagates.

interface

{$MODE OBJFPC}{$H+}

{$I VsMath_CPU.inc}

{$IFDEF CPUX64}

uses MatrixConstSingle;

procedure AVXMatrixSinUnAligned(Dest : PSingle; const LineWidth, Width, Height : NativeInt); assembler;
procedure AVXMatrixSinAligned(Dest : PSingle; const LineWidth, Width, Height : NativeInt);

procedure AVXMatrixCosUnAligned(Dest : PSingle; const LineWidth, Width, Height : NativeInt); assembler;
procedure AVXMatrixCosAligned(Dest : PSingle; const LineWidth, Width, Height : NativeInt);

// sin and cos of the same argument in one pass (it shares the range reduction)
procedure AVXMatrixSinCosUnAligned(SinDest, CosDest : PSingle; const LineWidth, Width, Height : NativeInt); assembler;
procedure AVXMatrixSinCosAligned(SinDest, CosDest : PSingle; const LineWidth, Width, Height : NativeInt);

procedure AVXMatrixExpUnAligned(Dest : PSingle; const LineWidth, Width, Height : NativeInt); assembler;
procedure AVXMatrixExpAligned(Dest : PSingle; const LineWidth, Width, Height : NativeInt);

procedure AVXMatrixLogUnAligned(Dest : PSingle; const LineWidth, Width, Height : NativeInt); assembler;
procedure AVXMatrixLogAligned(Dest : PSingle; const LineWidth, Width, Height : NativeInt);

procedure AVXMatrixTanhUnAligned(Dest : PSingle; const LineWidth, Width, Height : NativeInt); assembler;
procedure AVXMatrixTanhAligned(Dest : PSingle; const LineWidth, Width, Height : NativeInt);

procedure AVXMatrixAtanUnAligned(Dest : PSingle; const LineWidth, Width, Height : NativeInt); assembler;
procedure AVXMatrixAtanAligned(Dest : PSingle; const LineWidth, Width, Height : NativeInt);

// One contiguous row of atan2(y, x); Count must be a positive multiple of 8.
procedure AVXVecAtan2(Dest, Y, X : PSingle; Count : NativeInt); assembler;

{$ENDIF}

implementation

{$IFDEF CPUX64}

// The Aligned twin forwards: vmovups on aligned data is correct, and the
// polynomial dominates the (negligible) load-op difference.
procedure AVXMatrixSinAligned(Dest : PSingle; const LineWidth, Width, Height : NativeInt);
begin
  AVXMatrixSinUnAligned(Dest, LineWidth, Width, Height);
end;

procedure AVXMatrixSinUnAligned(Dest : PSingle; const LineWidth, Width, Height : NativeInt); assembler;
var
   SavedMXCSR, MaskedMXCSR : LongWord;
asm
   {$IFDEF UNIX}
   mov r8, rdx;
   mov r9, rcx;
   mov rcx, rdi;
   mov rdx, rsi;
   {$ENDIF}

   // FPC leaves the SSE exceptions unmasked, and cvttps2dq raises on a NaN,
   // an Inf or an out-of-int32-range argument. Mask them for the duration of
   // the kernel (the caller's control word is restored at the end).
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

   vpxor ymm9, ymm9, ymm9;   // permanent zero for vpcmpeqd

   @@foryloop:
      mov r10, rcx;          // row pointer
      mov r11, r8;           // elements left in the row

      @@forxloop:
         vmovups ymm0, [r10];

         vandps ymm2, ymm0, [rip + cTrigSign8];   // sign bit of the argument
         vandps ymm0, ymm0, [rip + cAbsMask8];    // |x|

         vbroadcastss ymm1, [rip + cTrigFourOverPi];
         vmulps ymm1, ymm0, ymm1;                 // y = |x| * 4/pi

         vcvttps2dq ymm3, ymm1;                   // q = trunc(y)
         vpaddd ymm3, ymm3, [rip + cTrigI1_8];
         vpand ymm3, ymm3, [rip + cTrigIInv1_8];  // q = (q+1) & ~1
         vcvtdq2ps ymm1, ymm3;                    // y = float(q)

         vpand ymm4, ymm3, [rip + cTrigI4_8];
         vpslld ymm4, ymm4, 29;                   // swap sign: (q & 4) << 29
         vpand ymm5, ymm3, [rip + cTrigI2_8];
         vpcmpeqd ymm5, ymm5, ymm9;               // polynomial mask: (q & 2) == 0
         vxorps ymm2, ymm2, ymm4;                 // sign = arg sign ^ swap

         // extended precision modular arithmetic:
         // x = ((x - y*DP1) - y*DP2) - y*DP3
         vbroadcastss ymm4, [rip + cTrigDP1];
         vmulps ymm4, ymm1, ymm4;
         vaddps ymm0, ymm0, ymm4;
         vbroadcastss ymm4, [rip + cTrigDP2];
         vmulps ymm4, ymm1, ymm4;
         vaddps ymm0, ymm0, ymm4;
         vbroadcastss ymm4, [rip + cTrigDP3];
         vmulps ymm1, ymm1, ymm4;
         vaddps ymm0, ymm0, ymm1;

         vmulps ymm6, ymm0, ymm0;                 // z = x*x

         // cosine polynomial (0 <= x <= pi/4)
         vbroadcastss ymm7, [rip + cTrigCosP0];
         vmulps ymm7, ymm7, ymm6;
         vbroadcastss ymm10, [rip + cTrigCosP1];
         vaddps ymm7, ymm7, ymm10;
         vmulps ymm7, ymm7, ymm6;
         vbroadcastss ymm10, [rip + cTrigCosP2];
         vaddps ymm7, ymm7, ymm10;
         vmulps ymm7, ymm7, ymm6;
         vmulps ymm7, ymm7, ymm6;
         vbroadcastss ymm10, [rip + cTrigHalf];
         vmulps ymm10, ymm10, ymm6;
         vsubps ymm7, ymm7, ymm10;
         vbroadcastss ymm10, [rip + cTrigOne];
         vaddps ymm7, ymm7, ymm10;                // ycos

         // sine polynomial (pi/4 < x <= pi/2)
         vbroadcastss ymm8, [rip + cTrigSinP0];
         vmulps ymm8, ymm8, ymm6;
         vbroadcastss ymm10, [rip + cTrigSinP1];
         vaddps ymm8, ymm8, ymm10;
         vmulps ymm8, ymm8, ymm6;
         vbroadcastss ymm10, [rip + cTrigSinP2];
         vaddps ymm8, ymm8, ymm10;
         vmulps ymm8, ymm8, ymm6;
         vmulps ymm8, ymm8, ymm0;
         vaddps ymm8, ymm8, ymm0;                 // ysin

         // select per lane and apply the sign
         vandps ymm1, ymm5, ymm8;
         vandnps ymm7, ymm5, ymm7;
         vorps ymm1, ymm1, ymm7;
         vxorps ymm1, ymm1, ymm2;

         vmovups [r10], ymm1;

         add r10, 32;
         sub r11, 8;
         jnz @@forxloop;

      add rcx, rdx;
      dec r9;
      jnz @@foryloop;

   @@done:
   ldmxcsr SavedMXCSR;
   vzeroupper;
end;

procedure AVXMatrixCosAligned(Dest : PSingle; const LineWidth, Width, Height : NativeInt);
begin
  AVXMatrixCosUnAligned(Dest, LineWidth, Width, Height);
end;

procedure AVXMatrixCosUnAligned(Dest : PSingle; const LineWidth, Width, Height : NativeInt); assembler;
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

   vpxor ymm9, ymm9, ymm9;

   @@foryloop:
      mov r10, rcx;
      mov r11, r8;

      @@forxloop:
         vmovups ymm0, [r10];
         vandps ymm0, ymm0, [rip + cAbsMask8];    // |x| (cos is even)

         vbroadcastss ymm1, [rip + cTrigFourOverPi];
         vmulps ymm1, ymm0, ymm1;

         vcvttps2dq ymm3, ymm1;
         vpaddd ymm3, ymm3, [rip + cTrigI1_8];
         vpand ymm3, ymm3, [rip + cTrigIInv1_8];
         vcvtdq2ps ymm1, ymm3;

         vpsubd ymm3, ymm3, [rip + cTrigI2_8];    // q -= 2
         vpandn ymm4, ymm3, [rip + cTrigI4_8];    // swap sign: (~q) & 4
         vpslld ymm4, ymm4, 29;
         vpand ymm5, ymm3, [rip + cTrigI2_8];
         vpcmpeqd ymm5, ymm5, ymm9;

         vbroadcastss ymm10, [rip + cTrigDP1];
         vmulps ymm10, ymm1, ymm10;
         vaddps ymm0, ymm0, ymm10;
         vbroadcastss ymm10, [rip + cTrigDP2];
         vmulps ymm10, ymm1, ymm10;
         vaddps ymm0, ymm0, ymm10;
         vbroadcastss ymm10, [rip + cTrigDP3];
         vmulps ymm1, ymm1, ymm10;
         vaddps ymm0, ymm0, ymm1;

         vmulps ymm6, ymm0, ymm0;

         vbroadcastss ymm7, [rip + cTrigCosP0];
         vmulps ymm7, ymm7, ymm6;
         vbroadcastss ymm10, [rip + cTrigCosP1];
         vaddps ymm7, ymm7, ymm10;
         vmulps ymm7, ymm7, ymm6;
         vbroadcastss ymm10, [rip + cTrigCosP2];
         vaddps ymm7, ymm7, ymm10;
         vmulps ymm7, ymm7, ymm6;
         vmulps ymm7, ymm7, ymm6;
         vbroadcastss ymm10, [rip + cTrigHalf];
         vmulps ymm10, ymm10, ymm6;
         vsubps ymm7, ymm7, ymm10;
         vbroadcastss ymm10, [rip + cTrigOne];
         vaddps ymm7, ymm7, ymm10;

         vbroadcastss ymm8, [rip + cTrigSinP0];
         vmulps ymm8, ymm8, ymm6;
         vbroadcastss ymm10, [rip + cTrigSinP1];
         vaddps ymm8, ymm8, ymm10;
         vmulps ymm8, ymm8, ymm6;
         vbroadcastss ymm10, [rip + cTrigSinP2];
         vaddps ymm8, ymm8, ymm10;
         vmulps ymm8, ymm8, ymm6;
         vmulps ymm8, ymm8, ymm0;
         vaddps ymm8, ymm8, ymm0;

         vandps ymm1, ymm5, ymm8;
         vandnps ymm7, ymm5, ymm7;
         vorps ymm1, ymm1, ymm7;
         vxorps ymm1, ymm1, ymm4;

         vmovups [r10], ymm1;

         add r10, 32;
         sub r11, 8;
         jnz @@forxloop;

      add rcx, rdx;
      dec r9;
      jnz @@foryloop;

   @@done:
   ldmxcsr SavedMXCSR;
   vzeroupper;
end;

procedure AVXMatrixExpAligned(Dest : PSingle; const LineWidth, Width, Height : NativeInt);
begin
  AVXMatrixExpUnAligned(Dest, LineWidth, Width, Height);
end;

procedure AVXMatrixExpUnAligned(Dest : PSingle; const LineWidth, Width, Height : NativeInt); assembler;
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
         vmovups ymm0, [r10];
         vmovaps ymm11, ymm0;                     // keep the original argument

         // clamp to the polynomial domain
         vbroadcastss ymm1, [rip + cTrigExpHi];
         vminps ymm0, ymm0, ymm1;
         vbroadcastss ymm1, [rip + cTrigExpLo];
         vmaxps ymm0, ymm0, ymm1;

         // fx = round(x * log2(e)), n = int(fx)
         vbroadcastss ymm1, [rip + cTrigLog2EF];
         vmulps ymm1, ymm0, ymm1;
         vroundps ymm1, ymm1, 0;
         vcvttps2dq ymm2, ymm1;

         // r = x - fx*C1 - fx*C2
         vbroadcastss ymm3, [rip + cTrigExpC1];
         vmulps ymm3, ymm1, ymm3;
         vsubps ymm0, ymm0, ymm3;
         vbroadcastss ymm3, [rip + cTrigExpC2];
         vmulps ymm3, ymm1, ymm3;
         vsubps ymm0, ymm0, ymm3;

         vmulps ymm4, ymm0, ymm0;                 // z = r*r

         // exp(r) = 1 + r + r^2 * P(r)
         vbroadcastss ymm5, [rip + cTrigExpP0];
         vmulps ymm5, ymm5, ymm0;
         vbroadcastss ymm6, [rip + cTrigExpP1];
         vaddps ymm5, ymm5, ymm6;
         vmulps ymm5, ymm5, ymm0;
         vbroadcastss ymm6, [rip + cTrigExpP2];
         vaddps ymm5, ymm5, ymm6;
         vmulps ymm5, ymm5, ymm0;
         vbroadcastss ymm6, [rip + cTrigExpP3];
         vaddps ymm5, ymm5, ymm6;
         vmulps ymm5, ymm5, ymm0;
         vbroadcastss ymm6, [rip + cTrigExpP4];
         vaddps ymm5, ymm5, ymm6;
         vmulps ymm5, ymm5, ymm0;
         vbroadcastss ymm6, [rip + cTrigExpP5];
         vaddps ymm5, ymm5, ymm6;
         vmulps ymm5, ymm5, ymm4;
         vaddps ymm5, ymm5, ymm0;
         vbroadcastss ymm6, [rip + cTrigOne];
         vaddps ymm5, ymm5, ymm6;

         // scale by 2^n
         vpaddd ymm2, ymm2, [rip + cTrigI127_8];
         vpslld ymm2, ymm2, 23;
         vmulps ymm5, ymm5, ymm2;

         // x > ln(2^127.5): saturate to +Inf
         vbroadcastss ymm6, [rip + cTrigExpOver];
         vcmpps ymm6, ymm11, ymm6, 14;            // GT_OS (false for NaN)
         vmovups ymm7, [rip + cTrigPosInf8];
         vblendvps ymm5, ymm5, ymm7, ymm6;

         // x < ln(FLT_MIN): flush to zero
         vbroadcastss ymm6, [rip + cTrigExpUnder];
         vcmpps ymm6, ymm11, ymm6, 1;             // LT_OS (false for NaN)
         vxorps ymm7, ymm7, ymm7;
         vblendvps ymm5, ymm5, ymm7, ymm6;

         // NaN propagates (min/max above would otherwise return the constant)
         vcmpps ymm6, ymm11, ymm11, 3;            // UNORD_Q
         vorps ymm5, ymm5, ymm6;

         vmovups [r10], ymm5;

         add r10, 32;
         sub r11, 8;
         jnz @@forxloop;

      add rcx, rdx;
      dec r9;
      jnz @@foryloop;

   @@done:
   ldmxcsr SavedMXCSR;
   vzeroupper;
end;

procedure AVXMatrixLogAligned(Dest : PSingle; const LineWidth, Width, Height : NativeInt);
begin
  AVXMatrixLogUnAligned(Dest, LineWidth, Width, Height);
end;

procedure AVXMatrixLogUnAligned(Dest : PSingle; const LineWidth, Width, Height : NativeInt); assembler;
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
         vmovups ymm0, [r10];
         vmovaps ymm11, ymm0;                     // keep the original argument

         // denormals are clamped to the smallest normal
         vbroadcastss ymm1, [rip + cTrigMinNormPos];
         vmaxps ymm0, ymm0, ymm1;

         vmovdqa ymm2, ymm0;
         vpsrld ymm2, ymm2, 23;                   // exponent field
         vpand ymm0, ymm0, [rip + cTrigInvMant8]; // mantissa, exponent cleared
         vbroadcastss ymm3, [rip + cTrigHalf];
         vorps ymm0, ymm0, ymm3;                  // m in [0.5, 1)

         vpsubd ymm2, ymm2, [rip + cTrigI127_8];
         vcvtdq2ps ymm2, ymm2;                    // e
         vbroadcastss ymm3, [rip + cTrigOne];
         vaddps ymm2, ymm2, ymm3;                 // e += 1

         // if m < sqrt(1/2): e -= 1, m = 2*m - 1; else m = m - 1
         vbroadcastss ymm4, [rip + cTrigSqrtHalf];
         vcmpps ymm4, ymm0, ymm4, 1;              // LT_OS
         vandps ymm5, ymm0, ymm4;
         vsubps ymm0, ymm0, ymm3;
         vandps ymm6, ymm3, ymm4;
         vsubps ymm2, ymm2, ymm6;
         vaddps ymm0, ymm0, ymm5;

         vmulps ymm6, ymm0, ymm0;                 // z = x*x

         vbroadcastss ymm5, [rip + cTrigLogP0];
         vmulps ymm5, ymm5, ymm0;
         vbroadcastss ymm7, [rip + cTrigLogP1];
         vaddps ymm5, ymm5, ymm7;
         vmulps ymm5, ymm5, ymm0;
         vbroadcastss ymm7, [rip + cTrigLogP2];
         vaddps ymm5, ymm5, ymm7;
         vmulps ymm5, ymm5, ymm0;
         vbroadcastss ymm7, [rip + cTrigLogP3];
         vaddps ymm5, ymm5, ymm7;
         vmulps ymm5, ymm5, ymm0;
         vbroadcastss ymm7, [rip + cTrigLogP4];
         vaddps ymm5, ymm5, ymm7;
         vmulps ymm5, ymm5, ymm0;
         vbroadcastss ymm7, [rip + cTrigLogP5];
         vaddps ymm5, ymm5, ymm7;
         vmulps ymm5, ymm5, ymm0;
         vbroadcastss ymm7, [rip + cTrigLogP6];
         vaddps ymm5, ymm5, ymm7;
         vmulps ymm5, ymm5, ymm0;
         vbroadcastss ymm7, [rip + cTrigLogP7];
         vaddps ymm5, ymm5, ymm7;
         vmulps ymm5, ymm5, ymm0;
         vbroadcastss ymm7, [rip + cTrigLogP8];
         vaddps ymm5, ymm5, ymm7;
         vmulps ymm5, ymm5, ymm0;
         vmulps ymm5, ymm5, ymm6;                 // y = y*z

         vbroadcastss ymm7, [rip + cTrigLogQ1];
         vmulps ymm7, ymm2, ymm7;
         vaddps ymm5, ymm5, ymm7;

         vbroadcastss ymm7, [rip + cTrigHalf];
         vmulps ymm7, ymm6, ymm7;
         vsubps ymm5, ymm5, ymm7;

         vbroadcastss ymm7, [rip + cTrigLogQ2];
         vmulps ymm7, ymm2, ymm7;

         vaddps ymm0, ymm0, ymm5;
         vaddps ymm0, ymm0, ymm7;

         // x < 0 returns NaN; x == 0 returns -Inf (matches Ln and C99)
         vxorps ymm8, ymm8, ymm8;
         vcmpps ymm8, ymm11, ymm8, 17;            // LT_OQ
         vorps ymm0, ymm0, ymm8;
         vxorps ymm8, ymm8, ymm8;
         vcmpps ymm8, ymm11, ymm8, 0;             // EQ_OQ: x == 0 (also -0)
         vmovups ymm9, [rip + cTrigNegInf8];
         vblendvps ymm0, ymm0, ymm9, ymm8;

         // NaN propagates
         vcmpps ymm9, ymm11, ymm11, 3;            // UNORD_Q
         vorps ymm0, ymm0, ymm9;

         // +Inf returns +Inf (the mantissa path would return ~88.7)
         vmovups ymm9, [rip + cTrigPosInf8];
         vcmpps ymm8, ymm11, ymm9, 0;             // EQ_OQ
         vblendvps ymm0, ymm0, ymm9, ymm8;

         vmovups [r10], ymm0;

         add r10, 32;
         sub r11, 8;
         jnz @@forxloop;

      add rcx, rdx;
      dec r9;
      jnz @@foryloop;

   @@done:
   ldmxcsr SavedMXCSR;
   vzeroupper;
end;

procedure AVXMatrixTanhAligned(Dest : PSingle; const LineWidth, Width, Height : NativeInt);
begin
  AVXMatrixTanhUnAligned(Dest, LineWidth, Width, Height);
end;

procedure AVXMatrixTanhUnAligned(Dest : PSingle; const LineWidth, Width, Height : NativeInt); assembler;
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
         vmovups ymm0, [r10];
         vmovaps ymm11, ymm0;                     // keep the original argument
         vandps ymm0, ymm0, [rip + cAbsMask8];    // ax = |x|
         vaddps ymm0, ymm0, ymm0;                 // 2*ax (always >= 0)

         // t = exp(2*ax), the same core as AVXMatrixExp
         vbroadcastss ymm1, [rip + cTrigExpHi];
         vminps ymm0, ymm0, ymm1;
         vbroadcastss ymm1, [rip + cTrigExpLo];
         vmaxps ymm0, ymm0, ymm1;

         vbroadcastss ymm1, [rip + cTrigLog2EF];
         vmulps ymm1, ymm0, ymm1;
         vroundps ymm1, ymm1, 0;
         vcvttps2dq ymm2, ymm1;

         vbroadcastss ymm3, [rip + cTrigExpC1];
         vmulps ymm3, ymm1, ymm3;
         vsubps ymm0, ymm0, ymm3;
         vbroadcastss ymm3, [rip + cTrigExpC2];
         vmulps ymm3, ymm1, ymm3;
         vsubps ymm0, ymm0, ymm3;

         vmulps ymm4, ymm0, ymm0;

         vbroadcastss ymm5, [rip + cTrigExpP0];
         vmulps ymm5, ymm5, ymm0;
         vbroadcastss ymm6, [rip + cTrigExpP1];
         vaddps ymm5, ymm5, ymm6;
         vmulps ymm5, ymm5, ymm0;
         vbroadcastss ymm6, [rip + cTrigExpP2];
         vaddps ymm5, ymm5, ymm6;
         vmulps ymm5, ymm5, ymm0;
         vbroadcastss ymm6, [rip + cTrigExpP3];
         vaddps ymm5, ymm5, ymm6;
         vmulps ymm5, ymm5, ymm0;
         vbroadcastss ymm6, [rip + cTrigExpP4];
         vaddps ymm5, ymm5, ymm6;
         vmulps ymm5, ymm5, ymm0;
         vbroadcastss ymm6, [rip + cTrigExpP5];
         vaddps ymm5, ymm5, ymm6;
         vmulps ymm5, ymm5, ymm4;
         vaddps ymm5, ymm5, ymm0;
         vbroadcastss ymm6, [rip + cTrigOne];
         vaddps ymm5, ymm5, ymm6;

         vpaddd ymm2, ymm2, [rip + cTrigI127_8];
         vpslld ymm2, ymm2, 23;
         vmulps ymm5, ymm5, ymm2;                 // t = exp(2*ax)

         // r = 1 - 2/(t+1); t >= 1, so r is in [0, 1)
         vbroadcastss ymm6, [rip + cTrigOne];
         vaddps ymm5, ymm5, ymm6;
         vaddps ymm6, ymm6, ymm6;
         vdivps ymm5, ymm6, ymm5;
         vbroadcastss ymm6, [rip + cTrigOne];
         vsubps ymm5, ymm6, ymm5;

         // tanh(-x) = -tanh(x), including the sign of a zero argument
         vandps ymm0, ymm11, [rip + cTrigSign8];
         vorps ymm5, ymm5, ymm0;

         // NaN propagates (the clamp above would otherwise return 1)
         vcmpps ymm6, ymm11, ymm11, 3;            // UNORD_Q
         vorps ymm5, ymm5, ymm6;

         vmovups [r10], ymm5;

         add r10, 32;
         sub r11, 8;
         jnz @@forxloop;

      add rcx, rdx;
      dec r9;
      jnz @@foryloop;

   @@done:
   ldmxcsr SavedMXCSR;
   vzeroupper;
end;

procedure AVXMatrixSinCosAligned(SinDest, CosDest : PSingle; const LineWidth, Width, Height : NativeInt);
begin
  AVXMatrixSinCosUnAligned(SinDest, CosDest, LineWidth, Width, Height);
end;

procedure AVXMatrixSinCosUnAligned(SinDest, CosDest : PSingle; const LineWidth, Width, Height : NativeInt); assembler;
var
   iRSI : NativeInt;
   SavedMXCSR, MaskedMXCSR : LongWord;
asm
   // FPC resolves the parameter names to the ABI's registers/stack slots, which
   // keeps this five argument procedure portable between the SysV and Win ABIs.
   // The copies are ordered so that no source register is overwritten before it
   // has been read (on SysV SinDest..Height live in rdi/rsi/rdx/rcx/r8).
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

   vpxor ymm9, ymm9, ymm9;

   @@foryloop:
      mov rax, rcx;           // sine row
      mov rsi, rdx;           // cosine row
      mov r11, r9;

      @@forxloop:
         vmovups ymm0, [rax];

         vandps ymm2, ymm0, [rip + cTrigSign8];   // sign of the argument
         vandps ymm0, ymm0, [rip + cAbsMask8];    // |x|

         vbroadcastss ymm1, [rip + cTrigFourOverPi];
         vmulps ymm1, ymm0, ymm1;

         vcvttps2dq ymm3, ymm1;
         vpaddd ymm3, ymm3, [rip + cTrigI1_8];
         vpand ymm3, ymm3, [rip + cTrigIInv1_8];
         vcvtdq2ps ymm1, ymm3;

         vmovdqa ymm12, ymm3;                     // keep q

         vpand ymm4, ymm3, [rip + cTrigI4_8];
         vpslld ymm4, ymm4, 29;
         vpand ymm5, ymm3, [rip + cTrigI2_8];
         vpcmpeqd ymm5, ymm5, ymm9;               // (q & 2) == 0
         vxorps ymm2, ymm2, ymm4;                 // sine sign

         vpsubd ymm3, ymm12, [rip + cTrigI2_8];   // q - 2
         vpandn ymm4, ymm3, [rip + cTrigI4_8];
         vpslld ymm4, ymm4, 29;                   // cosine sign

         vbroadcastss ymm10, [rip + cTrigDP1];
         vmulps ymm10, ymm1, ymm10;
         vaddps ymm0, ymm0, ymm10;
         vbroadcastss ymm10, [rip + cTrigDP2];
         vmulps ymm10, ymm1, ymm10;
         vaddps ymm0, ymm0, ymm10;
         vbroadcastss ymm10, [rip + cTrigDP3];
         vmulps ymm1, ymm1, ymm10;
         vaddps ymm0, ymm0, ymm1;

         vmulps ymm6, ymm0, ymm0;

         // cosine polynomial
         vbroadcastss ymm7, [rip + cTrigCosP0];
         vmulps ymm7, ymm7, ymm6;
         vbroadcastss ymm10, [rip + cTrigCosP1];
         vaddps ymm7, ymm7, ymm10;
         vmulps ymm7, ymm7, ymm6;
         vbroadcastss ymm10, [rip + cTrigCosP2];
         vaddps ymm7, ymm7, ymm10;
         vmulps ymm7, ymm7, ymm6;
         vmulps ymm7, ymm7, ymm6;
         vbroadcastss ymm10, [rip + cTrigHalf];
         vmulps ymm10, ymm10, ymm6;
         vsubps ymm7, ymm7, ymm10;
         vbroadcastss ymm10, [rip + cTrigOne];
         vaddps ymm7, ymm7, ymm10;

         // sine polynomial
         vbroadcastss ymm8, [rip + cTrigSinP0];
         vmulps ymm8, ymm8, ymm6;
         vbroadcastss ymm10, [rip + cTrigSinP1];
         vaddps ymm8, ymm8, ymm10;
         vmulps ymm8, ymm8, ymm6;
         vbroadcastss ymm10, [rip + cTrigSinP2];
         vaddps ymm8, ymm8, ymm10;
         vmulps ymm8, ymm8, ymm6;
         vmulps ymm8, ymm8, ymm0;
         vaddps ymm8, ymm8, ymm0;

         // sine: (mask & sin) | (~mask & cos)
         vandps ymm10, ymm5, ymm8;
         vandnps ymm13, ymm5, ymm7;
         vorps ymm10, ymm10, ymm13;
         vxorps ymm10, ymm10, ymm2;
         vmovups [rax], ymm10;

         // cosine: (mask & cos) | (~mask & sin)
         vandps ymm10, ymm5, ymm7;
         vandnps ymm13, ymm5, ymm8;
         vorps ymm10, ymm10, ymm13;
         vxorps ymm10, ymm10, ymm4;
         vmovups [rsi], ymm10;

         add rax, 32;
         add rsi, 32;
         sub r11, 8;
         jnz @@forxloop;

      add rcx, r8;
      add rdx, r8;
      dec r10;
      jnz @@foryloop;

   @@done:
   mov rsi, iRSI;
   ldmxcsr SavedMXCSR;
   vzeroupper;
end;

procedure AVXMatrixAtanAligned(Dest : PSingle; const LineWidth, Width, Height : NativeInt);
begin
  AVXMatrixAtanUnAligned(Dest, LineWidth, Width, Height);
end;

procedure AVXMatrixAtanUnAligned(Dest : PSingle; const LineWidth, Width, Height : NativeInt); assembler;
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
         vmovups ymm0, [r10];
         vandps ymm1, ymm0, [rip + cTrigSign8];  // sign of the argument
         vandps ymm2, ymm0, [rip + cAbsMask8];   // ax = |x|

         // r = ax > 1 ? 1/ax : ax
         vbroadcastss ymm7, [rip + cTrigOne];
         vcmpps ymm6, ymm2, ymm7, 30;            // GT_OQ
         vdivps ymm7, ymm7, ymm2;
         vblendvps ymm3, ymm2, ymm7, ymm6;

         // u = r > tan(pi/8) ? (r-1)/(r+1) : r
         vbroadcastss ymm7, [rip + cTrigTanPi8];
         vcmpps ymm8, ymm3, ymm7, 30;            // GT_OQ
         vbroadcastss ymm7, [rip + cTrigOne];
         vsubps ymm9, ymm3, ymm7;
         vaddps ymm10, ymm3, ymm7;
         vdivps ymm9, ymm9, ymm10;
         vblendvps ymm4, ymm3, ymm9, ymm8;

         vmulps ymm5, ymm4, ymm4;                // z = u*u

         vbroadcastss ymm10, [rip + cTrigAtanP6];
         vmulps ymm10, ymm10, ymm5;
         vbroadcastss ymm7, [rip + cTrigAtanP5];
         vaddps ymm10, ymm10, ymm7;
         vmulps ymm10, ymm10, ymm5;
         vbroadcastss ymm7, [rip + cTrigAtanP4];
         vaddps ymm10, ymm10, ymm7;
         vmulps ymm10, ymm10, ymm5;
         vbroadcastss ymm7, [rip + cTrigAtanP3];
         vaddps ymm10, ymm10, ymm7;
         vmulps ymm10, ymm10, ymm5;
         vbroadcastss ymm7, [rip + cTrigAtanP2];
         vaddps ymm10, ymm10, ymm7;
         vmulps ymm10, ymm10, ymm5;
         vbroadcastss ymm7, [rip + cTrigAtanP1];
         vaddps ymm10, ymm10, ymm7;
         vmulps ymm10, ymm10, ymm5;
         vbroadcastss ymm7, [rip + cTrigAtanP0];
         vaddps ymm10, ymm10, ymm7;
         vmulps ymm10, ymm10, ymm5;
         vmulps ymm10, ymm10, ymm4;
         vaddps ymm10, ymm10, ymm4;              // atan(u)

         // r > tan(pi/8): pi/4 + atan(u)
         vbroadcastss ymm7, [rip + cTrigPiOver4];
         vaddps ymm7, ymm7, ymm10;
         vblendvps ymm10, ymm10, ymm7, ymm8;

         // ax > 1: pi/2 - atan(r)
         vbroadcastss ymm7, [rip + cTrigPiOver2];
         vsubps ymm7, ymm7, ymm10;
         vblendvps ymm10, ymm10, ymm7, ymm6;

         vandps ymm10, ymm10, [rip + cAbsMask8];
         vorps ymm4, ymm10, ymm1;                // copysign(result, x)

         vmovups [r10], ymm4;

         add r10, 32;
         sub r11, 8;
         jnz @@forxloop;

      add rcx, rdx;
      dec r9;
      jnz @@foryloop;

   @@done:
   ldmxcsr SavedMXCSR;
   vzeroupper;
end;

procedure AVXVecAtan2(Dest, Y, X : PSingle; Count : NativeInt); assembler;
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
      vmovups ymm0, [r9];                       // x
      vmovups ymm1, [r8];                       // y
      vandps ymm2, ymm0, [rip + cAbsMask8];     // ax
      vandps ymm3, ymm1, [rip + cAbsMask8];     // ay
      vmaxps ymm4, ymm2, ymm3;                  // mx
      vminps ymm5, ymm2, ymm3;                  // mn
      vdivps ymm6, ymm5, ymm4;                  // r = mn/mx

      // mx == 0 (both zero) -> r = 0
      vxorps ymm7, ymm7, ymm7;
      vcmpps ymm8, ymm4, ymm7, 0;               // EQ_OQ
      vblendvps ymm6, ymm6, ymm7, ymm8;
      // mn == +Inf (both infinite) -> r = 1
      vmovups ymm9, [rip + cTrigPosInf8];
      vcmpps ymm8, ymm5, ymm9, 0;               // EQ_OQ
      vbroadcastss ymm10, [rip + cTrigOne];
      vblendvps ymm6, ymm6, ymm10, ymm8;

      // r > tan(pi/8): u = (r-1)/(r+1), else u = r
      vbroadcastss ymm7, [rip + cTrigTanPi8];
      vcmpps ymm13, ymm6, ymm7, 30;             // GT_OQ
      vbroadcastss ymm7, [rip + cTrigOne];
      vsubps ymm9, ymm6, ymm7;
      vaddps ymm10, ymm6, ymm7;
      vdivps ymm9, ymm9, ymm10;
      vblendvps ymm4, ymm6, ymm9, ymm13;        // u

      vmulps ymm7, ymm4, ymm4;                  // z = u*u

      vbroadcastss ymm8, [rip + cTrigAtanP6];
      vmulps ymm8, ymm8, ymm7;
      vbroadcastss ymm10, [rip + cTrigAtanP5];
      vaddps ymm8, ymm8, ymm10;
      vmulps ymm8, ymm8, ymm7;
      vbroadcastss ymm10, [rip + cTrigAtanP4];
      vaddps ymm8, ymm8, ymm10;
      vmulps ymm8, ymm8, ymm7;
      vbroadcastss ymm10, [rip + cTrigAtanP3];
      vaddps ymm8, ymm8, ymm10;
      vmulps ymm8, ymm8, ymm7;
      vbroadcastss ymm10, [rip + cTrigAtanP2];
      vaddps ymm8, ymm8, ymm10;
      vmulps ymm8, ymm8, ymm7;
      vbroadcastss ymm10, [rip + cTrigAtanP1];
      vaddps ymm8, ymm8, ymm10;
      vmulps ymm8, ymm8, ymm7;
      vbroadcastss ymm10, [rip + cTrigAtanP0];
      vaddps ymm8, ymm8, ymm10;
      vmulps ymm8, ymm8, ymm7;
      vmulps ymm8, ymm8, ymm4;
      vaddps ymm8, ymm8, ymm4;                  // atan(u)

      // r > tan(pi/8): atan(r) = pi/4 + atan(u)
      vbroadcastss ymm10, [rip + cTrigPiOver4];
      vaddps ymm10, ymm10, ymm8;
      vblendvps ymm8, ymm8, ymm10, ymm13;

      // angle = ax >= ay ? atan(r) : pi/2 - atan(r)
      vbroadcastss ymm10, [rip + cTrigPiOver2];
      vsubps ymm10, ymm10, ymm8;
      vcmpps ymm9, ymm2, ymm3, 29;              // GE_OQ
      vblendvps ymm8, ymm10, ymm8, ymm9;

      // x < 0 (including -0): angle = pi - angle
      vbroadcastss ymm10, [rip + cTrigPi];
      vsubps ymm10, ymm10, ymm8;
      vandps ymm11, ymm0, [rip + cTrigSign8];
      vblendvps ymm8, ymm8, ymm10, ymm11;

      // copysign(angle, y)
      vandps ymm8, ymm8, [rip + cAbsMask8];
      vandps ymm12, ymm1, [rip + cTrigSign8];
      vorps ymm8, ymm8, ymm12;

      // NaN propagates
      vcmpps ymm9, ymm0, ymm0, 3;               // UNORD_Q
      vcmpps ymm10, ymm1, ymm1, 3;
      vorps ymm9, ymm9, ymm10;
      vorps ymm8, ymm8, ymm9;

      vmovups [rax], ymm8;

      add rax, 32;
      add r8, 32;
      add r9, 32;
      sub r10, 8;
      jnz @@loop;

   @@done:
   ldmxcsr SavedMXCSR;
   vzeroupper;
end;

{$ENDIF}

end.

