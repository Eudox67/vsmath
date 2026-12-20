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
unit FMAMatrixTranscendentalOperationsSinglex64;

// #####################################################
// #### Elementwise sin, cos, sincos, exp, log and tanh over a matrix
// #####################################################
//
// Contract of the kernels in this unit:
//   * Width must be a positive multiple of 8 (one FMA3 lane block per step).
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

procedure FMAMatrixSinUnAligned(Dest : PSingle; const LineWidth, Width, Height : NativeInt); assembler;
procedure FMAMatrixSinAligned(Dest : PSingle; const LineWidth, Width, Height : NativeInt);

procedure FMAMatrixCosUnAligned(Dest : PSingle; const LineWidth, Width, Height : NativeInt); assembler;
procedure FMAMatrixCosAligned(Dest : PSingle; const LineWidth, Width, Height : NativeInt);

// sin and cos of the same argument in one pass (it shares the range reduction)
procedure FMAMatrixSinCosUnAligned(SinDest, CosDest : PSingle; const LineWidth, Width, Height : NativeInt); assembler;
procedure FMAMatrixSinCosAligned(SinDest, CosDest : PSingle; const LineWidth, Width, Height : NativeInt);

procedure FMAMatrixExpUnAligned(Dest : PSingle; const LineWidth, Width, Height : NativeInt); assembler;
procedure FMAMatrixExpAligned(Dest : PSingle; const LineWidth, Width, Height : NativeInt);

procedure FMAMatrixLogUnAligned(Dest : PSingle; const LineWidth, Width, Height : NativeInt); assembler;
procedure FMAMatrixLogAligned(Dest : PSingle; const LineWidth, Width, Height : NativeInt);

procedure FMAMatrixTanhUnAligned(Dest : PSingle; const LineWidth, Width, Height : NativeInt); assembler;
procedure FMAMatrixTanhAligned(Dest : PSingle; const LineWidth, Width, Height : NativeInt);

procedure FMAMatrixAtanUnAligned(Dest : PSingle; const LineWidth, Width, Height : NativeInt); assembler;
procedure FMAMatrixAtanAligned(Dest : PSingle; const LineWidth, Width, Height : NativeInt);

// One contiguous row of atan2(y, x); Count must be a positive multiple of 8.
procedure FMAVecAtan2(Dest, Y, X : PSingle; Count : NativeInt); assembler;

// Out-of-place FMA row kernels for the base operations and fused
// exp2/log2/log10 (Scale multiplies the input for exp, the output for log).
procedure FMAMatrixSinRow(Dest, Src : PSingle; Width : NativeInt); assembler;
procedure FMAMatrixCosRow(Dest, Src : PSingle; Width : NativeInt); assembler;
procedure FMAMatrixTanhRow(Dest, Src : PSingle; Width : NativeInt); assembler;
procedure FMAMatrixAtanRow(Dest, Src : PSingle; Width : NativeInt); assembler;
procedure FMAMatrixExpScaledRow(Dest, Src : PSingle; Width : NativeInt; Scale : PSingle); assembler;
procedure FMAMatrixLogScaledRow(Dest, Src : PSingle; Width : NativeInt; Scale : PSingle); assembler;
procedure FMAMatrixTanRow(Dest, Src : PSingle; Width : NativeInt); assembler;
procedure FMAMatrixAsinhRow(Dest, Src : PSingle; Width : NativeInt); assembler;
procedure FMAMatrixSinhCoshRow(SinhDest, CosDest, Src : PSingle; Width : NativeInt); assembler;
procedure FMAMatrixExpm1Row(Dest, Src : PSingle; Width : NativeInt); assembler;
procedure FMAMatrixLog1pRow(Dest, Src : PSingle; Width : NativeInt); assembler;

{$ENDIF}

implementation

{$IFDEF CPUX64}

// The Aligned twin forwards: vmovups on aligned data is correct, and the
// polynomial dominates the (negligible) load-op difference.
procedure FMAMatrixSinAligned(Dest : PSingle; const LineWidth, Width, Height : NativeInt);
begin
  FMAMatrixSinUnAligned(Dest, LineWidth, Width, Height);
end;

procedure FMAMatrixSinUnAligned(Dest : PSingle; const LineWidth, Width, Height : NativeInt); assembler;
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
         vbroadcastss ymm10, [rip + cTrigCosP1];
         vfmadd213ps ymm7, ymm6, ymm10;
         vbroadcastss ymm10, [rip + cTrigCosP2];
         vfmadd213ps ymm7, ymm6, ymm10;
         vmulps ymm7, ymm7, ymm6;
         vmulps ymm7, ymm7, ymm6;
         vbroadcastss ymm10, [rip + cTrigHalf];
         vmulps ymm10, ymm10, ymm6;
         vsubps ymm7, ymm7, ymm10;
         vbroadcastss ymm10, [rip + cTrigOne];
         vaddps ymm7, ymm7, ymm10;                // ycos

         // sine polynomial (pi/4 < x <= pi/2)
         vbroadcastss ymm8, [rip + cTrigSinP0];
         vbroadcastss ymm10, [rip + cTrigSinP1];
         vfmadd213ps ymm8, ymm6, ymm10;
         vbroadcastss ymm10, [rip + cTrigSinP2];
         vfmadd213ps ymm8, ymm6, ymm10;
         vmulps ymm8, ymm8, ymm6;
         vfmadd213ps ymm8, ymm0, ymm0;                 // ysin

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

procedure FMAMatrixCosAligned(Dest : PSingle; const LineWidth, Width, Height : NativeInt);
begin
  FMAMatrixCosUnAligned(Dest, LineWidth, Width, Height);
end;

procedure FMAMatrixCosUnAligned(Dest : PSingle; const LineWidth, Width, Height : NativeInt); assembler;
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
         vbroadcastss ymm10, [rip + cTrigCosP1];
         vfmadd213ps ymm7, ymm6, ymm10;
         vbroadcastss ymm10, [rip + cTrigCosP2];
         vfmadd213ps ymm7, ymm6, ymm10;
         vmulps ymm7, ymm7, ymm6;
         vmulps ymm7, ymm7, ymm6;
         vbroadcastss ymm10, [rip + cTrigHalf];
         vmulps ymm10, ymm10, ymm6;
         vsubps ymm7, ymm7, ymm10;
         vbroadcastss ymm10, [rip + cTrigOne];
         vaddps ymm7, ymm7, ymm10;

         vbroadcastss ymm8, [rip + cTrigSinP0];
         vbroadcastss ymm10, [rip + cTrigSinP1];
         vfmadd213ps ymm8, ymm6, ymm10;
         vbroadcastss ymm10, [rip + cTrigSinP2];
         vfmadd213ps ymm8, ymm6, ymm10;
         vmulps ymm8, ymm8, ymm6;
         vfmadd213ps ymm8, ymm0, ymm0;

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

procedure FMAMatrixExpAligned(Dest : PSingle; const LineWidth, Width, Height : NativeInt);
begin
  FMAMatrixExpUnAligned(Dest, LineWidth, Width, Height);
end;

procedure FMAMatrixExpUnAligned(Dest : PSingle; const LineWidth, Width, Height : NativeInt); assembler;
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
         vbroadcastss ymm6, [rip + cTrigExpP1];
         vfmadd213ps ymm5, ymm0, ymm6;
         vbroadcastss ymm6, [rip + cTrigExpP2];
         vfmadd213ps ymm5, ymm0, ymm6;
         vbroadcastss ymm6, [rip + cTrigExpP3];
         vfmadd213ps ymm5, ymm0, ymm6;
         vbroadcastss ymm6, [rip + cTrigExpP4];
         vfmadd213ps ymm5, ymm0, ymm6;
         vbroadcastss ymm6, [rip + cTrigExpP5];
         vfmadd213ps ymm5, ymm0, ymm6;
         vfmadd213ps ymm5, ymm4, ymm0;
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

procedure FMAMatrixLogAligned(Dest : PSingle; const LineWidth, Width, Height : NativeInt);
begin
  FMAMatrixLogUnAligned(Dest, LineWidth, Width, Height);
end;

procedure FMAMatrixLogUnAligned(Dest : PSingle; const LineWidth, Width, Height : NativeInt); assembler;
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
         vbroadcastss ymm7, [rip + cTrigLogP1];
         vfmadd213ps ymm5, ymm0, ymm7;
         vbroadcastss ymm7, [rip + cTrigLogP2];
         vfmadd213ps ymm5, ymm0, ymm7;
         vbroadcastss ymm7, [rip + cTrigLogP3];
         vfmadd213ps ymm5, ymm0, ymm7;
         vbroadcastss ymm7, [rip + cTrigLogP4];
         vfmadd213ps ymm5, ymm0, ymm7;
         vbroadcastss ymm7, [rip + cTrigLogP5];
         vfmadd213ps ymm5, ymm0, ymm7;
         vbroadcastss ymm7, [rip + cTrigLogP6];
         vfmadd213ps ymm5, ymm0, ymm7;
         vbroadcastss ymm7, [rip + cTrigLogP7];
         vfmadd213ps ymm5, ymm0, ymm7;
         vbroadcastss ymm7, [rip + cTrigLogP8];
         vfmadd213ps ymm5, ymm0, ymm7;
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

procedure FMAMatrixTanhAligned(Dest : PSingle; const LineWidth, Width, Height : NativeInt);
begin
  FMAMatrixTanhUnAligned(Dest, LineWidth, Width, Height);
end;

procedure FMAMatrixTanhUnAligned(Dest : PSingle; const LineWidth, Width, Height : NativeInt); assembler;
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

         // t = exp(2*ax), the same core as FMAMatrixExp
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
         vbroadcastss ymm6, [rip + cTrigExpP1];
         vfmadd213ps ymm5, ymm0, ymm6;
         vbroadcastss ymm6, [rip + cTrigExpP2];
         vfmadd213ps ymm5, ymm0, ymm6;
         vbroadcastss ymm6, [rip + cTrigExpP3];
         vfmadd213ps ymm5, ymm0, ymm6;
         vbroadcastss ymm6, [rip + cTrigExpP4];
         vfmadd213ps ymm5, ymm0, ymm6;
         vbroadcastss ymm6, [rip + cTrigExpP5];
         vfmadd213ps ymm5, ymm0, ymm6;
         vfmadd213ps ymm5, ymm4, ymm0;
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

procedure FMAMatrixSinCosAligned(SinDest, CosDest : PSingle; const LineWidth, Width, Height : NativeInt);
begin
  FMAMatrixSinCosUnAligned(SinDest, CosDest, LineWidth, Width, Height);
end;

procedure FMAMatrixSinCosUnAligned(SinDest, CosDest : PSingle; const LineWidth, Width, Height : NativeInt); assembler;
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
         vbroadcastss ymm10, [rip + cTrigCosP1];
         vfmadd213ps ymm7, ymm6, ymm10;
         vbroadcastss ymm10, [rip + cTrigCosP2];
         vfmadd213ps ymm7, ymm6, ymm10;
         vmulps ymm7, ymm7, ymm6;
         vmulps ymm7, ymm7, ymm6;
         vbroadcastss ymm10, [rip + cTrigHalf];
         vmulps ymm10, ymm10, ymm6;
         vsubps ymm7, ymm7, ymm10;
         vbroadcastss ymm10, [rip + cTrigOne];
         vaddps ymm7, ymm7, ymm10;

         // sine polynomial
         vbroadcastss ymm8, [rip + cTrigSinP0];
         vbroadcastss ymm10, [rip + cTrigSinP1];
         vfmadd213ps ymm8, ymm6, ymm10;
         vbroadcastss ymm10, [rip + cTrigSinP2];
         vfmadd213ps ymm8, ymm6, ymm10;
         vmulps ymm8, ymm8, ymm6;
         vfmadd213ps ymm8, ymm0, ymm0;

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

procedure FMAMatrixAtanAligned(Dest : PSingle; const LineWidth, Width, Height : NativeInt);
begin
  FMAMatrixAtanUnAligned(Dest, LineWidth, Width, Height);
end;

procedure FMAMatrixAtanUnAligned(Dest : PSingle; const LineWidth, Width, Height : NativeInt); assembler;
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
         vandps ymm1, ymm0, [rip + cTrigSign8];
         vandps ymm2, ymm0, [rip + cAbsMask8];

         vbroadcastss ymm7, [rip + cTrigOne];
         vcmpps ymm6, ymm2, ymm7, 30;            // ax > 1
         vdivps ymm7, ymm7, ymm2;
         vblendvps ymm3, ymm2, ymm7, ymm6;       // r

         vbroadcastss ymm7, [rip + cTrigTanPi8];
         vcmpps ymm8, ymm3, ymm7, 30;            // r > tan(pi/8)
         vbroadcastss ymm7, [rip + cTrigOne];
         vsubps ymm9, ymm3, ymm7;
         vaddps ymm10, ymm3, ymm7;
         vdivps ymm9, ymm9, ymm10;
         vblendvps ymm4, ymm3, ymm9, ymm8;       // u

         vmulps ymm5, ymm4, ymm4;                // z = u*u

         vbroadcastss ymm10, [rip + cTrigAtanP6];
         vbroadcastss ymm7, [rip + cTrigAtanP5];
         vfmadd213ps ymm10, ymm5, ymm7;
         vbroadcastss ymm7, [rip + cTrigAtanP4];
         vfmadd213ps ymm10, ymm5, ymm7;
         vbroadcastss ymm7, [rip + cTrigAtanP3];
         vfmadd213ps ymm10, ymm5, ymm7;
         vbroadcastss ymm7, [rip + cTrigAtanP2];
         vfmadd213ps ymm10, ymm5, ymm7;
         vbroadcastss ymm7, [rip + cTrigAtanP1];
         vfmadd213ps ymm10, ymm5, ymm7;
         vbroadcastss ymm7, [rip + cTrigAtanP0];
         vfmadd213ps ymm10, ymm5, ymm7;
         vmulps ymm10, ymm10, ymm5;
         vfmadd213ps ymm10, ymm4, ymm4;          // atan(u)

         vbroadcastss ymm7, [rip + cTrigPiOver4];
         vaddps ymm7, ymm7, ymm10;
         vblendvps ymm10, ymm10, ymm7, ymm8;

         vbroadcastss ymm7, [rip + cTrigPiOver2];
         vsubps ymm7, ymm7, ymm10;
         vblendvps ymm10, ymm10, ymm7, ymm6;

         vandps ymm10, ymm10, [rip + cAbsMask8];
         vorps ymm4, ymm10, ymm1;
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

procedure FMAVecAtan2(Dest, Y, X : PSingle; Count : NativeInt); assembler;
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
      vdivps ymm6, ymm5, ymm4;                  // r

      vxorps ymm7, ymm7, ymm7;
      vcmpps ymm8, ymm4, ymm7, 0;               // mx == 0
      vblendvps ymm6, ymm6, ymm7, ymm8;
      vmovups ymm9, [rip + cTrigPosInf8];
      vcmpps ymm8, ymm5, ymm9, 0;               // mn == +Inf
      vbroadcastss ymm10, [rip + cTrigOne];
      vblendvps ymm6, ymm6, ymm10, ymm8;

      vbroadcastss ymm7, [rip + cTrigTanPi8];
      vcmpps ymm13, ymm6, ymm7, 30;             // r > tan(pi/8)
      vbroadcastss ymm7, [rip + cTrigOne];
      vsubps ymm9, ymm6, ymm7;
      vaddps ymm10, ymm6, ymm7;
      vdivps ymm9, ymm9, ymm10;
      vblendvps ymm4, ymm6, ymm9, ymm13;        // u

      vmulps ymm7, ymm4, ymm4;                  // z = u*u

      vbroadcastss ymm8, [rip + cTrigAtanP6];
      vbroadcastss ymm10, [rip + cTrigAtanP5];
      vfmadd213ps ymm8, ymm7, ymm10;
      vbroadcastss ymm10, [rip + cTrigAtanP4];
      vfmadd213ps ymm8, ymm7, ymm10;
      vbroadcastss ymm10, [rip + cTrigAtanP3];
      vfmadd213ps ymm8, ymm7, ymm10;
      vbroadcastss ymm10, [rip + cTrigAtanP2];
      vfmadd213ps ymm8, ymm7, ymm10;
      vbroadcastss ymm10, [rip + cTrigAtanP1];
      vfmadd213ps ymm8, ymm7, ymm10;
      vbroadcastss ymm10, [rip + cTrigAtanP0];
      vfmadd213ps ymm8, ymm7, ymm10;
      vmulps ymm8, ymm8, ymm7;
      vfmadd213ps ymm8, ymm4, ymm4;             // atan(u)

      vbroadcastss ymm10, [rip + cTrigPiOver4];
      vaddps ymm10, ymm10, ymm8;
      vblendvps ymm8, ymm8, ymm10, ymm13;       // atan(r)

      vbroadcastss ymm10, [rip + cTrigPiOver2];
      vsubps ymm10, ymm10, ymm8;
      vcmpps ymm9, ymm2, ymm3, 29;              // ax >= ay
      vblendvps ymm8, ymm10, ymm8, ymm9;

      vbroadcastss ymm10, [rip + cTrigPi];
      vsubps ymm10, ymm10, ymm8;
      vandps ymm11, ymm0, [rip + cTrigSign8];
      vblendvps ymm8, ymm8, ymm10, ymm11;       // x negative

      vandps ymm8, ymm8, [rip + cAbsMask8];
      vandps ymm12, ymm1, [rip + cTrigSign8];
      vorps ymm8, ymm8, ymm12;                  // copysign(angle, y)

      vcmpps ymm9, ymm0, ymm0, 3;               // NaN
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

// ---------------------------------------------------------------------------
// Out-of-place FMA row kernels
// ---------------------------------------------------------------------------

procedure FMAMatrixSinRow(Dest, Src : PSingle; Width : NativeInt); assembler;
var
   SavedMXCSR, MaskedMXCSR : LongWord;
asm
   {$IFDEF UNIX}
   mov r8, rdx;
   mov rdx, rsi;
   mov rcx, rdi;
   {$ENDIF}

   stmxcsr SavedMXCSR;
   mov eax, SavedMXCSR;
   or eax, $1F80;
   mov MaskedMXCSR, eax;
   ldmxcsr MaskedMXCSR;

   shl r8, 2;
   test r8, r8;
   jle @@done;
   vpxor ymm9, ymm9, ymm9;
   xor rax, rax;
   @@loop:
      vmovups ymm0, [rdx + rax];
      vandps ymm2, ymm0, [rip + cTrigSign8];
      vandps ymm0, ymm0, [rip + cAbsMask8];

      vmulps ymm1, ymm0, [rip + cTrigFourOverPi_8];

      vcvttps2dq ymm3, ymm1;
      vpaddd ymm3, ymm3, [rip + cTrigI1_8];
      vpand ymm3, ymm3, [rip + cTrigIInv1_8];
      vcvtdq2ps ymm1, ymm3;

      vpand ymm4, ymm3, [rip + cTrigI4_8];
      vpslld ymm4, ymm4, 29;
      vpand ymm5, ymm3, [rip + cTrigI2_8];
      vpcmpeqd ymm5, ymm5, ymm9;
      vxorps ymm2, ymm2, ymm4;

      vfmadd231ps ymm0, ymm1, [rip + cTrigDP1_8];
      vfmadd231ps ymm0, ymm1, [rip + cTrigDP2_8];
      vfmadd231ps ymm0, ymm1, [rip + cTrigDP3_8];

      vmulps ymm6, ymm0, ymm0;

      vmovups ymm7, [rip + cTrigCosP0_8];
      vfmadd213ps ymm7, ymm6, [rip + cTrigCosP1_8];
      vfmadd213ps ymm7, ymm6, [rip + cTrigCosP2_8];
      vmulps ymm7, ymm7, ymm6;
      vmulps ymm7, ymm7, ymm6;
      vmulps ymm10, ymm6, [rip + cTrigHalf_8];
      vsubps ymm7, ymm7, ymm10;
      vaddps ymm7, ymm7, [rip + cTrigOne_8];

      vmovups ymm8, [rip + cTrigSinP0_8];
      vfmadd213ps ymm8, ymm6, [rip + cTrigSinP1_8];
      vfmadd213ps ymm8, ymm6, [rip + cTrigSinP2_8];
      vmulps ymm8, ymm8, ymm6;
      vfmadd213ps ymm8, ymm0, ymm0;

      vandps ymm1, ymm5, ymm8;
      vandnps ymm7, ymm5, ymm7;
      vorps ymm1, ymm1, ymm7;
      vxorps ymm1, ymm1, ymm2;

      vmovups [rcx + rax], ymm1;
      add rax, 32;
      cmp rax, r8;
      jb @@loop;

   @@done:
   ldmxcsr SavedMXCSR;
   vzeroupper;
end;

procedure FMAMatrixCosRow(Dest, Src : PSingle; Width : NativeInt); assembler;
var
   SavedMXCSR, MaskedMXCSR : LongWord;
asm
   {$IFDEF UNIX}
   mov r8, rdx;
   mov rdx, rsi;
   mov rcx, rdi;
   {$ENDIF}

   stmxcsr SavedMXCSR;
   mov eax, SavedMXCSR;
   or eax, $1F80;
   mov MaskedMXCSR, eax;
   ldmxcsr MaskedMXCSR;

   shl r8, 2;
   test r8, r8;
   jle @@done;
   vpxor ymm9, ymm9, ymm9;
   xor rax, rax;
   @@loop:
      vmovups ymm0, [rdx + rax];
      vandps ymm0, ymm0, [rip + cAbsMask8];

      vmulps ymm1, ymm0, [rip + cTrigFourOverPi_8];

      vcvttps2dq ymm3, ymm1;
      vpaddd ymm3, ymm3, [rip + cTrigI1_8];
      vpand ymm3, ymm3, [rip + cTrigIInv1_8];
      vcvtdq2ps ymm1, ymm3;

      vpsubd ymm3, ymm3, [rip + cTrigI2_8];
      vpandn ymm4, ymm3, [rip + cTrigI4_8];
      vpslld ymm4, ymm4, 29;
      vpand ymm5, ymm3, [rip + cTrigI2_8];
      vpcmpeqd ymm5, ymm5, ymm9;

      vfmadd231ps ymm0, ymm1, [rip + cTrigDP1_8];
      vfmadd231ps ymm0, ymm1, [rip + cTrigDP2_8];
      vfmadd231ps ymm0, ymm1, [rip + cTrigDP3_8];

      vmulps ymm6, ymm0, ymm0;

      vmovups ymm7, [rip + cTrigCosP0_8];
      vfmadd213ps ymm7, ymm6, [rip + cTrigCosP1_8];
      vfmadd213ps ymm7, ymm6, [rip + cTrigCosP2_8];
      vmulps ymm7, ymm7, ymm6;
      vmulps ymm7, ymm7, ymm6;
      vmulps ymm10, ymm6, [rip + cTrigHalf_8];
      vsubps ymm7, ymm7, ymm10;
      vaddps ymm7, ymm7, [rip + cTrigOne_8];

      vmovups ymm8, [rip + cTrigSinP0_8];
      vfmadd213ps ymm8, ymm6, [rip + cTrigSinP1_8];
      vfmadd213ps ymm8, ymm6, [rip + cTrigSinP2_8];
      vmulps ymm8, ymm8, ymm6;
      vfmadd213ps ymm8, ymm0, ymm0;

      vandps ymm1, ymm5, ymm8;
      vandnps ymm7, ymm5, ymm7;
      vorps ymm1, ymm1, ymm7;
      vxorps ymm1, ymm1, ymm4;

      vmovups [rcx + rax], ymm1;
      add rax, 32;
      cmp rax, r8;
      jb @@loop;

   @@done:
   ldmxcsr SavedMXCSR;
   vzeroupper;
end;

procedure FMAMatrixTanhRow(Dest, Src : PSingle; Width : NativeInt); assembler;
var
   SavedMXCSR, MaskedMXCSR : LongWord;
asm
   {$IFDEF UNIX}
   mov r8, rdx;
   mov rdx, rsi;
   mov rcx, rdi;
   {$ENDIF}

   stmxcsr SavedMXCSR;
   mov eax, SavedMXCSR;
   or eax, $1F80;
   mov MaskedMXCSR, eax;
   ldmxcsr MaskedMXCSR;

   shl r8, 2;
   test r8, r8;
   jle @@done;
   xor rax, rax;
   @@loop:
      vmovups ymm11, [rdx + rax];
      vmovaps ymm0, ymm11;
      vandps ymm0, ymm0, [rip + cAbsMask8];
      vaddps ymm0, ymm0, ymm0;

      vminps ymm0, ymm0, [rip + cTrigExpHi_8];
      vmaxps ymm0, ymm0, [rip + cTrigExpLo_8];

      vmulps ymm1, ymm0, [rip + cTrigLog2EF_8];
      vroundps ymm1, ymm1, 0;
      vcvttps2dq ymm2, ymm1;

      vfnmadd231ps ymm0, ymm1, [rip + cTrigExpC1_8];
      vfnmadd231ps ymm0, ymm1, [rip + cTrigExpC2_8];

      vmulps ymm4, ymm0, ymm0;

      vmovups ymm5, [rip + cTrigExpP0_8];
      vfmadd213ps ymm5, ymm0, [rip + cTrigExpP1_8];
      vfmadd213ps ymm5, ymm0, [rip + cTrigExpP2_8];
      vfmadd213ps ymm5, ymm0, [rip + cTrigExpP3_8];
      vfmadd213ps ymm5, ymm0, [rip + cTrigExpP4_8];
      vfmadd213ps ymm5, ymm0, [rip + cTrigExpP5_8];
      vfmadd213ps ymm5, ymm4, ymm0;
      vaddps ymm5, ymm5, [rip + cTrigOne_8];

      vpaddd ymm2, ymm2, [rip + cTrigI127_8];
      vpslld ymm2, ymm2, 23;
      vmulps ymm5, ymm5, ymm2;

      vaddps ymm5, ymm5, [rip + cTrigOne_8];
      vmovups ymm6, [rip + cTrigTwo_8];
      vdivps ymm5, ymm6, ymm5;
      vmovups ymm6, [rip + cTrigOne_8];
      vsubps ymm5, ymm6, ymm5;

      vandps ymm0, ymm11, [rip + cTrigSign8];
      vorps ymm5, ymm5, ymm0;

      vcmpps ymm6, ymm11, ymm11, 3;
      vorps ymm5, ymm5, ymm6;

      vmovups [rcx + rax], ymm5;
      add rax, 32;
      cmp rax, r8;
      jb @@loop;

   @@done:
   ldmxcsr SavedMXCSR;
   vzeroupper;
end;

procedure FMAMatrixAtanRow(Dest, Src : PSingle; Width : NativeInt); assembler;
var
   SavedMXCSR, MaskedMXCSR : LongWord;
asm
   {$IFDEF UNIX}
   mov r8, rdx;
   mov rdx, rsi;
   mov rcx, rdi;
   {$ENDIF}

   stmxcsr SavedMXCSR;
   mov eax, SavedMXCSR;
   or eax, $1F80;
   mov MaskedMXCSR, eax;
   ldmxcsr MaskedMXCSR;

   shl r8, 2;
   test r8, r8;
   jle @@done;
   xor rax, rax;
   @@loop:
      vmovups ymm0, [rdx + rax];
      vandps ymm1, ymm0, [rip + cTrigSign8];
      vandps ymm2, ymm0, [rip + cAbsMask8];

      vbroadcastss ymm7, [rip + cTrigOne];
      vcmpps ymm6, ymm2, ymm7, 30;
      vdivps ymm7, ymm7, ymm2;
      vblendvps ymm3, ymm2, ymm7, ymm6;

      vcmpps ymm8, ymm3, [rip + cTrigTanPi8_8], 30;
      vsubps ymm9, ymm3, [rip + cTrigOne_8];
      vaddps ymm10, ymm3, [rip + cTrigOne_8];
      vdivps ymm9, ymm9, ymm10;
      vblendvps ymm4, ymm3, ymm9, ymm8;

      vmulps ymm5, ymm4, ymm4;

      vmovups ymm10, [rip + cTrigAtanP6_8];
      vfmadd213ps ymm10, ymm5, [rip + cTrigAtanP5_8];
      vfmadd213ps ymm10, ymm5, [rip + cTrigAtanP4_8];
      vfmadd213ps ymm10, ymm5, [rip + cTrigAtanP3_8];
      vfmadd213ps ymm10, ymm5, [rip + cTrigAtanP2_8];
      vfmadd213ps ymm10, ymm5, [rip + cTrigAtanP1_8];
      vfmadd213ps ymm10, ymm5, [rip + cTrigAtanP0_8];
      vmulps ymm10, ymm10, ymm5;
      vfmadd213ps ymm10, ymm4, ymm4;

      vaddps ymm7, ymm10, [rip + cTrigPiOver4_8];
      vblendvps ymm10, ymm10, ymm7, ymm8;

      vmovups ymm7, [rip + cTrigPiOver2_8];
      vsubps ymm7, ymm7, ymm10;
      vblendvps ymm10, ymm10, ymm7, ymm6;

      vandps ymm10, ymm10, [rip + cAbsMask8];
      vorps ymm4, ymm10, ymm1;

      vmovups [rcx + rax], ymm4;
      add rax, 32;
      cmp rax, r8;
      jb @@loop;

   @@done:
   ldmxcsr SavedMXCSR;
   vzeroupper;
end;

procedure FMAMatrixExpScaledRow(Dest, Src : PSingle; Width : NativeInt; Scale : PSingle); assembler;
var
   SavedMXCSR, MaskedMXCSR : LongWord;
asm
   {$IFDEF UNIX}
   mov r9, rcx;
   mov r8, rdx;
   mov rdx, rsi;
   mov rcx, rdi;
   {$ENDIF}

   stmxcsr SavedMXCSR;
   mov eax, SavedMXCSR;
   or eax, $1F80;
   mov MaskedMXCSR, eax;
   ldmxcsr MaskedMXCSR;

   shl r8, 2;
   test r8, r8;
   jle @@done;
   vbroadcastss ymm14, [r9];
   xor rax, rax;
   @@loop:
      vmovups ymm11, [rdx + rax];
      vmulps ymm11, ymm11, ymm14;
      vmovaps ymm0, ymm11;

      vminps ymm0, ymm0, [rip + cTrigExpHi_8];
      vmaxps ymm0, ymm0, [rip + cTrigExpLo_8];

      vmulps ymm1, ymm0, [rip + cTrigLog2EF_8];
      vroundps ymm1, ymm1, 0;
      vcvttps2dq ymm2, ymm1;

      vfnmadd231ps ymm0, ymm1, [rip + cTrigExpC1_8];
      vfnmadd231ps ymm0, ymm1, [rip + cTrigExpC2_8];

      vmulps ymm4, ymm0, ymm0;

      vmovups ymm5, [rip + cTrigExpP0_8];
      vfmadd213ps ymm5, ymm0, [rip + cTrigExpP1_8];
      vfmadd213ps ymm5, ymm0, [rip + cTrigExpP2_8];
      vfmadd213ps ymm5, ymm0, [rip + cTrigExpP3_8];
      vfmadd213ps ymm5, ymm0, [rip + cTrigExpP4_8];
      vfmadd213ps ymm5, ymm0, [rip + cTrigExpP5_8];
      vfmadd213ps ymm5, ymm4, ymm0;
      vaddps ymm5, ymm5, [rip + cTrigOne_8];

      vpaddd ymm2, ymm2, [rip + cTrigI127_8];
      vpslld ymm2, ymm2, 23;
      vmulps ymm5, ymm5, ymm2;

      vcmpps ymm6, ymm11, [rip + cTrigExpOver_8], 14;
      vmovups ymm7, [rip + cTrigPosInf8];
      vblendvps ymm5, ymm5, ymm7, ymm6;

      vcmpps ymm6, ymm11, [rip + cTrigExpUnder_8], 1;
      vxorps ymm7, ymm7, ymm7;
      vblendvps ymm5, ymm5, ymm7, ymm6;

      vcmpps ymm6, ymm11, ymm11, 3;
      vorps ymm5, ymm5, ymm6;

      vmovups [rcx + rax], ymm5;
      add rax, 32;
      cmp rax, r8;
      jb @@loop;

   @@done:
   ldmxcsr SavedMXCSR;
   vzeroupper;
end;

procedure FMAMatrixLogScaledRow(Dest, Src : PSingle; Width : NativeInt; Scale : PSingle); assembler;
var
   SavedMXCSR, MaskedMXCSR : LongWord;
asm
   {$IFDEF UNIX}
   mov r9, rcx;
   mov r8, rdx;
   mov rdx, rsi;
   mov rcx, rdi;
   {$ENDIF}

   stmxcsr SavedMXCSR;
   mov eax, SavedMXCSR;
   or eax, $1F80;
   mov MaskedMXCSR, eax;
   ldmxcsr MaskedMXCSR;

   shl r8, 2;
   test r8, r8;
   jle @@done;
   vbroadcastss ymm14, [r9];
   xor rax, rax;
   @@loop:
      vmovups ymm0, [rdx + rax];
      vmovaps ymm11, ymm0;

      vmaxps ymm0, ymm0, [rip + cTrigMinNormPos_8];

      vmovdqa ymm2, ymm0;
      vpsrld ymm2, ymm2, 23;
      vpand ymm0, ymm0, [rip + cTrigInvMant8];
      vorps ymm0, ymm0, [rip + cTrigHalf_8];

      vpsubd ymm2, ymm2, [rip + cTrigI127_8];
      vcvtdq2ps ymm2, ymm2;
      vbroadcastss ymm3, [rip + cTrigOne];
      vaddps ymm2, ymm2, ymm3;

      vcmpps ymm4, ymm0, [rip + cTrigSqrtHalf_8], 1;
      vandps ymm5, ymm0, ymm4;
      vsubps ymm0, ymm0, ymm3;
      vandps ymm6, ymm3, ymm4;
      vsubps ymm2, ymm2, ymm6;
      vaddps ymm0, ymm0, ymm5;

      vmulps ymm6, ymm0, ymm0;

      vmovups ymm5, [rip + cTrigLogP0_8];
      vfmadd213ps ymm5, ymm0, [rip + cTrigLogP1_8];
      vfmadd213ps ymm5, ymm0, [rip + cTrigLogP2_8];
      vfmadd213ps ymm5, ymm0, [rip + cTrigLogP3_8];
      vfmadd213ps ymm5, ymm0, [rip + cTrigLogP4_8];
      vfmadd213ps ymm5, ymm0, [rip + cTrigLogP5_8];
      vfmadd213ps ymm5, ymm0, [rip + cTrigLogP6_8];
      vfmadd213ps ymm5, ymm0, [rip + cTrigLogP7_8];
      vfmadd213ps ymm5, ymm0, [rip + cTrigLogP8_8];
      vmulps ymm5, ymm5, ymm0;
      vmulps ymm5, ymm5, ymm6;

      vmulps ymm7, ymm2, [rip + cTrigLogQ1_8];
      vaddps ymm5, ymm5, ymm7;

      vmulps ymm7, ymm6, [rip + cTrigHalf_8];
      vsubps ymm5, ymm5, ymm7;

      vmulps ymm7, ymm2, [rip + cTrigLogQ2_8];

      vaddps ymm0, ymm0, ymm5;
      vaddps ymm0, ymm0, ymm7;

      vxorps ymm8, ymm8, ymm8;
      vcmpps ymm8, ymm11, ymm8, 17;
      vorps ymm0, ymm0, ymm8;
      vxorps ymm8, ymm8, ymm8;
      vcmpps ymm8, ymm11, ymm8, 0;
      vmovups ymm9, [rip + cTrigNegInf8];
      vblendvps ymm0, ymm0, ymm9, ymm8;

      vcmpps ymm9, ymm11, ymm11, 3;
      vorps ymm0, ymm0, ymm9;

      vmovups ymm9, [rip + cTrigPosInf8];
      vcmpps ymm8, ymm11, ymm9, 0;
      vblendvps ymm0, ymm0, ymm9, ymm8;

      vmulps ymm0, ymm0, ymm14;
      vmovups [rcx + rax], ymm0;
      add rax, 32;
      cmp rax, r8;
      jb @@loop;

   @@done:
   ldmxcsr SavedMXCSR;
   vzeroupper;
end;

// ---------------------------------------------------------------------------
// Fused FMA row kernels: tan, asinh and sinh/cosh
// ---------------------------------------------------------------------------

procedure FMAMatrixTanRow(Dest, Src : PSingle; Width : NativeInt); assembler;
var
   SavedMXCSR, MaskedMXCSR : LongWord;
asm
   {$IFDEF UNIX}
   mov r8, rdx;
   mov rdx, rsi;
   mov rcx, rdi;
   {$ENDIF}

   stmxcsr SavedMXCSR;
   mov eax, SavedMXCSR;
   or eax, $1F80;
   mov MaskedMXCSR, eax;
   ldmxcsr MaskedMXCSR;

   shl r8, 2;
   test r8, r8;
   jle @@done;
   vpxor ymm9, ymm9, ymm9;
   xor rax, rax;
   @@loop:
      vmovups ymm0, [rdx + rax];
      vandps ymm2, ymm0, [rip + cTrigSign8];
      vandps ymm0, ymm0, [rip + cAbsMask8];

      vmulps ymm1, ymm0, [rip + cTrigFourOverPi_8];

      vcvttps2dq ymm3, ymm1;
      vpaddd ymm3, ymm3, [rip + cTrigI1_8];
      vpand ymm3, ymm3, [rip + cTrigIInv1_8];
      vcvtdq2ps ymm1, ymm3;

      vmovdqa ymm12, ymm3;
      vpand ymm4, ymm3, [rip + cTrigI4_8];
      vpslld ymm4, ymm4, 29;
      vpand ymm5, ymm3, [rip + cTrigI2_8];
      vpcmpeqd ymm5, ymm5, ymm9;
      vxorps ymm2, ymm2, ymm4;

      vpsubd ymm3, ymm12, [rip + cTrigI2_8];
      vpandn ymm4, ymm3, [rip + cTrigI4_8];
      vpslld ymm4, ymm4, 29;

      vfmadd231ps ymm0, ymm1, [rip + cTrigDP1_8];
      vfmadd231ps ymm0, ymm1, [rip + cTrigDP2_8];
      vfmadd231ps ymm0, ymm1, [rip + cTrigDP3_8];

      vmulps ymm6, ymm0, ymm0;

      vmovups ymm7, [rip + cTrigCosP0_8];
      vfmadd213ps ymm7, ymm6, [rip + cTrigCosP1_8];
      vfmadd213ps ymm7, ymm6, [rip + cTrigCosP2_8];
      vmulps ymm7, ymm7, ymm6;
      vmulps ymm7, ymm7, ymm6;
      vmulps ymm10, ymm6, [rip + cTrigHalf_8];
      vsubps ymm7, ymm7, ymm10;
      vaddps ymm7, ymm7, [rip + cTrigOne_8];

      vmovups ymm8, [rip + cTrigSinP0_8];
      vfmadd213ps ymm8, ymm6, [rip + cTrigSinP1_8];
      vfmadd213ps ymm8, ymm6, [rip + cTrigSinP2_8];
      vmulps ymm8, ymm8, ymm6;
      vfmadd213ps ymm8, ymm0, ymm0;

      vandps ymm10, ymm5, ymm8;
      vandnps ymm13, ymm5, ymm7;
      vorps ymm10, ymm10, ymm13;
      vxorps ymm10, ymm10, ymm2;

      vandps ymm11, ymm5, ymm7;
      vandnps ymm13, ymm5, ymm8;
      vorps ymm11, ymm11, ymm13;
      vxorps ymm11, ymm11, ymm4;

      vdivps ymm10, ymm10, ymm11;
      vmovups [rcx + rax], ymm10;
      add rax, 32;
      cmp rax, r8;
      jb @@loop;

   @@done:
   ldmxcsr SavedMXCSR;
   vzeroupper;
end;

procedure FMAMatrixAsinhRow(Dest, Src : PSingle; Width : NativeInt); assembler;
var
   SavedMXCSR, MaskedMXCSR : LongWord;
asm
   {$IFDEF UNIX}
   mov r8, rdx;
   mov rdx, rsi;
   mov rcx, rdi;
   {$ENDIF}

   stmxcsr SavedMXCSR;
   mov eax, SavedMXCSR;
   or eax, $1F80;
   mov MaskedMXCSR, eax;
   ldmxcsr MaskedMXCSR;

   shl r8, 2;
   test r8, r8;
   jle @@done;
   xor rax, rax;
   @@loop:
      vmovups ymm10, [rdx + rax];
      vandps ymm11, ymm10, [rip + cTrigSign8];
      vandps ymm12, ymm10, [rip + cAbsMask8];

      vminps ymm1, ymm12, [rip + cTrigAsinhLarge_8];
      vmulps ymm2, ymm1, ymm1;
      vaddps ymm3, ymm2, [rip + cTrigOne_8];
      vsqrtps ymm3, ymm3;
      vaddps ymm0, ymm1, ymm3;

      vcmpps ymm14, ymm12, [rip + cTrigAsinhLarge_8], 14;
      vblendvps ymm0, ymm0, ymm12, ymm14;
      vxorps ymm9, ymm9, ymm9;
      vblendvps ymm9, ymm9, [rip + cTrigLn2_8], ymm14;

      vmovdqa ymm2, ymm0;
      vpsrld ymm2, ymm2, 23;
      vpand ymm0, ymm0, [rip + cTrigInvMant8];
      vorps ymm0, ymm0, [rip + cTrigHalf_8];

      vpsubd ymm2, ymm2, [rip + cTrigI127_8];
      vcvtdq2ps ymm2, ymm2;
      vmovups ymm3, [rip + cTrigOne_8];
      vaddps ymm2, ymm2, ymm3;

      vcmpps ymm4, ymm0, [rip + cTrigSqrtHalf_8], 1;
      vandps ymm5, ymm0, ymm4;
      vsubps ymm0, ymm0, ymm3;
      vandps ymm6, ymm3, ymm4;
      vsubps ymm2, ymm2, ymm6;
      vaddps ymm0, ymm0, ymm5;

      vmulps ymm6, ymm0, ymm0;

      vmovups ymm5, [rip + cTrigLogP0_8];
      vfmadd213ps ymm5, ymm0, [rip + cTrigLogP1_8];
      vfmadd213ps ymm5, ymm0, [rip + cTrigLogP2_8];
      vfmadd213ps ymm5, ymm0, [rip + cTrigLogP3_8];
      vfmadd213ps ymm5, ymm0, [rip + cTrigLogP4_8];
      vfmadd213ps ymm5, ymm0, [rip + cTrigLogP5_8];
      vfmadd213ps ymm5, ymm0, [rip + cTrigLogP6_8];
      vfmadd213ps ymm5, ymm0, [rip + cTrigLogP7_8];
      vfmadd213ps ymm5, ymm0, [rip + cTrigLogP8_8];
      vmulps ymm5, ymm5, ymm0;
      vmulps ymm5, ymm5, ymm6;

      vfmadd231ps ymm5, ymm2, [rip + cTrigLogQ1_8];
      vfnmadd231ps ymm5, ymm6, [rip + cTrigHalf_8];
      vaddps ymm0, ymm0, ymm5;
      vfmadd231ps ymm0, ymm2, [rip + cTrigLogQ2_8];
      vaddps ymm0, ymm0, ymm9;

      vmulps ymm13, ymm12, ymm12;
      vmovups ymm14, [rip + cTrigAsinhS9_8];
      vfmadd213ps ymm14, ymm13, [rip + cTrigAsinhS7_8];
      vfmadd213ps ymm14, ymm13, [rip + cTrigAsinhS5_8];
      vfmadd213ps ymm14, ymm13, [rip + cTrigAsinhS3_8];
      vfmadd213ps ymm14, ymm13, [rip + cTrigOne_8];
      vmulps ymm14, ymm14, ymm12;

      vcmpps ymm8, ymm12, [rip + cTrigQuarter_8], 1;
      vblendvps ymm0, ymm0, ymm14, ymm8;

      vmovups ymm7, [rip + cTrigPosInf8];
      vcmpps ymm8, ymm12, ymm7, 0;
      vblendvps ymm0, ymm0, ymm7, ymm8;

      vcmpps ymm8, ymm10, ymm10, 3;
      vorps ymm0, ymm0, ymm8;

      vorps ymm0, ymm0, ymm11;

      vmovups [rcx + rax], ymm0;
      add rax, 32;
      cmp rax, r8;
      jb @@loop;

   @@done:
   ldmxcsr SavedMXCSR;
   vzeroupper;
end;

procedure FMAMatrixSinhCoshRow(SinhDest, CosDest, Src : PSingle; Width : NativeInt); assembler;
var
   SavedMXCSR, MaskedMXCSR : LongWord;
asm
   {$IFDEF UNIX}
   mov r9, rcx;
   mov r8, rdx;
   mov rdx, rsi;
   mov rcx, rdi;
   {$ENDIF}

   stmxcsr SavedMXCSR;
   mov eax, SavedMXCSR;
   or eax, $1F80;
   mov MaskedMXCSR, eax;
   ldmxcsr MaskedMXCSR;

   shl r9, 2;
   test r9, r9;
   jle @@done;
   xor rax, rax;
   @@loop:
      vmovups ymm0, [r8 + rax];
      vandps ymm11, ymm0, [rip + cTrigSign8];
      vandps ymm10, ymm0, [rip + cAbsMask8];

      vminps ymm1, ymm10, [rip + cTrigExpHi_8];

      vmulps ymm2, ymm1, [rip + cTrigLog2EF_8];
      vroundps ymm2, ymm2, 0;
      vcvttps2dq ymm3, ymm2;

      vfnmadd231ps ymm1, ymm2, [rip + cTrigExpC1_8];
      vfnmadd231ps ymm1, ymm2, [rip + cTrigExpC2_8];

      vmulps ymm4, ymm1, ymm1;

      vmovups ymm5, [rip + cTrigExpP0_8];
      vfmadd213ps ymm5, ymm1, [rip + cTrigExpP1_8];
      vfmadd213ps ymm5, ymm1, [rip + cTrigExpP2_8];
      vfmadd213ps ymm5, ymm1, [rip + cTrigExpP3_8];
      vfmadd213ps ymm5, ymm1, [rip + cTrigExpP4_8];
      vfmadd213ps ymm5, ymm1, [rip + cTrigExpP5_8];
      vfmadd213ps ymm5, ymm4, ymm1;
      vaddps ymm5, ymm5, [rip + cTrigOne_8];

      vpaddd ymm3, ymm3, [rip + cTrigI127_8];
      vpslld ymm3, ymm3, 23;
      vmulps ymm6, ymm5, ymm3;

      vmovups ymm7, [rip + cTrigOne_8];
      vdivps ymm7, ymm7, ymm6;

      vmovups ymm15, [rip + cTrigHalf_8];
      vsubps ymm5, ymm6, ymm7;
      vmulps ymm5, ymm5, ymm15;
      vaddps ymm12, ymm6, ymm7;
      vmulps ymm12, ymm12, ymm15;

      vmulps ymm13, ymm10, ymm10;
      vmovups ymm14, [rip + cTrigSinhC9_8];
      vfmadd213ps ymm14, ymm13, [rip + cTrigSinhC7_8];
      vfmadd213ps ymm14, ymm13, [rip + cTrigSinhC5_8];
      vfmadd213ps ymm14, ymm13, [rip + cTrigSinhC3_8];
      vfmadd213ps ymm14, ymm13, [rip + cTrigOne_8];
      vmulps ymm14, ymm14, ymm10;

      vmovups ymm15, [rip + cTrigCoshC8_8];
      vfmadd213ps ymm15, ymm13, [rip + cTrigCoshC6_8];
      vfmadd213ps ymm15, ymm13, [rip + cTrigCoshC4_8];
      vfmadd213ps ymm15, ymm13, [rip + cTrigCoshC2_8];
      vfmadd213ps ymm15, ymm13, [rip + cTrigOne_8];

      vcmpps ymm8, ymm10, [rip + cTrigHalf_8], 1;
      vblendvps ymm5, ymm5, ymm14, ymm8;
      vblendvps ymm12, ymm12, ymm15, ymm8;

      vcmpps ymm8, ymm10, [rip + cTrigExpOver_8], 14;
      vmovups ymm7, [rip + cTrigPosInf8];
      vblendvps ymm5, ymm5, ymm7, ymm8;
      vblendvps ymm12, ymm12, ymm7, ymm8;

      vcmpps ymm8, ymm0, ymm0, 3;
      vorps ymm5, ymm5, ymm8;
      vorps ymm12, ymm12, ymm8;

      vorps ymm5, ymm5, ymm11;

      test rdx, rdx;
      jz @@skipcos;
      vmovups [rdx + rax], ymm12;
   @@skipcos:
      test rcx, rcx;
      jz @@skipsin;
      vmovups [rcx + rax], ymm5;
   @@skipsin:
      add rax, 32;
      cmp rax, r9;
      jb @@loop;

   @@done:
   ldmxcsr SavedMXCSR;
   vzeroupper;
end;

procedure FMAMatrixExpm1Row(Dest, Src : PSingle; Width : NativeInt); assembler;
var
   SavedMXCSR, MaskedMXCSR : LongWord;
asm
   {$IFDEF UNIX}
   mov r8, rdx;
   mov rdx, rsi;
   mov rcx, rdi;
   {$ENDIF}

   stmxcsr SavedMXCSR;
   mov eax, SavedMXCSR;
   or eax, $1F80;
   mov MaskedMXCSR, eax;
   ldmxcsr MaskedMXCSR;

   shl r8, 2;
   test r8, r8;
   jle @@done;
   xor rax, rax;
   @@loop:
      vmovups ymm11, [rdx + rax];
      vmovaps ymm0, ymm11;

      vminps ymm0, ymm0, [rip + cTrigExpHi_8];
      vmaxps ymm0, ymm0, [rip + cTrigExpLo_8];

      vmulps ymm1, ymm0, [rip + cTrigLog2EF_8];
      vroundps ymm1, ymm1, 0;
      vcvttps2dq ymm2, ymm1;

      vfnmadd231ps ymm0, ymm1, [rip + cTrigExpC1_8];
      vfnmadd231ps ymm0, ymm1, [rip + cTrigExpC2_8];

      vmulps ymm4, ymm0, ymm0;

      vmovups ymm5, [rip + cTrigExpP0_8];
      vfmadd213ps ymm5, ymm0, [rip + cTrigExpP1_8];
      vfmadd213ps ymm5, ymm0, [rip + cTrigExpP2_8];
      vfmadd213ps ymm5, ymm0, [rip + cTrigExpP3_8];
      vfmadd213ps ymm5, ymm0, [rip + cTrigExpP4_8];
      vfmadd213ps ymm5, ymm0, [rip + cTrigExpP5_8];
      vfmadd213ps ymm5, ymm4, ymm0;
      vaddps ymm5, ymm5, [rip + cTrigOne_8];

      vpaddd ymm2, ymm2, [rip + cTrigI127_8];
      vpslld ymm2, ymm2, 23;
      vmulps ymm5, ymm5, ymm2;

      vmovups ymm6, [rip + cTrigOne_8];
      vsubps ymm9, ymm5, ymm6;

      vmovups ymm6, [rip + cTrigExpM1C7_8];
      vfmadd213ps ymm6, ymm11, [rip + cTrigExpM1C6_8];
      vfmadd213ps ymm6, ymm11, [rip + cTrigExpM1C5_8];
      vfmadd213ps ymm6, ymm11, [rip + cTrigExpM1C4_8];
      vfmadd213ps ymm6, ymm11, [rip + cTrigExpM1C3_8];
      vfmadd213ps ymm6, ymm11, [rip + cTrigExpM1C2_8];
      vfmadd213ps ymm6, ymm11, [rip + cTrigOne_8];
      vmulps ymm6, ymm6, ymm11;

      vandps ymm8, ymm11, [rip + cAbsMask8];
      vcmpps ymm8, ymm8, [rip + cTrigQuarter_8], 1;
      vblendvps ymm9, ymm9, ymm6, ymm8;

      vcmpps ymm8, ymm11, [rip + cTrigExpOver_8], 14;
      vmovups ymm7, [rip + cTrigPosInf8];
      vblendvps ymm9, ymm9, ymm7, ymm8;

      vcmpps ymm8, ymm11, [rip + cTrigExpUnder_8], 1;
      vmovups ymm7, [rip + cTrigNegOne_8];
      vblendvps ymm9, ymm9, ymm7, ymm8;

      vcmpps ymm8, ymm11, ymm11, 3;
      vorps ymm9, ymm9, ymm8;

      vmovups [rcx + rax], ymm9;
      add rax, 32;
      cmp rax, r8;
      jb @@loop;

   @@done:
   ldmxcsr SavedMXCSR;
   vzeroupper;
end;

procedure FMAMatrixLog1pRow(Dest, Src : PSingle; Width : NativeInt); assembler;
var
   SavedMXCSR, MaskedMXCSR : LongWord;
asm
   {$IFDEF UNIX}
   mov r8, rdx;
   mov rdx, rsi;
   mov rcx, rdi;
   {$ENDIF}

   stmxcsr SavedMXCSR;
   mov eax, SavedMXCSR;
   or eax, $1F80;
   mov MaskedMXCSR, eax;
   ldmxcsr MaskedMXCSR;

   shl r8, 2;
   test r8, r8;
   jle @@done;
   xor rax, rax;
   @@loop:
      vmovups ymm10, [rdx + rax];
      vmovups ymm15, [rip + cTrigOne_8];
      vaddps ymm0, ymm10, ymm15;
      vsubps ymm12, ymm15, ymm0;
      vaddps ymm12, ymm12, ymm10;

      vandps ymm1, ymm0, [rip + cAbsMask8];
      vcmpps ymm13, ymm1, [rip + cTrigMinNormPos_8], 1;
      vmulps ymm4, ymm1, [rip + cTrigLogSubScale_8];
      vblendvps ymm1, ymm1, ymm4, ymm13;

      vmovdqa ymm2, ymm1;
      vpsrld ymm2, ymm2, 23;
      vpand ymm2, ymm2, [rip + cTrigI255_8];
      vpsubd ymm2, ymm2, [rip + cTrigI127_8];
      vcvtdq2ps ymm2, ymm2;
      vsubps ymm4, ymm2, [rip + cTrigLogSubExp_8];
      vblendvps ymm2, ymm2, ymm4, ymm13;

      vpand ymm3, ymm1, [rip + cTrigMantMask8];
      vpor ymm3, ymm3, [rip + cTrigExpOne8];
      vcmpps ymm14, ymm3, [rip + cTrigSqrt2_8], 14;
      vmulps ymm4, ymm3, [rip + cTrigHalf_8];
      vblendvps ymm3, ymm3, ymm4, ymm14;
      vaddps ymm4, ymm2, [rip + cTrigOne_8];
      vblendvps ymm2, ymm2, ymm4, ymm14;

      vmovups ymm15, [rip + cTrigOne_8];
      vsubps ymm4, ymm3, ymm15;
      vaddps ymm5, ymm3, ymm15;
      vdivps ymm4, ymm4, ymm5;
      vmulps ymm5, ymm4, ymm4;

      vmovups ymm6, [rip + cTrigLogZ9_8];
      vfmadd213ps ymm6, ymm5, [rip + cTrigLogZ7_8];
      vfmadd213ps ymm6, ymm5, [rip + cTrigLogZ5_8];
      vfmadd213ps ymm6, ymm5, [rip + cTrigLogZ3_8];
      vfmadd213ps ymm6, ymm5, [rip + cTrigOne_8];
      vmulps ymm6, ymm6, ymm4;
      vaddps ymm6, ymm6, ymm6;

      vfmadd231ps ymm6, ymm2, [rip + cTrigLogQ1_8];
      vfmadd231ps ymm6, ymm2, [rip + cTrigLogQ2_8];

      vdivps ymm7, ymm12, ymm0;
      vaddps ymm6, ymm6, ymm7;

      vcmpps ymm8, ymm10, [rip + cTrigNegOne_8], 0;
      vmovups ymm7, [rip + cTrigNegInf8];
      vblendvps ymm6, ymm6, ymm7, ymm8;

      vcmpps ymm8, ymm10, [rip + cTrigNegOne_8], 1;
      vorps ymm6, ymm6, ymm8;

      vmovups ymm7, [rip + cTrigPosInf8];
      vcmpps ymm8, ymm10, ymm7, 0;
      vblendvps ymm6, ymm6, ymm7, ymm8;

      vxorps ymm9, ymm9, ymm9;
      vcmpps ymm8, ymm10, ymm9, 0;
      vblendvps ymm6, ymm6, ymm10, ymm8;

      vcmpps ymm8, ymm10, ymm10, 3;
      vorps ymm6, ymm6, ymm8;

      vmovups [rcx + rax], ymm6;
      add rax, 32;
      cmp rax, r8;
      jb @@loop;

   @@done:
   ldmxcsr SavedMXCSR;
   vzeroupper;
end;

{$ENDIF}

end.

