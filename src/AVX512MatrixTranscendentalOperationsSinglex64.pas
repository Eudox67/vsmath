// ###################################################################
// #### This file is part of the vsmath project - a 32-bit, single-
// #### precision (mode objfpc) SIMD math library.
// ####
// #### Copyright 2026 Eudox67. All rights reserved.
// #### Licensed under the Apache License, Version 2.0 - see LICENSE.
// ####
// #### AVX-512 16-lane single-precision row kernels.
// ###################################################################
unit AVX512MatrixTranscendentalOperationsSinglex64;

// Elementwise out-of-place row kernels using AVX-512F/DQ/BW/VL and 16
// single-precision lanes per zmm register. Every kernel expects Width to be
// a positive multiple of 16 and has no scalar tail; the dispatch wrapper
// computes the 0..15 leftover columns with the scalar reference.

interface

{$MODE OBJFPC}{$H+}

{$I VsMath_CPU.inc}

{$IFDEF CPUX64}

uses MatrixConstSingle;

procedure AVX512MatrixExpScaledRow(Dest, Src : PSingle; Width : NativeInt; Scale : PSingle); assembler;
procedure AVX512MatrixLogScaledRow(Dest, Src : PSingle; Width : NativeInt; Scale : PSingle); assembler;
procedure AVX512MatrixSinRow(Dest, Src : PSingle; Width : NativeInt); assembler;
procedure AVX512MatrixCosRow(Dest, Src : PSingle; Width : NativeInt); assembler;
procedure AVX512MatrixTanRow(Dest, Src : PSingle; Width : NativeInt); assembler;
procedure AVX512MatrixTanhRow(Dest, Src : PSingle; Width : NativeInt); assembler;
procedure AVX512MatrixAtanRow(Dest, Src : PSingle; Width : NativeInt); assembler;
procedure AVX512MatrixCbrtRow(Dest, Src : PSingle; Width : NativeInt); assembler;
procedure AVX512MatrixSinhCoshRow(SinhDest, CosDest, Src : PSingle; Width : NativeInt); assembler;
procedure AVX512MatrixAsinhRow(Dest, Src : PSingle; Width : NativeInt); assembler;
procedure AVX512MatrixExpm1Row(Dest, Src : PSingle; Width : NativeInt); assembler;
procedure AVX512MatrixLog1pRow(Dest, Src : PSingle; Width : NativeInt); assembler;

{$ENDIF}

implementation

{$IFDEF CPUX64}

procedure AVX512MatrixExpScaledRow(Dest, Src : PSingle; Width : NativeInt; Scale : PSingle); assembler;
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
   vbroadcastss zmm30, [r9];
   vmovups zmm16, [rip + cTrigExpHi_16];
   vmovups zmm17, [rip + cTrigExpLo_16];
   vmovups zmm18, [rip + cTrigLog2EF_16];
   vmovups zmm19, [rip + cTrigExpC1_16];
   vmovups zmm20, [rip + cTrigExpC2_16];
   vmovups zmm21, [rip + cTrigExpP0_16];
   vmovups zmm22, [rip + cTrigExpP1_16];
   vmovups zmm23, [rip + cTrigExpP2_16];
   vmovups zmm24, [rip + cTrigExpP3_16];
   vmovups zmm25, [rip + cTrigExpP4_16];
   vmovups zmm26, [rip + cTrigExpP5_16];
   vmovups zmm27, [rip + cTrigOne_16];
   vmovups zmm28, [rip + cTrigExpOver_16];
   vmovups zmm29, [rip + cTrigExpUnder_16];
   xor rax, rax;
   @@loop:
      vmovups zmm0, [rdx + rax];
      vmulps zmm0, zmm0, zmm30;                 // scaled argument
      vminps zmm1, zmm0, zmm16;
      vmaxps zmm1, zmm1, zmm17;

      vmulps zmm2, zmm1, zmm18;
      vrndscaleps zmm2, zmm2, 0;
      vcvttps2dq zmm3, zmm2;

      vfnmadd231ps zmm1, zmm2, zmm19;
      vfnmadd231ps zmm1, zmm2, zmm20;
      vmulps zmm4, zmm1, zmm1;

      vmovaps zmm5, zmm21;
      vfmadd213ps zmm5, zmm1, zmm22;
      vfmadd213ps zmm5, zmm1, zmm23;
      vfmadd213ps zmm5, zmm1, zmm24;
      vfmadd213ps zmm5, zmm1, zmm25;
      vfmadd213ps zmm5, zmm1, zmm26;
      vfmadd213ps zmm5, zmm4, zmm1;
      vaddps zmm5, zmm5, zmm27;

      vpaddd zmm3, zmm3, [rip + cTrigI127_16];
      vpslld zmm3, zmm3, 23;
      vmulps zmm5, zmm5, zmm3;

      vcmpps k1, zmm0, zmm28, 14;
      vmovups zmm6, [rip + cTrigPosInf16];
      vmovaps zmm5{k1}, zmm6;
      vcmpps k2, zmm0, zmm29, 1;
      vxorps zmm7, zmm7, zmm7;
      vmovaps zmm5{k2}, zmm7;
      vcmpps k3, zmm0, zmm0, 3;
      vmovups zmm6, [rip + cTrigNaN16];
      vmovaps zmm5{k3}, zmm6;

      vmovups [rcx + rax], zmm5;
      add rax, 64;
      cmp rax, r8;
      jb @@loop;

   @@done:
   ldmxcsr SavedMXCSR;
   vzeroupper;
end;

procedure AVX512MatrixLogScaledRow(Dest, Src : PSingle; Width : NativeInt; Scale : PSingle); assembler;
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
   vbroadcastss zmm31, [r9];
   vmovups zmm16, [rip + cTrigMinNormPos_16];
   vmovups zmm17, [rip + cTrigHalf_16];
   vmovups zmm18, [rip + cTrigOne_16];
   vmovups zmm19, [rip + cTrigSqrtHalf_16];
   vmovups zmm20, [rip + cTrigLogP0_16];
   vmovups zmm21, [rip + cTrigLogP1_16];
   vmovups zmm22, [rip + cTrigLogP2_16];
   vmovups zmm23, [rip + cTrigLogP3_16];
   vmovups zmm24, [rip + cTrigLogP4_16];
   vmovups zmm25, [rip + cTrigLogP5_16];
   vmovups zmm26, [rip + cTrigLogP6_16];
   vmovups zmm27, [rip + cTrigLogP7_16];
   vmovups zmm28, [rip + cTrigLogP8_16];
   vmovups zmm29, [rip + cTrigLogQ1_16];
   vmovups zmm30, [rip + cTrigLogQ2_16];
   xor rax, rax;
   @@loop:
      vmovups zmm0, [rdx + rax];
      vmaxps zmm1, zmm0, zmm16;

      vpsrld zmm2, zmm1, 23;
      vpandd zmm1, zmm1, [rip + cTrigInvMant16];
      vorps zmm1, zmm1, zmm17;

      vpsubd zmm2, zmm2, [rip + cTrigI127_16];
      vcvtdq2ps zmm2, zmm2;
      vaddps zmm2, zmm2, zmm18;

      vcmpps k1, zmm1, zmm19, 1;
      vmovaps zmm4, zmm1;
      vsubps zmm1, zmm1, zmm18;
      vaddps zmm5, zmm4, zmm4;
      vsubps zmm5, zmm5, zmm18;
      vmovaps zmm1{k1}, zmm5;
      vsubps zmm5, zmm2, zmm18;
      vmovaps zmm2{k1}, zmm5;

      vmulps zmm6, zmm1, zmm1;

      vmovaps zmm5, zmm20;
      vfmadd213ps zmm5, zmm1, zmm21;
      vfmadd213ps zmm5, zmm1, zmm22;
      vfmadd213ps zmm5, zmm1, zmm23;
      vfmadd213ps zmm5, zmm1, zmm24;
      vfmadd213ps zmm5, zmm1, zmm25;
      vfmadd213ps zmm5, zmm1, zmm26;
      vfmadd213ps zmm5, zmm1, zmm27;
      vfmadd213ps zmm5, zmm1, zmm28;
      vmulps zmm5, zmm5, zmm1;
      vmulps zmm5, zmm5, zmm6;

      vfmadd231ps zmm5, zmm2, zmm29;
      vfnmadd231ps zmm5, zmm6, zmm17;
      vaddps zmm1, zmm1, zmm5;
      vfmadd231ps zmm1, zmm2, zmm30;
      vmulps zmm1, zmm1, zmm31;

      vxorps zmm3, zmm3, zmm3;
      vcmpps k1, zmm0, zmm3, 17;
      vmovups zmm7, [rip + cTrigNaN16];
      vmovaps zmm1{k1}, zmm7;
      vcmpps k2, zmm0, zmm3, 0;
      vmovups zmm7, [rip + cTrigNegInf16];
      vmovaps zmm1{k2}, zmm7;
      vcmpps k3, zmm0, zmm0, 3;
      vmovups zmm7, [rip + cTrigNaN16];
      vmovaps zmm1{k3}, zmm7;
      vmovups zmm7, [rip + cTrigPosInf16];
      vcmpps k4, zmm0, zmm7, 0;
      vmovaps zmm1{k4}, zmm7;

      vmovups [rcx + rax], zmm1;
      add rax, 64;
      cmp rax, r8;
      jb @@loop;

   @@done:
   ldmxcsr SavedMXCSR;
   vzeroupper;
end;

procedure AVX512MatrixSinRow(Dest, Src : PSingle; Width : NativeInt); assembler;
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
   vmovups zmm16, [rip + cTrigFourOverPi_16];
   vmovups zmm17, [rip + cTrigDP1_16];
   vmovups zmm18, [rip + cTrigDP2_16];
   vmovups zmm19, [rip + cTrigDP3_16];
   vmovups zmm20, [rip + cTrigSinP0_16];
   vmovups zmm21, [rip + cTrigSinP1_16];
   vmovups zmm22, [rip + cTrigSinP2_16];
   vmovups zmm23, [rip + cTrigCosP0_16];
   vmovups zmm24, [rip + cTrigCosP1_16];
   vmovups zmm25, [rip + cTrigCosP2_16];
   vmovups zmm26, [rip + cTrigHalf_16];
   vmovups zmm27, [rip + cTrigOne_16];
   vmovups zmm28, [rip + cTrigSign16];
   vmovups zmm29, [rip + cAbsMask16];
   xor rax, rax;
   @@loop:
      vmovups zmm0, [rdx + rax];
      vandps zmm2, zmm0, zmm28;
      vandps zmm0, zmm0, zmm29;

      vmulps zmm1, zmm0, zmm16;
      vcvttps2dq zmm3, zmm1;
      vpaddd zmm3, zmm3, [rip + cTrigI1_16];
      vpandd zmm3, zmm3, [rip + cTrigIInv1_16];
      vcvtdq2ps zmm1, zmm3;

      vptestmd k1, zmm3, [rip + cTrigI4_16];
      vxorps zmm4, zmm2, zmm28;
      vmovaps zmm2{k1}, zmm4;

      vfmadd231ps zmm0, zmm1, zmm17;
      vfmadd231ps zmm0, zmm1, zmm18;
      vfmadd231ps zmm0, zmm1, zmm19;

      vmulps zmm6, zmm0, zmm0;

      vmovaps zmm7, zmm23;
      vfmadd213ps zmm7, zmm6, zmm24;
      vfmadd213ps zmm7, zmm6, zmm25;
      vmulps zmm7, zmm7, zmm6;
      vmulps zmm7, zmm7, zmm6;
      vmulps zmm10, zmm6, zmm26;
      vsubps zmm7, zmm7, zmm10;
      vaddps zmm7, zmm7, zmm27;

      vmovaps zmm8, zmm20;
      vfmadd213ps zmm8, zmm6, zmm21;
      vfmadd213ps zmm8, zmm6, zmm22;
      vmulps zmm8, zmm8, zmm6;
      vfmadd213ps zmm8, zmm0, zmm0;

      vptestmd k2, zmm3, [rip + cTrigI2_16];
      vmovaps zmm10, zmm8;
      vmovaps zmm10{k2}, zmm7;
      vxorps zmm10, zmm10, zmm2;

      vmovups [rcx + rax], zmm10;
      add rax, 64;
      cmp rax, r8;
      jb @@loop;

   @@done:
   ldmxcsr SavedMXCSR;
   vzeroupper;
end;

procedure AVX512MatrixCosRow(Dest, Src : PSingle; Width : NativeInt); assembler;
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
   vmovups zmm16, [rip + cTrigFourOverPi_16];
   vmovups zmm17, [rip + cTrigDP1_16];
   vmovups zmm18, [rip + cTrigDP2_16];
   vmovups zmm19, [rip + cTrigDP3_16];
   vmovups zmm20, [rip + cTrigSinP0_16];
   vmovups zmm21, [rip + cTrigSinP1_16];
   vmovups zmm22, [rip + cTrigSinP2_16];
   vmovups zmm23, [rip + cTrigCosP0_16];
   vmovups zmm24, [rip + cTrigCosP1_16];
   vmovups zmm25, [rip + cTrigCosP2_16];
   vmovups zmm26, [rip + cTrigHalf_16];
   vmovups zmm27, [rip + cTrigOne_16];
   vmovups zmm28, [rip + cTrigSign16];
   vmovups zmm29, [rip + cAbsMask16];
   xor rax, rax;
   @@loop:
      vmovups zmm0, [rdx + rax];
      vandps zmm0, zmm0, zmm29;

      vmulps zmm1, zmm0, zmm16;
      vcvttps2dq zmm3, zmm1;
      vpaddd zmm3, zmm3, [rip + cTrigI1_16];
      vpandd zmm3, zmm3, [rip + cTrigIInv1_16];
      vcvtdq2ps zmm1, zmm3;

      vpsubd zmm3, zmm3, [rip + cTrigI2_16];
      vptestmd k1, zmm3, [rip + cTrigI4_16];
      vmovaps zmm4, zmm28;
      vxorps zmm5, zmm5, zmm5;
      vmovaps zmm4{k1}, zmm5;
      vptestmd k2, zmm3, [rip + cTrigI2_16];

      vfmadd231ps zmm0, zmm1, zmm17;
      vfmadd231ps zmm0, zmm1, zmm18;
      vfmadd231ps zmm0, zmm1, zmm19;

      vmulps zmm6, zmm0, zmm0;

      vmovaps zmm7, zmm23;
      vfmadd213ps zmm7, zmm6, zmm24;
      vfmadd213ps zmm7, zmm6, zmm25;
      vmulps zmm7, zmm7, zmm6;
      vmulps zmm7, zmm7, zmm6;
      vmulps zmm10, zmm6, zmm26;
      vsubps zmm7, zmm7, zmm10;
      vaddps zmm7, zmm7, zmm27;

      vmovaps zmm8, zmm20;
      vfmadd213ps zmm8, zmm6, zmm21;
      vfmadd213ps zmm8, zmm6, zmm22;
      vmulps zmm8, zmm8, zmm6;
      vfmadd213ps zmm8, zmm0, zmm0;

      vmovaps zmm10, zmm8;
      vmovaps zmm10{k2}, zmm7;
      vxorps zmm10, zmm10, zmm4;

      vmovups [rcx + rax], zmm10;
      add rax, 64;
      cmp rax, r8;
      jb @@loop;

   @@done:
   ldmxcsr SavedMXCSR;
   vzeroupper;
end;

procedure AVX512MatrixTanRow(Dest, Src : PSingle; Width : NativeInt); assembler;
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
   vmovups zmm16, [rip + cTrigFourOverPi_16];
   vmovups zmm17, [rip + cTrigDP1_16];
   vmovups zmm18, [rip + cTrigDP2_16];
   vmovups zmm19, [rip + cTrigDP3_16];
   vmovups zmm20, [rip + cTrigSinP0_16];
   vmovups zmm21, [rip + cTrigSinP1_16];
   vmovups zmm22, [rip + cTrigSinP2_16];
   vmovups zmm23, [rip + cTrigCosP0_16];
   vmovups zmm24, [rip + cTrigCosP1_16];
   vmovups zmm25, [rip + cTrigCosP2_16];
   vmovups zmm26, [rip + cTrigHalf_16];
   vmovups zmm27, [rip + cTrigOne_16];
   vmovups zmm28, [rip + cTrigSign16];
   vmovups zmm29, [rip + cAbsMask16];
   xor rax, rax;
   @@loop:
      vmovups zmm0, [rdx + rax];
      vandps zmm2, zmm0, zmm28;
      vandps zmm0, zmm0, zmm29;

      vmulps zmm1, zmm0, zmm16;
      vcvttps2dq zmm3, zmm1;
      vpaddd zmm3, zmm3, [rip + cTrigI1_16];
      vpandd zmm3, zmm3, [rip + cTrigIInv1_16];
      vcvtdq2ps zmm1, zmm3;

      vptestmd k1, zmm3, [rip + cTrigI4_16];
      vxorps zmm4, zmm2, zmm28;
      vmovaps zmm2{k1}, zmm4;

      vpsubd zmm5, zmm3, [rip + cTrigI2_16];
      vptestmd k2, zmm5, [rip + cTrigI4_16];
      vmovaps zmm4, zmm28;
      vxorps zmm12, zmm12, zmm12;
      vmovaps zmm4{k2}, zmm12;

      vptestmd k3, zmm3, [rip + cTrigI2_16];

      vfmadd231ps zmm0, zmm1, zmm17;
      vfmadd231ps zmm0, zmm1, zmm18;
      vfmadd231ps zmm0, zmm1, zmm19;
      vmulps zmm6, zmm0, zmm0;

      vmovaps zmm7, zmm23;
      vfmadd213ps zmm7, zmm6, zmm24;
      vfmadd213ps zmm7, zmm6, zmm25;
      vmulps zmm7, zmm7, zmm6;
      vmulps zmm7, zmm7, zmm6;
      vmulps zmm10, zmm6, zmm26;
      vsubps zmm7, zmm7, zmm10;
      vaddps zmm7, zmm7, zmm27;

      vmovaps zmm8, zmm20;
      vfmadd213ps zmm8, zmm6, zmm21;
      vfmadd213ps zmm8, zmm6, zmm22;
      vmulps zmm8, zmm8, zmm6;
      vfmadd213ps zmm8, zmm0, zmm0;

      vmovaps zmm10, zmm8;
      vmovaps zmm10{k3}, zmm7;
      vxorps zmm10, zmm10, zmm2;

      vmovaps zmm11, zmm7;
      vmovaps zmm11{k3}, zmm8;
      vxorps zmm11, zmm11, zmm4;

      vdivps zmm10, zmm10, zmm11;
      vmovups [rcx + rax], zmm10;
      add rax, 64;
      cmp rax, r8;
      jb @@loop;

   @@done:
   ldmxcsr SavedMXCSR;
   vzeroupper;
end;

procedure AVX512MatrixTanhRow(Dest, Src : PSingle; Width : NativeInt); assembler;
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
   vmovups zmm16, [rip + cTrigExpHi_16];
   vmovups zmm17, [rip + cTrigExpLo_16];
   vmovups zmm18, [rip + cTrigLog2EF_16];
   vmovups zmm19, [rip + cTrigExpC1_16];
   vmovups zmm20, [rip + cTrigExpC2_16];
   vmovups zmm21, [rip + cTrigExpP0_16];
   vmovups zmm22, [rip + cTrigExpP1_16];
   vmovups zmm23, [rip + cTrigExpP2_16];
   vmovups zmm24, [rip + cTrigExpP3_16];
   vmovups zmm25, [rip + cTrigExpP4_16];
   vmovups zmm26, [rip + cTrigExpP5_16];
   vmovups zmm27, [rip + cTrigOne_16];
   vmovups zmm28, [rip + cTrigTwo_16];
   vmovups zmm29, [rip + cTrigSign16];
   vmovups zmm30, [rip + cAbsMask16];
   xor rax, rax;
   @@loop:
      vmovups zmm0, [rdx + rax];
      vandps zmm1, zmm0, zmm30;
      vaddps zmm1, zmm1, zmm1;

      vminps zmm1, zmm1, zmm16;
      vmaxps zmm1, zmm1, zmm17;
      vmulps zmm2, zmm1, zmm18;
      vrndscaleps zmm2, zmm2, 0;
      vcvttps2dq zmm3, zmm2;
      vfnmadd231ps zmm1, zmm2, zmm19;
      vfnmadd231ps zmm1, zmm2, zmm20;
      vmulps zmm4, zmm1, zmm1;

      vmovaps zmm5, zmm21;
      vfmadd213ps zmm5, zmm1, zmm22;
      vfmadd213ps zmm5, zmm1, zmm23;
      vfmadd213ps zmm5, zmm1, zmm24;
      vfmadd213ps zmm5, zmm1, zmm25;
      vfmadd213ps zmm5, zmm1, zmm26;
      vfmadd213ps zmm5, zmm4, zmm1;
      vaddps zmm5, zmm5, zmm27;

      vpaddd zmm3, zmm3, [rip + cTrigI127_16];
      vpslld zmm3, zmm3, 23;
      vmulps zmm5, zmm5, zmm3;

      vaddps zmm5, zmm5, zmm27;
      vmovaps zmm6, zmm28;
      vdivps zmm6, zmm6, zmm5;
      vmovaps zmm7, zmm27;
      vsubps zmm5, zmm7, zmm6;

      vandps zmm8, zmm0, zmm29;
      vorps zmm5, zmm5, zmm8;

      vcmpps k1, zmm0, zmm0, 3;
      vmovups zmm9, [rip + cTrigNaN16];
      vmovaps zmm5{k1}, zmm9;

      vmovups [rcx + rax], zmm5;
      add rax, 64;
      cmp rax, r8;
      jb @@loop;

   @@done:
   ldmxcsr SavedMXCSR;
   vzeroupper;
end;

procedure AVX512MatrixAtanRow(Dest, Src : PSingle; Width : NativeInt); assembler;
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
   vmovups zmm16, [rip + cTrigOne_16];
   vmovups zmm17, [rip + cTrigTanPi8_16];
   vmovups zmm18, [rip + cTrigAtanP6_16];
   vmovups zmm19, [rip + cTrigAtanP5_16];
   vmovups zmm20, [rip + cTrigAtanP4_16];
   vmovups zmm21, [rip + cTrigAtanP3_16];
   vmovups zmm22, [rip + cTrigAtanP2_16];
   vmovups zmm23, [rip + cTrigAtanP1_16];
   vmovups zmm24, [rip + cTrigAtanP0_16];
   vmovups zmm25, [rip + cTrigPiOver4_16];
   vmovups zmm26, [rip + cTrigPiOver2_16];
   vmovups zmm27, [rip + cTrigSign16];
   vmovups zmm28, [rip + cAbsMask16];
   xor rax, rax;
   @@loop:
      vmovups zmm0, [rdx + rax];
      vandps zmm1, zmm0, zmm27;
      vandps zmm2, zmm0, zmm28;

      vmovaps zmm3, zmm16;
      vcmpps k1, zmm2, zmm3, 30;
      vdivps zmm4, zmm3, zmm2;
      vmovaps zmm2{k1}, zmm4;

      vcmpps k2, zmm2, zmm17, 30;
      vsubps zmm3, zmm2, zmm16;
      vaddps zmm4, zmm2, zmm16;
      vdivps zmm3, zmm3, zmm4;
      vmovaps zmm2{k2}, zmm3;

      vmulps zmm5, zmm2, zmm2;
      vmovaps zmm6, zmm18;
      vfmadd213ps zmm6, zmm5, zmm19;
      vfmadd213ps zmm6, zmm5, zmm20;
      vfmadd213ps zmm6, zmm5, zmm21;
      vfmadd213ps zmm6, zmm5, zmm22;
      vfmadd213ps zmm6, zmm5, zmm23;
      vfmadd213ps zmm6, zmm5, zmm24;
      vmulps zmm6, zmm6, zmm5;
      vfmadd213ps zmm6, zmm2, zmm2;

      vaddps zmm7, zmm6, zmm25;
      vmovaps zmm6{k2}, zmm7;
      vmovaps zmm7, zmm26;
      vsubps zmm7, zmm7, zmm6;
      vmovaps zmm6{k1}, zmm7;

      vandps zmm6, zmm6, zmm28;
      vorps zmm6, zmm6, zmm1;
      vmovups [rcx + rax], zmm6;
      add rax, 64;
      cmp rax, r8;
      jb @@loop;

   @@done:
   ldmxcsr SavedMXCSR;
   vzeroupper;
end;

procedure AVX512MatrixCbrtRow(Dest, Src : PSingle; Width : NativeInt); assembler;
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
   vmovups zmm30, [rip + cTrigTwo_16];
   vmovups zmm31, [rip + cTrigThird_16];
   vmovups zmm16, [rip + cTrigMinNormPos_16];
   vmovups zmm17, [rip + cTrigCbrtSubScale_16];
   vmovups zmm19, [rip + cTrigCbrtSubInv_16];
   vmovups zmm20, [rip + cTrigSign16];
   vmovups zmm21, [rip + cAbsMask16];
   xor rax, rax;
   @@loop:
      vmovups zmm0, [rdx + rax];
      vandps zmm1, zmm0, zmm20;
      vandps zmm2, zmm0, zmm21;

      vcmpps k1, zmm2, zmm16, 1;
      vmovaps zmm3, zmm2;
      vmulps zmm4, zmm2, zmm17;
      vmovaps zmm3{k1}, zmm4;

      vcvtdq2ps zmm4, zmm3;
      vmulps zmm4, zmm4, zmm31;
      vcvttps2dq zmm4, zmm4;
      vpaddd zmm4, zmm4, [rip + cTrigCbrtMagic16];

      vmulps zmm5, zmm4, zmm4;
      vdivps zmm5, zmm3, zmm5;
      vmulps zmm6, zmm4, zmm30;
      vaddps zmm6, zmm6, zmm5;
      vmulps zmm4, zmm6, zmm31;

      vmulps zmm5, zmm4, zmm4;
      vdivps zmm5, zmm3, zmm5;
      vmulps zmm6, zmm4, zmm30;
      vaddps zmm6, zmm6, zmm5;
      vmulps zmm4, zmm6, zmm31;

      vmulps zmm5, zmm4, zmm4;
      vdivps zmm5, zmm3, zmm5;
      vmulps zmm6, zmm4, zmm30;
      vaddps zmm6, zmm6, zmm5;
      vmulps zmm4, zmm6, zmm31;

      vmulps zmm5, zmm4, zmm19;
      vmovaps zmm4{k1}, zmm5;

      vxorps zmm7, zmm7, zmm7;
      vcmpps k2, zmm2, zmm7, 0;
      vmovaps zmm4{k2}, zmm0;
      vmovups zmm8, [rip + cTrigPosInf16];
      vcmpps k3, zmm2, zmm8, 0;
      vmovaps zmm4{k3}, zmm8;
      vorps zmm4, zmm4, zmm1;
      vcmpps k4, zmm0, zmm0, 3;
      vmovups zmm9, [rip + cTrigNaN16];
      vmovaps zmm4{k4}, zmm9;

      vmovups [rcx + rax], zmm4;
      add rax, 64;
      cmp rax, r8;
      jb @@loop;

   @@done:
   ldmxcsr SavedMXCSR;
   vzeroupper;
end;

procedure AVX512MatrixSinhCoshRow(SinhDest, CosDest, Src : PSingle; Width : NativeInt); assembler;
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
   vmovups zmm16, [rip + cTrigExpP0_16];
   vmovups zmm17, [rip + cTrigExpP1_16];
   vmovups zmm18, [rip + cTrigExpP2_16];
   vmovups zmm19, [rip + cTrigExpP3_16];
   vmovups zmm20, [rip + cTrigExpP4_16];
   vmovups zmm21, [rip + cTrigExpP5_16];
   vmovups zmm22, [rip + cTrigExpC1_16];
   vmovups zmm23, [rip + cTrigExpC2_16];
   vmovups zmm24, [rip + cTrigExpHi_16];
   vmovups zmm25, [rip + cTrigLog2EF_16];
   vmovups zmm26, [rip + cTrigOne_16];
   vmovups zmm27, [rip + cTrigHalf_16];
   vmovups zmm28, [rip + cTrigSinhC9_16];
   vmovups zmm29, [rip + cTrigSinhC7_16];
   vmovups zmm30, [rip + cTrigSinhC5_16];
   vmovups zmm31, [rip + cTrigSinhC3_16];
   xor rax, rax;
   @@loop:
      vmovups zmm0, [r8 + rax];
      vandps zmm1, zmm0, [rip + cTrigSign16];
      vandps zmm2, zmm0, [rip + cAbsMask16];

      vminps zmm3, zmm2, zmm24;
      vmulps zmm4, zmm3, zmm25;
      vrndscaleps zmm4, zmm4, 0;
      vcvttps2dq zmm5, zmm4;
      vfnmadd231ps zmm3, zmm4, zmm22;
      vfnmadd231ps zmm3, zmm4, zmm23;
      vmulps zmm6, zmm3, zmm3;

      vmovaps zmm7, zmm16;
      vfmadd213ps zmm7, zmm3, zmm17;
      vfmadd213ps zmm7, zmm3, zmm18;
      vfmadd213ps zmm7, zmm3, zmm19;
      vfmadd213ps zmm7, zmm3, zmm20;
      vfmadd213ps zmm7, zmm3, zmm21;
      vfmadd213ps zmm7, zmm6, zmm3;
      vaddps zmm7, zmm7, zmm26;

      vpaddd zmm5, zmm5, [rip + cTrigI127_16];
      vpslld zmm5, zmm5, 23;
      vmulps zmm8, zmm7, zmm5;                  // e = exp(ax)

      vmovaps zmm9, zmm26;
      vdivps zmm9, zmm9, zmm8;                  // 1/e
      vmovaps zmm10, zmm27;
      vsubps zmm11, zmm8, zmm9;
      vmulps zmm11, zmm11, zmm10;               // sinh normal
      vaddps zmm12, zmm8, zmm9;
      vmulps zmm12, zmm12, zmm10;               // cosh normal

      vmulps zmm13, zmm2, zmm2;                 // ax^2
      vmovaps zmm14, zmm28;
      vfmadd213ps zmm14, zmm13, zmm29;
      vfmadd213ps zmm14, zmm13, zmm30;
      vfmadd213ps zmm14, zmm13, zmm31;
      vfmadd213ps zmm14, zmm13, zmm26;
      vmulps zmm14, zmm14, zmm2;                // sinh series

      vmovups zmm15, [rip + cTrigCoshC8_16];
      vfmadd213ps zmm15, zmm13, [rip + cTrigCoshC6_16];
      vfmadd213ps zmm15, zmm13, [rip + cTrigCoshC4_16];
      vfmadd213ps zmm15, zmm13, [rip + cTrigCoshC2_16];
      vfmadd213ps zmm15, zmm13, zmm26; // cosh series

      vcmpps k1, zmm2, zmm27, 1;
      vmovaps zmm11{k1}, zmm14;
      vmovaps zmm12{k1}, zmm15;

      vcmpps k2, zmm2, [rip + cTrigExpOver_16], 14;
      vmovups zmm10, [rip + cTrigPosInf16];
      vmovaps zmm11{k2}, zmm10;
      vmovaps zmm12{k2}, zmm10;

      vcmpps k3, zmm0, zmm0, 3;
      vmovups zmm10, [rip + cTrigNaN16];
      vmovaps zmm11{k3}, zmm10;
      vmovaps zmm12{k3}, zmm10;

      vorps zmm11, zmm11, zmm1;

      test rdx, rdx;
      jz @@skipcos;
      vmovups [rdx + rax], zmm12;
   @@skipcos:
      test rcx, rcx;
      jz @@skipsin;
      vmovups [rcx + rax], zmm11;
   @@skipsin:
      add rax, 64;
      cmp rax, r9;
      jb @@loop;

   @@done:
   ldmxcsr SavedMXCSR;
   vzeroupper;
end;

procedure AVX512MatrixAsinhRow(Dest, Src : PSingle; Width : NativeInt); assembler;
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
   vmovups zmm16, [rip + cTrigLogP0_16];
   vmovups zmm17, [rip + cTrigLogP1_16];
   vmovups zmm18, [rip + cTrigLogP2_16];
   vmovups zmm19, [rip + cTrigLogP3_16];
   vmovups zmm20, [rip + cTrigLogP4_16];
   vmovups zmm21, [rip + cTrigLogP5_16];
   vmovups zmm22, [rip + cTrigLogP6_16];
   vmovups zmm23, [rip + cTrigLogP7_16];
   vmovups zmm24, [rip + cTrigLogP8_16];
   vmovups zmm25, [rip + cTrigLogQ1_16];
   vmovups zmm26, [rip + cTrigLogQ2_16];
   vmovups zmm27, [rip + cTrigOne_16];
   vmovups zmm28, [rip + cTrigHalf_16];
   vmovups zmm29, [rip + cTrigAsinhS3_16];
   vmovups zmm30, [rip + cTrigAsinhS5_16];
   vmovups zmm31, [rip + cTrigAsinhS7_16];
   xor rax, rax;
   @@loop:
      vmovups zmm0, [rdx + rax];
      vandps zmm1, zmm0, [rip + cTrigSign16];
      vandps zmm2, zmm0, [rip + cAbsMask16];

      vminps zmm3, zmm2, [rip + cTrigAsinhLarge_16];
      vmulps zmm4, zmm3, zmm3;
      vaddps zmm4, zmm4, zmm27;
      vsqrtps zmm4, zmm4;
      vaddps zmm5, zmm3, zmm4;

      vcmpps k1, zmm2, [rip + cTrigAsinhLarge_16], 14;
      vmovaps zmm5{k1}, zmm2;
      vxorps zmm6, zmm6, zmm6;
      vmovups zmm7, [rip + cTrigLn2_16];
      vmovaps zmm6{k1}, zmm7;

      vpsrld zmm7, zmm5, 23;
      vpandd zmm5, zmm5, [rip + cTrigInvMant16];
      vorps zmm5, zmm5, zmm28;
      vpsubd zmm7, zmm7, [rip + cTrigI127_16];
      vcvtdq2ps zmm7, zmm7;
      vaddps zmm7, zmm7, zmm27;

      vcmpps k2, zmm5, [rip + cTrigSqrtHalf_16], 1;
      vmovaps zmm8, zmm5;
      vsubps zmm5, zmm5, zmm27;
      vaddps zmm9, zmm8, zmm8;
      vsubps zmm9, zmm9, zmm27;
      vmovaps zmm5{k2}, zmm9;
      vsubps zmm9, zmm7, zmm27;
      vmovaps zmm7{k2}, zmm9;

      vmulps zmm8, zmm5, zmm5;
      vmovaps zmm9, zmm16;
      vfmadd213ps zmm9, zmm5, zmm17;
      vfmadd213ps zmm9, zmm5, zmm18;
      vfmadd213ps zmm9, zmm5, zmm19;
      vfmadd213ps zmm9, zmm5, zmm20;
      vfmadd213ps zmm9, zmm5, zmm21;
      vfmadd213ps zmm9, zmm5, zmm22;
      vfmadd213ps zmm9, zmm5, zmm23;
      vfmadd213ps zmm9, zmm5, zmm24;
      vmulps zmm9, zmm9, zmm5;
      vmulps zmm9, zmm9, zmm8;
      vfmadd231ps zmm9, zmm7, zmm25;
      vfnmadd231ps zmm9, zmm8, zmm28;
      vaddps zmm5, zmm5, zmm9;
      vfmadd231ps zmm5, zmm7, zmm26;
      vaddps zmm5, zmm5, zmm6;

      vmulps zmm10, zmm2, zmm2;
      vmovups zmm11, [rip + cTrigAsinhS9_16];
      vfmadd213ps zmm11, zmm10, zmm31;
      vfmadd213ps zmm11, zmm10, zmm30;
      vfmadd213ps zmm11, zmm10, zmm29;
      vfmadd213ps zmm11, zmm10, zmm27;
      vmulps zmm11, zmm11, zmm2;

      vcmpps k3, zmm2, [rip + cTrigQuarter_16], 1;
      vmovaps zmm5{k3}, zmm11;

      vmovups zmm12, [rip + cTrigPosInf16];
      vcmpps k4, zmm2, zmm12, 0;
      vmovaps zmm5{k4}, zmm12;
      vcmpps k5, zmm0, zmm0, 3;
      vmovups zmm12, [rip + cTrigNaN16];
      vmovaps zmm5{k5}, zmm12;

      vorps zmm5, zmm5, zmm1;
      vmovups [rcx + rax], zmm5;
      add rax, 64;
      cmp rax, r8;
      jb @@loop;

   @@done:
   ldmxcsr SavedMXCSR;
   vzeroupper;
end;

procedure AVX512MatrixExpm1Row(Dest, Src : PSingle; Width : NativeInt); assembler;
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
   vmovups zmm16, [rip + cTrigExpHi_16];
   vmovups zmm17, [rip + cTrigExpLo_16];
   vmovups zmm18, [rip + cTrigLog2EF_16];
   vmovups zmm19, [rip + cTrigExpC1_16];
   vmovups zmm20, [rip + cTrigExpC2_16];
   vmovups zmm21, [rip + cTrigExpP0_16];
   vmovups zmm22, [rip + cTrigExpP1_16];
   vmovups zmm23, [rip + cTrigExpP2_16];
   vmovups zmm24, [rip + cTrigExpP3_16];
   vmovups zmm25, [rip + cTrigExpP4_16];
   vmovups zmm26, [rip + cTrigExpP5_16];
   vmovups zmm27, [rip + cTrigOne_16];
   vmovups zmm28, [rip + cTrigExpOver_16];
   vmovups zmm29, [rip + cTrigExpUnder_16];
   vmovups zmm30, [rip + cTrigQuarter_16];
   vmovups zmm31, [rip + cTrigNegOne_16];
   xor rax, rax;
   @@loop:
      vmovups zmm0, [rdx + rax];
      vmovaps zmm1, zmm0;
      vminps zmm1, zmm1, zmm16;
      vmaxps zmm1, zmm1, zmm17;

      vmulps zmm2, zmm1, zmm18;
      vrndscaleps zmm2, zmm2, 0;
      vcvttps2dq zmm3, zmm2;
      vfnmadd231ps zmm1, zmm2, zmm19;
      vfnmadd231ps zmm1, zmm2, zmm20;
      vmulps zmm4, zmm1, zmm1;

      vmovaps zmm5, zmm21;
      vfmadd213ps zmm5, zmm1, zmm22;
      vfmadd213ps zmm5, zmm1, zmm23;
      vfmadd213ps zmm5, zmm1, zmm24;
      vfmadd213ps zmm5, zmm1, zmm25;
      vfmadd213ps zmm5, zmm1, zmm26;
      vfmadd213ps zmm5, zmm4, zmm1;
      vaddps zmm5, zmm5, zmm27;

      vpaddd zmm3, zmm3, [rip + cTrigI127_16];
      vpslld zmm3, zmm3, 23;
      vmulps zmm5, zmm5, zmm3;
      vsubps zmm9, zmm5, zmm27;

      vmovups zmm6, [rip + cTrigExpM1C7_16];
      vfmadd213ps zmm6, zmm0, [rip + cTrigExpM1C6_16];
      vfmadd213ps zmm6, zmm0, [rip + cTrigExpM1C5_16];
      vfmadd213ps zmm6, zmm0, [rip + cTrigExpM1C4_16];
      vfmadd213ps zmm6, zmm0, [rip + cTrigExpM1C3_16];
      vfmadd213ps zmm6, zmm0, [rip + cTrigExpM1C2_16];
      vfmadd213ps zmm6, zmm0, zmm27;
      vmulps zmm6, zmm6, zmm0;

      vandps zmm8, zmm0, [rip + cAbsMask16];
      vcmpps k1, zmm8, zmm30, 1;
      vmovaps zmm9{k1}, zmm6;

      vcmpps k2, zmm0, zmm28, 14;
      vmovups zmm7, [rip + cTrigPosInf16];
      vmovaps zmm9{k2}, zmm7;
      vcmpps k3, zmm0, zmm29, 1;
      vmovaps zmm9{k3}, zmm31;
      vcmpps k4, zmm0, zmm0, 3;
      vmovups zmm7, [rip + cTrigNaN16];
      vmovaps zmm9{k4}, zmm7;

      vmovups [rcx + rax], zmm9;
      add rax, 64;
      cmp rax, r8;
      jb @@loop;

   @@done:
   ldmxcsr SavedMXCSR;
   vzeroupper;
end;

procedure AVX512MatrixLog1pRow(Dest, Src : PSingle; Width : NativeInt); assembler;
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
   vmovups zmm16, [rip + cTrigOne_16];
   vmovups zmm17, [rip + cTrigHalf_16];
   vmovups zmm18, [rip + cTrigLogSubScale_16];
   vmovups zmm19, [rip + cTrigLogSubExp_16];
   vmovups zmm20, [rip + cTrigSqrt2_16];
   vmovups zmm21, [rip + cTrigLogZ9_16];
   vmovups zmm22, [rip + cTrigLogZ7_16];
   vmovups zmm23, [rip + cTrigLogZ5_16];
   vmovups zmm24, [rip + cTrigLogZ3_16];
   vmovups zmm25, [rip + cTrigLogQ1_16];
   vmovups zmm26, [rip + cTrigLogQ2_16];
   vmovups zmm27, [rip + cTrigMinNormPos_16];
   xor rax, rax;
   @@loop:
      vmovups zmm10, [rdx + rax];
      vaddps zmm0, zmm10, zmm16;
      vsubps zmm12, zmm16, zmm0;
      vaddps zmm12, zmm12, zmm10;

      vandps zmm1, zmm0, [rip + cAbsMask16];
      vcmpps k1, zmm1, zmm27, 1;
      vmulps zmm4, zmm1, zmm18;
      vmovaps zmm1{k1}, zmm4;
      vpsrld zmm2, zmm1, 23;
      vpandd zmm2, zmm2, [rip + cTrigI255_16];
      vpsubd zmm2, zmm2, [rip + cTrigI127_16];
      vcvtdq2ps zmm2, zmm2;
      vsubps zmm4, zmm2, zmm19;
      vmovaps zmm2{k1}, zmm4;

      vpandd zmm3, zmm1, [rip + cTrigMantMask16];
      vpord zmm3, zmm3, [rip + cTrigExpOne16];
      vcmpps k2, zmm3, zmm20, 14;
      vmulps zmm4, zmm3, zmm17;
      vmovaps zmm3{k2}, zmm4;
      vaddps zmm4, zmm2, zmm16;
      vmovaps zmm2{k2}, zmm4;

      vsubps zmm4, zmm3, zmm16;
      vaddps zmm5, zmm3, zmm16;
      vdivps zmm4, zmm4, zmm5;
      vmulps zmm5, zmm4, zmm4;

      vmovaps zmm6, zmm21;
      vfmadd213ps zmm6, zmm5, zmm22;
      vfmadd213ps zmm6, zmm5, zmm23;
      vfmadd213ps zmm6, zmm5, zmm24;
      vfmadd213ps zmm6, zmm5, zmm16;
      vmulps zmm6, zmm6, zmm4;
      vaddps zmm6, zmm6, zmm6;
      vfmadd231ps zmm6, zmm2, zmm25;
      vfmadd231ps zmm6, zmm2, zmm26;

      vdivps zmm7, zmm12, zmm0;
      vaddps zmm6, zmm6, zmm7;

      vcmpps k1, zmm10, [rip + cTrigNegOne_16], 0;
      vmovups zmm7, [rip + cTrigNegInf16];
      vmovaps zmm6{k1}, zmm7;
      vcmpps k2, zmm10, [rip + cTrigNegOne_16], 1;
      vmovups zmm7, [rip + cTrigNaN16];
      vmovaps zmm6{k2}, zmm7;
      vmovups zmm7, [rip + cTrigPosInf16];
      vcmpps k3, zmm10, zmm7, 0;
      vmovaps zmm6{k3}, zmm7;
      vxorps zmm8, zmm8, zmm8;
      vcmpps k4, zmm10, zmm8, 0;
      vmovaps zmm6{k4}, zmm10;
      vcmpps k5, zmm10, zmm10, 3;
      vmovups zmm7, [rip + cTrigNaN16];
      vmovaps zmm6{k5}, zmm7;

      vmovups [rcx + rax], zmm6;
      add rax, 64;
      cmp rax, r8;
      jb @@loop;

   @@done:
   ldmxcsr SavedMXCSR;
   vzeroupper;
end;

{$ENDIF}

end.
