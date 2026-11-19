/* Double-precision vector tanpi function.
   tanpi(x) computes tan(pi * x)

   Based on RISC-V Vector Library for Math (rvvlm) trigpi argument reduction:
   reduce using N = rint(2x) and rem = 2x - N, then compute sin(pi*x) and
   cos(pi*x) on a reduced argument |rem*pi/2| <= pi/4 and return sin/cos.

   Copyright (C) 2026 Free Software Foundation, Inc.
   This file is part of the GNU C Library.

   The GNU C Library is free software; you can redistribute it and/or
   modify it under the terms of the GNU Lesser General Public
   License as published by the Free Software Foundation; either
   version 2.1 of the License, or (at your option) any later version.

   The GNU C Library is distributed in the hope that it will be useful,
   but WITHOUT ANY WARRANTY; without even the implied warranty of
   MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU
   Lesser General Public License for more details.

   You should have received a copy of the GNU Lesser General Public
   License along with this program; if not, see
   <https://www.gnu.org/licenses/>.  */

#include <vecmath_config.h>
#include <v_math.h>

#ifndef RVV_LIBMVEC_IMPL_NAME
# error "RVV_LIBMVEC_IMPL_NAME must be defined for RVV libmvec skeleton"
#endif
#ifndef V_MATH_FUNC
# error "V_MATH_FUNC must be defined for RVV libmvec skeleton"
#endif

/* This version computes tanpi(x) = tan(pi*x) via sin(pi*x) / cos(pi*x) with
   trigpi reduction.  */

static VFLOAT
RVV_LIBMVEC_IMPL_NAME (V_MATH_FUNC, LMUL) (VFLOAT x, size_t vlen)
{
  VFLOAT vx_orig = x;
  VFLOAT vx, vy, vy_special;
  VBOOL special_args;
  VUINT expo_x;
  VINT n;

  SET_ROUNDTONEAREST;

  vx = __riscv_vfsgnj (vx_orig, fp_posOne, vlen);
  expo_x = __riscv_vsrl (F_AS_U (vx), MAN_LEN, vlen);

  /* Special cases: NaN/Inf and very small |x|.  */
  VUINT vclass = __riscv_vfclass (vx_orig, vlen);
  VBOOL NaN_Inf;
  IDENTIFY (vclass, class_NaN | class_Inf, NaN_Inf, vlen);
  VBOOL small_x = __riscv_vmsleu (expo_x, EXP_BIAS - MAN_LEN - 5, vlen);
  special_args = __riscv_vmor (NaN_Inf, small_x, vlen);

  vy_special = VFMV_VF (fp_posZero, vlen);
  UINT nb_special_args = __riscv_vcpop (special_args, vlen);
  if (nb_special_args > 0)
    {
      /* For very small |x|, tan(pi*x) ~= pi*x.  */
      vy_special = __riscv_vfmul (small_x, vx_orig, RVV_PI_MID_D, vlen);
      vy_special
          = __riscv_vfmadd (small_x, vx_orig, RVV_PI_HI_D, vy_special,
                            vlen);

      /* Substitute Inf with sNaN and propagate NaNs via x+x.  */
      VBOOL id_mask;
      IDENTIFY (vclass, class_Inf, id_mask, vlen);
      VFLOAT vy_NaN_Inf = __riscv_vfmerge (vx_orig, fp_sNaN, id_mask, vlen);
      vy_NaN_Inf = __riscv_vfadd (NaN_Inf, vy_NaN_Inf, vy_NaN_Inf, vlen);
      vy_special = __riscv_vmerge (vy_special, vy_NaN_Inf, NaN_Inf, vlen);

      /* Avoid spurious exceptions from the core path.  */
      vx = __riscv_vfmerge (vx, fp_posZero, special_args, vlen);
    }

  /* For |x| >= 2^53, the input is an even integer.  Hence tanpi(x) is +/-0.  */
  VBOOL x_large = __riscv_vmsgeu (expo_x, EXP_BIAS + 53, vlen);
  vx = __riscv_vfmerge (vx, fp_posZero, x_large, vlen);

  /* Argument reduction (rvvlm trigpi):
     N = rint(2x); rem = 2x - N with |rem| <= 1/2.
     Then x*pi = N*(pi/2) + rem*(pi/2), so reduced |rem*pi/2| <= pi/4.  */
  VFLOAT two_x = __riscv_vfadd (vx, vx, vlen);
  n = __riscv_vfcvt_x (two_x, vlen);
  VFLOAT n_flt = __riscv_vfcvt_f (n, vlen);
  VFLOAT rem = __riscv_vfsub (two_x, n_flt, vlen);
  VBOOL x_is_n_piby2 = __riscv_vmseq (F_AS_U (rem), 0, vlen);
  VBOOL exact_tanpi = __riscv_vmandn (x_is_n_piby2, special_args, vlen);
  if (__riscv_vcpop (exact_tanpi, vlen) > 0)
    {
      VBOOL n_even = __riscv_vmseq (__riscv_vand (n, 0x1, vlen), 0, vlen);
      VBOOL set_inf = __riscv_vmandn (exact_tanpi, n_even, vlen);
      VFLOAT zero_or_inf = VFMV_VF (fp_posZero, vlen);
      zero_or_inf
          = __riscv_vmerge (zero_or_inf,
                             __riscv_vfrec7 (set_inf, zero_or_inf, vlen),
                             set_inf, vlen);
      zero_or_inf = __riscv_vfsgnj (
          zero_or_inf, U_AS_F (__riscv_vsll (I_AS_U (n), BIT_WIDTH - 2, vlen)),
          vlen);
      zero_or_inf = __riscv_vfsgnjx (zero_or_inf, vx_orig, vlen);
      vy_special = __riscv_vmerge (vy_special, zero_or_inf, exact_tanpi, vlen);
      special_args = __riscv_vmor (special_args, exact_tanpi, vlen);
      n = __riscv_vmerge (n, 0, exact_tanpi, vlen);
    }

  /* rem * (pi/2) as r + r_delta.  */
  VFLOAT r = __riscv_vfmul (rem, PIBY2_HI, vlen);
  VFLOAT r_delta = __riscv_vfmsac (r, PIBY2_HI, rem, vlen);
  r_delta = __riscv_vfmacc (r_delta, PIBY2_MID, rem, vlen);

  VUINT n_lsb = __riscv_vand (I_AS_U (n), 0x1, vlen);
  VBOOL sin_use_c = __riscv_vmsne (n_lsb, 0, vlen);

  /* tan(pi*x) = tan(N*pi/2 + r) where r = rem*pi/2 in [-pi/4, pi/4].
     For N even: tan(r).
     For N odd: -cot(r).  Compute tan/cot via high-precision sin/cos on r.  */
  VBOOL numer_pick_c = sin_use_c;
  VBOOL denom_pick_c = __riscv_vmnot (numer_pick_c, vlen);

  VFLOAT rsq = __riscv_vfmul (r, r, vlen);

  UINT mask_r_head = 1;
  mask_r_head = ~((mask_r_head << 36) - 1);
  VFLOAT r_head = U_AS_F (__riscv_vand (F_AS_U (r), mask_r_head, vlen));
  VFLOAT r_tail = __riscv_vfsub (r, r_head, vlen);

  /* Halving by exponent subtraction maps zero to a nonfinite value.
     Multiplication also preserves zero and subnormal reduced arguments.  */
  VFLOAT r_prime = __riscv_vfmul (r, 0x1.0p-1, vlen);

  VFLOAT ONE = VFMV_VF (fp_posOne, vlen);
  VFLOAT cos_hi = __riscv_vfnmsac (ONE, r, r_prime, vlen);
  VFLOAT cos_corr = __riscv_vfsub (ONE, cos_hi, vlen);
  cos_corr = __riscv_vfnmsac (cos_corr, r, r_prime, vlen);
  cos_corr = __riscv_vfnmsac (cos_corr, r_delta, r, vlen);

  double coeff = -0x1.5555555555555p-3;
  VFLOAT r_head_cube = __riscv_vfmul (r_head, r_head, vlen);
  r_head_cube = __riscv_vfmul (r_head_cube, r_head, vlen);
  VFLOAT sin_hi = __riscv_vfmadd (r_head_cube, coeff, r, vlen);
  VFLOAT sin_corr = __riscv_vfsub (r, sin_hi, vlen);
  sin_corr = __riscv_vfmacc (sin_corr, coeff, r_head_cube, vlen);
  VFLOAT tmp = __riscv_vfmadd (r_head, r_head, rsq, vlen);
  VFLOAT tmp2 = __riscv_vfmul (r_tail, coeff, vlen);
  tmp = __riscv_vfmacc (tmp, r_head, r, vlen);
  sin_corr = __riscv_vfmacc (sin_corr, tmp, tmp2, vlen);
  sin_corr = __riscv_vfmacc (sin_corr, r_delta, cos_hi, vlen);

  VFLOAT poly_s
      = PSTEP (0x1.1111111111069p-7, rsq,
               PSTEP (-0x1.a01a019ffe527p-13, rsq,
                      PSTEP (0x1.71de3a33a62c6p-19, rsq,
                             PSTEP (-0x1.ae642c52fc493p-26, rsq,
                                    PSTEP (0x1.6109be886e15cp-33,
                                           -0x1.9ffe1dd295e78p-41, rsq,
                                           vlen),
                                    vlen),
                             vlen),
                      vlen),
               vlen);

  VFLOAT poly_c
      = PSTEP (0x1.5555555555546p-5, rsq,
               PSTEP (-0x1.6c16c16c1450cp-10, rsq,
                      PSTEP (0x1.a01a019b77545p-16, rsq,
                             PSTEP (-0x1.27e4f72551e3dp-22, rsq,
                                    PSTEP (0x1.1ee950032f74cp-29,
                                           -0x1.8f5dd75850673p-37, rsq,
                                           vlen),
                                    vlen),
                             vlen),
                      vlen),
               vlen);

  VFLOAT r_to_4 = __riscv_vfmul (rsq, rsq, vlen);
  VFLOAT r_to_5 = __riscv_vfmul (r_to_4, r, vlen);

  poly_c = __riscv_vfmadd (poly_c, r_to_4, cos_corr, vlen);
  poly_s = __riscv_vfmadd (poly_s, r_to_5, sin_corr, vlen);

  VFLOAT S, s, C, c;
  FAST2SUM (sin_hi, poly_s, S, s, vlen);
  FAST2SUM (cos_hi, poly_c, C, c, vlen);

  VFLOAT numer_hi, numer_lo, denom_hi, denom_lo;
  numer_hi = __riscv_vmerge (S, C, numer_pick_c, vlen);
  numer_lo = __riscv_vmerge (s, c, numer_pick_c, vlen);

  denom_hi = __riscv_vmerge (S, C, denom_pick_c, vlen);
  denom_lo = __riscv_vmerge (s, c, denom_pick_c, vlen);

  DIV_N2D2 (numer_hi, numer_lo, denom_hi, denom_lo, vy, vlen);

  /* Apply correct sign for N odd (tan = -cot) and oddness for x.  */
  VINT n_sign = __riscv_vsll (n, BIT_WIDTH - 1, vlen);
  vy = __riscv_vfsgnjx (vy, I_AS_F (n_sign), vlen);
  vy = __riscv_vfsgnjx (vy, vx_orig, vlen);

  vy = __riscv_vmerge (vy, vy_special, special_args, vlen);

  RESTORE_FRM;
  return vy;
}

#undef LMUL
#undef SIMDLEN
