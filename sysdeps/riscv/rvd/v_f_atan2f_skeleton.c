/* Single-precision vector atan2 function.

   Based on SLEEF xatan2f_u1 (u1 precision).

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
   License along with the GNU C Library; if not, see
   <https://www.gnu.org/licenses/>.  */

#include <vecmath_config.h>
#include <v_math.h>

/* Coefficients private to this routine.  */
#define RVV_ATANF_TINY_F 2.9387372783541830947e-39f

#ifndef RVV_LIBMVEC_IMPL_NAME
# error "RVV_LIBMVEC_IMPL_NAME must be defined for RVV libmvec skeleton"
#endif
#ifndef V_MATH_FUNC
# error "V_MATH_FUNC must be defined for RVV libmvec skeleton"
#endif

static VFLOAT
RVV_LIBMVEC_IMPL_NAME (V_MATH_FUNC, LMUL) (VFLOAT vy, VFLOAT vx, size_t vlen)
{
  VFLOAT vx_orig = vx;
  VFLOAT vy_orig = vy;
  SET_ROUNDTONEAREST;

  VUINT ux = F_AS_U (vx_orig);
  VUINT uy = F_AS_U (vy_orig);
  VUINT ax_bits = __riscv_vand (ux, 0x7fffffff, vlen);
  VUINT ay_bits = __riscv_vand (uy, 0x7fffffff, vlen);
  VBOOL x_is_inf = __riscv_vmseq (ax_bits, 0x7f800000, vlen);
  VBOOL y_is_inf = __riscv_vmseq (ay_bits, 0x7f800000, vlen);
  VBOOL x_is_zero = __riscv_vmseq (ax_bits, 0, vlen);
  VBOOL y_is_zero = __riscv_vmseq (ay_bits, 0, vlen);
  VBOOL x_is_nan = __riscv_vmsgtu (ax_bits, 0x7f800000, vlen);
  VBOOL y_is_nan = __riscv_vmsgtu (ay_bits, 0x7f800000, vlen);
  VBOOL x_sign = __riscv_vmsne (__riscv_vand (ux, 0x80000000, vlen), 0, vlen);
  VBOOL any_nan = __riscv_vmor (x_is_nan, y_is_nan, vlen);
  VBOOL special_args = __riscv_vmor (x_is_inf, y_is_inf, vlen);
  special_args = __riscv_vmor (special_args, x_is_zero, vlen);
  special_args = __riscv_vmor (special_args, y_is_zero, vlen);
  special_args = __riscv_vmor (special_args, any_nan, vlen);

  /* A tiny x normally requires scaling both arguments by 2^24.  If y is
     huge, that would overflow, although x/y is already too small to
     change the rounded axis result.  Handle these finite lanes up front.  */
  VBOOL tiny_x = __riscv_vmsltu (ax_bits, 0x00200000, vlen);
  VBOOL huge_y = __riscv_vmsgeu (ay_bits, 0x73000000, vlen);
  VBOOL round_to_axis = __riscv_vmand (tiny_x, huge_y, vlen);
  round_to_axis = __riscv_vmandn (round_to_axis, special_args, vlen);
  special_args = __riscv_vmor (special_args, round_to_axis, vlen);
#if defined(COMPILE_FOR_ATAN2PI)
  /* atan2pif has exact normalized results for finite equal magnitudes:
     +/-1/4 when x is positive and +/-3/4 when x is negative.  Keep those
     lanes out of the approximation core so they do not raise an inexact
     flag merely while reconstructing an exact quadrant result.  */
  VBOOL equal_abs = __riscv_vmseq (ax_bits, ay_bits, vlen);
  VBOOL finite_equal = __riscv_vmandn (equal_abs, special_args, vlen);
  special_args = __riscv_vmor (special_args, finite_equal, vlen);
#endif

  /* Prepare special results before sanitizing the finite-core inputs.  This
     keeps the clean path in the VECLIBM-shaped order:
     classify -> prepare -> sanitize -> finite core -> final merge.  */
  VFLOAT r_special = VFMV_VF (0.0f, vlen);

#if defined(COMPILE_FOR_ATAN2PI)
  VFLOAT m = __riscv_vfsgnj (VFMV_VF (0.5f, vlen), vx_orig, vlen);
  VFLOAT x_inf_part = __riscv_vfsub (
    VFMV_VF (0.5f, vlen),
    RVV_LIBMVEC_IMPL_NAME (atan2f_inf_value, LMUL) (vx_orig, m, vlen), vlen);
#else
  VFLOAT m = __riscv_vfsgnj (VFMV_VF (RVV_PIBY2_F, vlen), vx_orig, vlen);
  VFLOAT x_inf_part = __riscv_vfsub (
    VFMV_VF (RVV_PIBY2_F, vlen),
    RVV_LIBMVEC_IMPL_NAME (atan2f_inf_value, LMUL) (vx_orig, m, vlen), vlen);
#endif
  VBOOL x_inf_or_zero = __riscv_vmor (x_is_inf, x_is_zero, vlen);
  r_special = __riscv_vmerge (r_special, x_inf_part, x_inf_or_zero, vlen);

#if defined(COMPILE_FOR_ATAN2PI)
  VFLOAT m2 = __riscv_vfsgnj (VFMV_VF (0.25f, vlen), vx_orig, vlen);
  VFLOAT y_inf_part = __riscv_vfsub (
    VFMV_VF (0.5f, vlen),
    RVV_LIBMVEC_IMPL_NAME (atan2f_inf_value, LMUL) (vx_orig, m2, vlen), vlen);
#else
  VFLOAT m2 = __riscv_vfsgnj (VFMV_VF (RVV_PIBY4_F, vlen), vx_orig, vlen);
  VFLOAT y_inf_part = __riscv_vfsub (
    VFMV_VF (RVV_PIBY2_F, vlen),
    RVV_LIBMVEC_IMPL_NAME (atan2f_inf_value, LMUL) (vx_orig, m2, vlen), vlen);
#endif
  r_special = __riscv_vmerge (r_special, y_inf_part, y_is_inf, vlen);

#if defined(COMPILE_FOR_ATAN2PI)
  VFLOAT r_xzero = __riscv_vfsgnj (VFMV_VF (0.5f, vlen), vy_orig, vlen);
#else
  VFLOAT r_xzero = __riscv_vfsgnj (VFMV_VF (RVV_PIBY2_F, vlen), vy_orig,
                                   vlen);
#endif
  VBOOL x_only_zero = __riscv_vmandn (x_is_zero, y_is_zero, vlen);
  x_only_zero = __riscv_vmor (x_only_zero, round_to_axis, vlen);
  r_special = __riscv_vmerge (r_special, r_xzero, x_only_zero, vlen);

#if defined(COMPILE_FOR_ATAN2PI)
  VFLOAT r_zero = __riscv_vmerge (VFMV_VF (0.0f, vlen),
                                  VFMV_VF (1.0f, vlen), x_sign, vlen);
#else
  VFLOAT r_zero = __riscv_vmerge (VFMV_VF (0.0f, vlen),
                                  VFMV_VF (RVV_PI_F, vlen), x_sign,
                                  vlen);
#endif
  r_special = __riscv_vmerge (r_special, r_zero, y_is_zero, vlen);
  r_special = __riscv_vfsgnj (r_special, vy_orig, vlen);

#if defined(COMPILE_FOR_ATAN2PI)
  VFLOAT equal_result = __riscv_vmerge (VFMV_VF (0.25f, vlen),
                                        VFMV_VF (0.75f, vlen), x_sign,
                                        vlen);
  equal_result = __riscv_vfsgnj (equal_result, vy_orig, vlen);
  r_special = __riscv_vmerge (r_special, equal_result, finite_equal, vlen);
#endif

#if !defined(COMPILE_FOR_ATAN2PI)
  /* The scalar atan2f path raises inexact for both signed-zero cases with
     x = -0, because the result is the pi branch.  Preserve that EH contract
     without changing the result bits: under the RNE envelope, adding a
     sub-half-ULP probe to +/-pi rounds back to the same value.  The
     normalized atan2pif endpoints are exact, so this probe must not be
     applied to that composition.  */
  VBOOL x_is_neg_zero = __riscv_vmand (x_is_zero, x_sign, vlen);
  VBOOL zero_pi = __riscv_vmand (x_is_neg_zero, y_is_zero, vlen);
  VFLOAT zero_pi_probe
    = VFADD_VF_M (zero_pi, r_special, 0x1p-25f, vlen);
  r_special = __riscv_vmerge (r_special, zero_pi_probe, zero_pi, vlen);
#endif

  /* Propagate the actual NaN-bearing operand with a masked x+x operation.
     This preserves qNaN behavior while allowing sNaN lanes to raise the
     required invalid flag without exposing them to the finite core.  */
  VFLOAT nan_input = __riscv_vmerge (vy_orig, vx_orig, x_is_nan, vlen);
  VFLOAT nan_result = VFADD_VV_M (any_nan, nan_input, nan_input, vlen);
  r_special = __riscv_vmerge (r_special, nan_result, any_nan, vlen);

  VBOOL main_args = __riscv_vmnot (special_args, vlen);
  if (__riscv_vcpop (main_args, vlen) == 0)
    {
      RESTORE_FRM;
      return r_special;
    }

  vx = __riscv_vfmerge (vx, fp_posOne, special_args, vlen);
  vy = __riscv_vfmerge (vy, fp_posZero, special_args, vlen);

  VFLOAT ax = __riscv_vfabs (vx, vlen);
  VBOOL tiny = __riscv_vmflt (ax, RVV_ATANF_TINY_F, vlen);

  if (__riscv_vcpop (tiny, vlen) > 0)
    {
      /* Do not compute discarded products in non-tiny lanes: a large finite
         operand times 2^24 can otherwise raise overflow/inexact before the
         result is selected away.  */
      VFLOAT scaled_x = VFMUL_VF_M (tiny, vx, RVV_F32_RATIO_SCALE_F, vlen);
      VFLOAT scaled_y = VFMUL_VF_M (tiny, vy, RVV_F32_RATIO_SCALE_F, vlen);
      vx = __riscv_vmerge (vx, scaled_x, tiny, vlen);
      vy = __riscv_vmerge (vy, scaled_y, tiny, vlen);
      ax = __riscv_vfabs (vx, vlen);
    }

  VFLOAT ay = __riscv_vfabs (vy, vlen);
  VFLOAT r_hi, r_lo;
  RVV_LIBMVEC_IMPL_NAME (atan2f_finite_pair, LMUL)
    (ay, VFMV_VF (0.0f, vlen), vx, VFMV_VF (0.0f, vlen), &r_hi, &r_lo,
     vlen);
#if defined(COMPILE_FOR_ATAN2PI)
  VFLOAT scaled_hi, scaled_lo;
  RVV_DFMUL_VF2_VF2
    (r_hi, r_lo, VFMV_VF (RVV_ONE_OVER_PI_F, vlen),
     VFMV_VF (RVV_ONE_OVER_PI_LO_F, vlen), scaled_hi, scaled_lo, vlen);
  VFLOAT r = VFADD_VV (scaled_hi, scaled_lo, vlen);

  /* For tiny positive-x angles, atan(y/x) differs negligibly from y/x.
     Form that ratio in a scaled normal range so neither its division
     residual nor the 1/pi product residual underflows before rounding.  */
  VUINT x_exponent = __riscv_vsrl (ax_bits, 23, vlen);
  VUINT y_exponent = __riscv_vsrl (ay_bits, 23, vlen);
  VBOOL tiny_angle = __riscv_vmsgtu
    (x_exponent, __riscv_vadd (y_exponent, 96, vlen), vlen);
  tiny_angle = __riscv_vmandn (tiny_angle, x_sign, vlen);
  tiny_angle = __riscv_vmandn (tiny_angle, special_args, vlen);
  if (__riscv_vcpop (tiny_angle, vlen) > 0)
    {
      VFLOAT numerator = VFMERGE_VFM
        (vy_orig, fp_posZero, __riscv_vmnot (tiny_angle, vlen), vlen);
      numerator = __riscv_vfmul (__riscv_vfabs (numerator, vlen),
                                0x1p64f, vlen);
      VUINT denominator_bits = __riscv_vor
        (__riscv_vand (ax_bits, 0x007fffff, vlen), 0x3f800000, vlen);
      VFLOAT denominator = U_AS_F (denominator_bits);
      VFLOAT ratio_hi, ratio_lo;
      RVV_DFDIV_VF2_VF2
        (numerator, VFMV_VF (0.0f, vlen), denominator,
         VFMV_VF (0.0f, vlen), ratio_hi, ratio_lo, vlen);
      RVV_DFMUL_VF2_VF2
        (ratio_hi, ratio_lo, VFMV_VF (RVV_ONE_OVER_PI_F, vlen),
         VFMV_VF (RVV_ONE_OVER_PI_LO_F, vlen), scaled_hi, scaled_lo, vlen);
      VFLOAT scale = U_AS_F (__riscv_vsll
        (__riscv_vrsub (x_exponent, 318, vlen), 23, vlen));
      /* The exponent expression is bounded only for tiny_angle lanes.
         Keep inactive products finite, including x with exponent 63.  */
      scale = __riscv_vmerge (VFMV_VF (1.0f, vlen), scale, tiny_angle,
                              vlen);
      VFLOAT tiny_result = __riscv_vfmul
        (__riscv_vfadd (scaled_hi, scaled_lo, vlen), scale, vlen);
      tiny_result = __riscv_vfmul (tiny_result, 0x1p-128f, vlen);
      r = __riscv_vmerge (r, tiny_result, tiny_angle, vlen);
    }
#else
  VFLOAT r = VFADD_VV (r_hi, r_lo, vlen);
#endif
  r = __riscv_vfsgnjx (r, vx, vlen);
  r = __riscv_vfsgnj (r, vy_orig, vlen);
  r = __riscv_vmerge (r, r_special, special_args, vlen);

  RESTORE_FRM;
  return r;
}

#undef RVV_ATANF_TINY_F

#undef LMUL
#undef SIMDLEN
