/* Single-precision vector acospi function with ~1 ULP accuracy.
   acospif(x) = acos(x) / pi

   Based on SLEEF xacosf_u1 algorithm, adapted for acospi with
   double-float arithmetic for u10 accuracy.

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

#ifndef RVV_LIBMVEC_IMPL_NAME
# error "RVV_LIBMVEC_IMPL_NAME must be defined for RVV libmvec skeleton"
#endif
#ifndef V_MATH_FUNC
# error "V_MATH_FUNC must be defined for RVV libmvec skeleton"
#endif

/* Private split angle constants for this entry.  */

static VFLOAT
RVV_LIBMVEC_IMPL_NAME (V_MATH_FUNC, LMUL) (VFLOAT x, size_t vlen)
{
  VFLOAT vx, vy, vy_special;
  VUINT ux;
  VBOOL x_nan, x_neg, special_args;

  SET_ROUNDTONEAREST;
  vx = x;
  ux = F_AS_U (vx);
  VUINT vclass = __riscv_vfclass (vx, vlen);
  IDENTIFY_F (vclass, class_NaN, x_nan, vlen);
  x_neg = __riscv_vmsne (__riscv_vand (ux, 0x80000000u, vlen), 0, vlen);

  /* Get |x| */
  VFLOAT abs_x = __riscv_vfabs (vx, vlen);
  VFLOAT abs_x_cmp = __riscv_vfmerge (abs_x, fp_posZero, x_nan, vlen);

  /* Check for special cases */
  VBOOL abs_x_gt1 = __riscv_vmfgt (abs_x_cmp, fp_posOne, vlen);
  VBOOL abs_x_eq1 = __riscv_vmfeq (abs_x_cmp, fp_posOne, vlen);
  special_args = __riscv_vmor (abs_x_gt1, abs_x_eq1, vlen);
  special_args = __riscv_vmor (special_args, x_nan, vlen);
  UINT nb_special_args = __riscv_vcpop (special_args, vlen);

  vy_special = vx;
  if (nb_special_args > 0)
    {
      VFLOAT invalid_result = __riscv_vfmerge (abs_x_cmp, fp_sNaN, abs_x_gt1,
                                               vlen);
      invalid_result = __riscv_vfadd (abs_x_gt1, invalid_result, invalid_result,
                                      vlen);
      vy_special = __riscv_vmerge (vy_special, invalid_result, abs_x_gt1, vlen);

      VFLOAT vy_nan = __riscv_vfadd (x_nan, vx, vx, vlen);
      vy_special = __riscv_vmerge (vy_special, vy_nan, x_nan, vlen);

      VBOOL x_eq_pos1 = __riscv_vmandn (abs_x_eq1, x_neg, vlen);
      vy_special = __riscv_vfmerge (vy_special, fp_posZero, x_eq_pos1, vlen);

      VBOOL x_eq_neg1 = __riscv_vmand (abs_x_eq1, x_neg, vlen);
      vy_special = __riscv_vfmerge (vy_special, fp_posOne, x_eq_neg1, vlen);

      vx = __riscv_vfmerge (vx, fp_posZero, special_args, vlen);
      abs_x = __riscv_vfabs (vx, vlen);
    }

  /* Do not evaluate the finite core when every lane is already resolved.
     Besides avoiding needless work, this keeps discarded source-shaped
     arithmetic from raising FE_INEXACT for endpoint/domain/NaN-only
     vectors.  */
  VBOOL main_args = __riscv_vmnot (special_args, vlen);
  if (__riscv_vcpop (main_args, vlen) == 0)
    {
      RESTORE_FRM;
      return vy_special;
    }

  /* Evaluate the source-shaped acos graph before the 1/pi composition.  */
  VFLOAT acos_value;
  {
    VFLOAT abs_d = __riscv_vfabs (vx, vlen);
    VBOOL small = __riscv_vmflt (abs_d, 0.5f, vlen);

    /* The scalar acospif path forms this square in binary64.  Quarantine
       lanes whose binary32 square would underflow; the resulting correction is
       below one binary32 ulp around 0.5, while evaluating it would add an EH
       event that the scalar contract does not produce.  Keep the original vx
       for the signed result and all subsequent source-shaped operations.  */
    VBOOL tiny_square = __riscv_vmflt (abs_d, 0x1.0p-63f, vlen);
    VFLOAT d_square_arg = __riscv_vfmerge (vx, fp_posZero, tiny_square, vlen);
    VFLOAT d2 = VFMUL_VV (d_square_arg, d_square_arg, vlen);
    VFLOAT z = VFMUL_VV
      (VFSUB_VV (VFMV_VF (1.0f, vlen), abs_d, vlen),
       VFMV_VF (0.5f, vlen), vlen);
    VFLOAT x2 = __riscv_vmerge (z, d2, small, vlen);

    VFLOAT sqrt_hi, sqrt_lo;
    VFLOAT sqrt_arg = __riscv_vfmerge (x2, fp_posOne, small, vlen);
    /* Refine the selected square root with the pinned FMA graph.  */
    {
      VFLOAT t = __riscv_vfsqrt (sqrt_arg, vlen);

      VFLOAT tsq_hi, tsq_lo;
      RVV_DFMUL_VF_VF (t, t, tsq_hi, tsq_lo, vlen);

      VFLOAT sum_hi, sum_lo;
      RVV_DFADD2_VF_VF2
        (sqrt_arg, tsq_hi, tsq_lo, sum_hi, sum_lo, vlen);

      VFLOAT rec_hi = VFDIV_VV (VFMV_VF (1.0f, vlen), t, vlen);
      VFLOAT rec_lo = VFMUL_VV
        (rec_hi, VFNMSUB_VV (t, rec_hi, VFMV_VF (1.0f, vlen), vlen), vlen);

      VFLOAT q_hi, q_lo;
      RVV_DFMUL_VF2_VF2
        (sum_hi, sum_lo, rec_hi, rec_lo, q_hi, q_lo, vlen);
      RVV_DFSCALE_VF2_VF
        (q_hi, q_lo, VFMV_VF (0.5f, vlen), sqrt_hi, sqrt_lo, vlen);
    }

    VFLOAT x_hi = __riscv_vmerge (sqrt_hi, abs_d, small, vlen);
    VFLOAT x_lo = __riscv_vmerge
      (sqrt_lo, VFMV_VF (0.0f, vlen), small, vlen);

    VBOOL abs_one = __riscv_vmfeq (abs_d, 1.0f, vlen);
    x_hi = __riscv_vfmerge (x_hi, fp_posZero, abs_one, vlen);
    x_lo = __riscv_vfmerge (x_lo, fp_posZero, abs_one, vlen);

    VFLOAT u = VFMV_VF (RVV_ASIN_U1_C4_F, vlen);
    u = VFMADD_VV (u, x2, VFMV_VF (RVV_ASIN_U1_C3_F, vlen), vlen);
    u = VFMADD_VV (u, x2, VFMV_VF (RVV_ASIN_U1_C2_F, vlen), vlen);
    u = VFMADD_VV (u, x2, VFMV_VF (RVV_ASIN_U1_C1_F, vlen), vlen);
    u = VFMADD_VV (u, x2, VFMV_VF (RVV_ASIN_U1_C0_F, vlen), vlen);
    u = VFMUL_VV (u, VFMUL_VV (x2, x_hi, vlen), vlen);

    VFLOAT signed_x_hi = __riscv_vfsgnjx (x_hi, vx, vlen);
    VFLOAT signed_u = __riscv_vfsgnjx (u, vx, vlen);
    VFLOAT small_term_hi, small_term_lo;
    RVV_DFADD_VF_VF
      (signed_x_hi, signed_u, small_term_hi, small_term_lo, vlen);

    VFLOAT y_small_hi, y_small_lo;
    RVV_DFSUB_VF2_VF2
      (VFMV_VF (RVV_PIBY2_F, vlen),
       VFMV_VF (RVV_PIBY2_LO_F, vlen),
       small_term_hi, small_term_lo, y_small_hi, y_small_lo, vlen);

    VFLOAT x_plus_u_hi, x_plus_u_lo;
    RVV_DFADD_VF2_VF2_VF
      (x_hi, x_lo, u, x_plus_u_hi, x_plus_u_lo, vlen);

    VFLOAT y_large_hi, y_large_lo;
    RVV_DFSCALE_VF2_VF
      (x_plus_u_hi, x_plus_u_lo, VFMV_VF (2.0f, vlen),
       y_large_hi, y_large_lo, vlen);

    VBOOL neg_large = __riscv_vmandn
      (__riscv_vmflt (vx, fp_posZero, vlen), small, vlen);
    VFLOAT y_neg_hi, y_neg_lo;
    RVV_DFSUB_VF2_VF2
      (VFMV_VF (RVV_PI_F, vlen),
       VFMV_VF (RVV_PI_LO_F, vlen),
       y_large_hi, y_large_lo, y_neg_hi, y_neg_lo, vlen);
    y_large_hi = __riscv_vmerge (y_large_hi, y_neg_hi, neg_large, vlen);
    y_large_lo = __riscv_vmerge (y_large_lo, y_neg_lo, neg_large, vlen);

    VFLOAT y_hi = __riscv_vmerge (y_large_hi, y_small_hi, small, vlen);
    VFLOAT y_lo = __riscv_vmerge (y_large_lo, y_small_lo, small, vlen);
    acos_value = VFADD_VV (y_hi, y_lo, vlen);
  }

  /* There is no SLEEF-native acospif operation graph.  Apply the target-side
     split 1/pi composite only after collapsing the source-shaped acos result.
     The clean special-case merge remains outside this finite core.  */
  VFLOAT product_hi, product_lo;
  RVV_DFMUL_VF_VF
    (acos_value, VFMV_VF (RVV_ONE_OVER_PI_F, vlen),
     product_hi, product_lo, vlen);
  product_lo = VFADD_VV
    (product_lo,
     VFMUL_VF (acos_value, RVV_ONE_OVER_PI_LO_F, vlen), vlen);
  vy = VFADD_VV (product_hi, product_lo, vlen);

  /* ========================================================================
     Handle special cases
     ======================================================================== */

  vy = __riscv_vmerge (vy, vy_special, special_args, vlen);

  RESTORE_FRM;
  return vy;
}

#undef LMUL
#undef SIMDLEN
