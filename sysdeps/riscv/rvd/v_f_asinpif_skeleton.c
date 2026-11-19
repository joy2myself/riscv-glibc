/* Single-precision vector asinpif function.
   asinpif(x) = asinf(x) / pi, defined for |x| <= 1.

   Based on the SLEEF xasinf_u1 finite reduction, with target-side
   1/pi scaling and the libmvec exception-handling envelope.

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

/* Private tiny-square boundary; angle splits are shared mathematical values.  */
#define RVV_ASINPIF_TINY_SQUARE_LIMIT_F 0x1p-63f

/* asinpif(x) = asinf(x) / pi for |x| <= 1:
   For |x| < 0.5: asinf(x) ~= x + x^3 * poly(x^2)
   For |x| >= 0.5: asinf(x) = pi/2 - 2*asin(sqrt((1-|x|)/2))  */

static VFLOAT
RVV_LIBMVEC_IMPL_NAME (V_MATH_FUNC, LMUL) (VFLOAT x, size_t vlen)
{
  VFLOAT vx, vy, vy_special;
  VBOOL x_nan, x_neg, special_args;

  SET_ROUNDTONEAREST;
  vx = x;
  VUINT ux = F_AS_U (vx);
  VUINT vclass = __riscv_vfclass (vx, vlen);
  IDENTIFY_F (vclass, class_NaN, x_nan, vlen);
  x_neg = __riscv_vmsne (__riscv_vand (ux, 0x80000000u, vlen), 0, vlen);

  /* Compute |x| */
  VFLOAT abs_x = __riscv_vfabs (vx, vlen);
  VFLOAT abs_x_cmp = __riscv_vfmerge (abs_x, fp_posZero, x_nan, vlen);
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

      VFLOAT at_one = __riscv_vmerge (VFMV_VF (RVV_HALF_F, vlen),
                                      VFMV_VF (-RVV_HALF_F, vlen), x_neg,
                                      vlen);
      vy_special = __riscv_vmerge (vy_special, at_one, abs_x_eq1, vlen);

      vx = __riscv_vfmerge (vx, fp_posZero, special_args, vlen);
      abs_x = __riscv_vfabs (vx, vlen);
    }

  /* Do not evaluate even the sanitized finite core when all lanes have
     already been resolved.  In a mixed vector, the sanitized lanes are
     deliberately safe inputs and therefore cannot leak discarded-lane
     exceptions.  */
  VBOOL main_args = __riscv_vmnot (special_args, vlen);
  if (__riscv_vcpop (main_args, vlen) == 0)
    {
      RESTORE_FRM;
      return vy_special;
    }

  /* Check for |x| < 0.5 */
  VBOOL x_lt_half = __riscv_vmflt (abs_x, RVV_HALF_F, vlen);

  /* For |x| < 0.5: x2 = x * x
     For |x| >= 0.5: x2 = (1 - |x|) / 2 */
  /* For |x| < 2^-63, x*x is below the binary32 normal range while the
     cubic correction is far below one output ulp.  Compute that discarded
     intermediate from zero instead of allowing it to raise an underflow;
     the linear term still uses the original x through x_hi.  */
  VBOOL tiny_small
      = __riscv_vmflt (abs_x, RVV_ASINPIF_TINY_SQUARE_LIMIT_F, vlen);
  VFLOAT x_small_safe = __riscv_vfmerge (vx, fp_posZero, tiny_small, vlen);
  VFLOAT x2_small = __riscv_vfmul (x_small_safe, x_small_safe, vlen);
  VFLOAT one_minus_abs = __riscv_vfsub (VFMV_VF (1.0f, vlen), abs_x, vlen);
  VFLOAT x2_large = __riscv_vfmul (one_minus_abs, RVV_HALF_F, vlen);
  VFLOAT x2 = __riscv_vmerge (x2_large, x2_small, x_lt_half, vlen);

  /* x = |x| (small) or sqrt(x2) (large), in double-float. */
  VBOOL sqrt_quarantine = __riscv_vmor (x_lt_half, abs_x_eq1, vlen);
  VFLOAT sqrt_input = __riscv_vfmerge (x2, fp_posOne, sqrt_quarantine, vlen);
  VFLOAT sqrt_hi, sqrt_lo;
  /* Refine the sanitized square root as a float pair.  */
  {
    VFLOAT t = __riscv_vfsqrt (sqrt_input, vlen);

    VFLOAT tsq_hi, tsq_lo;
    RVV_DFMUL_VF_VF (t, t, tsq_hi, tsq_lo, vlen);

    VFLOAT sum_hi, sum_lo;
    RVV_DFADD2_VF_VF2
      (sqrt_input, tsq_hi, tsq_lo, sum_hi, sum_lo, vlen);

    VFLOAT rec_hi, rec_lo;
    RVV_DFREC_VF2_VF (t, rec_hi, rec_lo, vlen);

    VFLOAT q_hi, q_lo;
    RVV_DFMUL_VF2_VF2
      (sum_hi, sum_lo, rec_hi, rec_lo, q_hi, q_lo, vlen);

    RVV_DFSCALE_VF2_VF
      (q_hi, q_lo, VFMV_VF (0.5f, vlen), sqrt_hi, sqrt_lo, vlen);
  }
  VFLOAT x_hi = __riscv_vmerge (sqrt_hi, abs_x, x_lt_half, vlen);
  VFLOAT x_lo = __riscv_vmerge (sqrt_lo, VFMV_VF (0.0f, vlen), x_lt_half,
                                vlen);

  /* For |x| == 1, force x = 0 to avoid cancellation. */
  x_hi = __riscv_vmerge (x_hi, VFMV_VF (0.0f, vlen), abs_x_eq1, vlen);
  x_lo = __riscv_vmerge (x_lo, VFMV_VF (0.0f, vlen), abs_x_eq1, vlen);

  /* Polynomial: u = poly(x2) * x2 * x. */
  VFLOAT u = VFMV_VF (RVV_ASIN_U1_C4_F, vlen);
  u = __riscv_vfmadd (u, x2, VFMV_VF (RVV_ASIN_U1_C3_F, vlen), vlen);
  u = __riscv_vfmadd (u, x2, VFMV_VF (RVV_ASIN_U1_C2_F, vlen), vlen);
  u = __riscv_vfmadd (u, x2, VFMV_VF (RVV_ASIN_U1_C1_F, vlen), vlen);
  u = __riscv_vfmadd (u, x2, VFMV_VF (RVV_ASIN_U1_C0_F, vlen), vlen);
  u = __riscv_vfmul (u, __riscv_vfmul (x2, x_hi, vlen), vlen);

  /* y = pi/4 - x - u in double-float. */
  VFLOAT t_hi, t_lo;
  RVV_DFSUB_VF2_VF2
    (VFMV_VF (RVV_PIBY4_F, vlen),
     VFMV_VF (RVV_PIBY4_LO_F, vlen), x_hi, x_lo, t_hi, t_lo, vlen);
  VFLOAT y_hi, y_lo;
  /* Subtract the polynomial correction from the float pair.  */
  {
    VFLOAT s = VFSUB_VV (t_hi, u, vlen);
    VFLOAT t = VFSUB_VV (t_hi, s, vlen);
    t = VFSUB_VV (t, u, vlen);
    y_hi = s;
    y_lo = VFADD_VV (t, t_lo, vlen);
  }

  /* Select the reconstruction for small/large ranges.  Keep its low part
     through the pi composition: collapsing asin to one float first creates
     occasional one-ULP errors in the normalized result.  */
  VFLOAT small_hi, small_lo;
  RVV_DFADD_VF_VF (x_hi, u, small_hi, small_lo, vlen);
  VFLOAT large_hi, large_lo;
  RVV_DFSCALE_VF2_VF
    (y_hi, y_lo, VFMV_VF (RVV_TWO_F, vlen), large_hi, large_lo, vlen);
  VFLOAT asin_hi = __riscv_vmerge (large_hi, small_hi, x_lt_half, vlen);
  VFLOAT asin_lo = __riscv_vmerge (large_lo, small_lo, x_lt_half, vlen);

  /* SLEEF's vmulsign applies the input sign after the positive finite
     reconstruction.  Keep the original input because vx is sanitized for
     exceptional lanes.  */
  asin_hi = __riscv_vfsgnjx (asin_hi, x, vlen);
  asin_lo = __riscv_vfsgnjx (asin_lo, x, vlen);

  /* Target-side normalized-pi composition.  Multiplying both double-float
     pairs retains the asin residual until the final rounding.  */
  VFLOAT prod_hi, prod_lo;
  RVV_DFMUL_VF2_VF2
    (asin_hi, asin_lo,
     VFMV_VF (RVV_ONE_OVER_PI_F, vlen),
     VFMV_VF (RVV_ONE_OVER_PI_LO_F, vlen),
     prod_hi, prod_lo, vlen);
  vy = __riscv_vfadd (prod_hi, prod_lo, vlen);

  /* Repair signed zero after the split product collapse. */
  vy = __riscv_vfsgnj (vy, x, vlen);

  vy = __riscv_vmerge (vy, vy_special, special_args, vlen);

  RESTORE_FRM;
  return vy;
}

#undef RVV_ASINPIF_TINY_SQUARE_LIMIT_F

#undef LMUL
#undef SIMDLEN
